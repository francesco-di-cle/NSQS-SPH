#include "xcfc_rr_bt_bridge.hpp"

#include "xcfc_tov.hpp"   // kernelW: the M4 deposit kernel, SPEC-identical

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstring>
#include <limits>
#include <utility>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace xcfc { namespace rr_bt_bridge {
namespace {

constexpr double INV_16_PI = 1.0 / (16.0 * 3.14159265358979323846);

bool finite(double x) { return std::isfinite(x); }

// Neumaier-compensated accumulator, the same pattern as the extractor's
// slab sums and the module's fixed-block reductions.
struct Compensated {
    double sum = 0.0, corr = 0.0;
    void put(double x) {
        const double n = sum + x;
        corr += (std::fabs(sum) >= std::fabs(x)) ? (sum - n) + x
                                                 : (x - n) + sum;
        sum = n;
    }
    double value() const { return sum + corr; }
};

// Full-pivot Gauss solve of the symmetric 4x4 row moment system.  The gate
// mirrors solve_symmetric_moment4 in xcfc_tov.cpp: a pivot below
// 1024*eps*scale means the stencil cannot reproduce an affine function and
// the node must be dropped, never forced.
bool solve_moment4(double M[4][4], double rhs[4], double out[4]) {
    int colp[4] = {0, 1, 2, 3};
    double scale = 0.0;
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c)
            scale = std::max(scale, std::fabs(M[r][c]));
    if (!(scale > 0.0) || !finite(scale)) return false;
    const double gate = 1024.0 * std::numeric_limits<double>::epsilon() * scale;
    for (int k = 0; k < 4; ++k) {
        int pr = k, pc = k;
        double best = 0.0;
        for (int r = k; r < 4; ++r)
            for (int c = k; c < 4; ++c)
                if (std::fabs(M[r][c]) > best) {
                    best = std::fabs(M[r][c]); pr = r; pc = c;
                }
        if (!(best > gate)) return false;
        if (pr != k) {
            for (int c = 0; c < 4; ++c) std::swap(M[k][c], M[pr][c]);
            std::swap(rhs[k], rhs[pr]);
        }
        if (pc != k) {
            for (int r = 0; r < 4; ++r) std::swap(M[r][k], M[r][pc]);
            std::swap(colp[k], colp[pc]);
        }
        const double inv = 1.0 / M[k][k];
        for (int r = k + 1; r < 4; ++r) {
            const double f = M[r][k] * inv;
            if (f == 0.0) continue;
            for (int c = k; c < 4; ++c) M[r][c] -= f * M[k][c];
            rhs[r] -= f * rhs[k];
        }
    }
    double y[4];
    for (int k = 3; k >= 0; --k) {
        double s = rhs[k];
        for (int c = k + 1; c < 4; ++c) s -= M[k][c] * y[c];
        y[k] = s / M[k][k];
        if (!finite(y[k])) return false;
    }
    for (int k = 0; k < 4; ++k) out[colp[k]] = y[k];
    return true;
}

} // namespace

bool build_same_source_action(
    const Grid& g,
    const std::vector<double>& Estar,
    const std::vector<double>& psi,
    const std::vector<double>* hatA2,
    const std::vector<double>& px, const std::vector<double>& py,
    const std::vector<double>& pz, const std::vector<double>& ph,
    const std::vector<double>& amp,
    const std::vector<double>& vx, const std::vector<double>& vy,
    const std::vector<double>& vz,
    double hfac, int nthr,
    rr_bt::SameSourceAction& action,
    SourceMoments& retained,
    BuildStats& stats) {
    (void)nthr; // parallel sections size themselves; results are thread-exact
    action = rr_bt::SameSourceAction{};
    retained = SourceMoments{};
    stats = BuildStats{};

    const size_t nc = g.ncell();
    const size_t N = px.size();
    if (Estar.size() != nc || psi.size() != nc ||
        (hatA2 && hatA2->size() != nc) ||
        py.size() != N || pz.size() != N || ph.size() != N ||
        amp.size() != N || vx.size() != N || vy.size() != N ||
        vz.size() != N || N == 0 || g.n < 2 ||
        !finite(g.L) || !(g.L > 0.0) || !finite(hfac) || !(hfac >= 0.0))
        return false;

    const int n = g.n;
    const double hg = g.h(), dV = hg * hg * hg;
    const double x0 = g.cx - g.L, y0 = g.cy - g.L, z0 = g.cz - g.L;

    // (1) rho_Q * dV per cell -- the extractor integrand verbatim
    // (cfc_gw_constraint_moments), evaluated per cell so the weight doubles
    // the module receives are the exact quadrature values.
    std::vector<double> w(nc, 0.0);
    std::atomic<bool> bad{false};
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (long long c = 0; c < (long long)nc; ++c) {
        const size_t p = (size_t)c;
        const double ps = psi[p];
        const double es = Estar[p];
        if (!finite(ps) || !(ps > 0.0) || !finite(es)) {
            bad.store(true, std::memory_order_relaxed);
            continue;
        }
        double rhoq = es / ps;
        if (hatA2) {
            const double a2 = (*hatA2)[p];
            if (!finite(a2) || a2 < 0.0) {
                bad.store(true, std::memory_order_relaxed);
                continue;
            }
            const double ps2 = ps * ps, ps4 = ps2 * ps2;
            rhoq += INV_16_PI * a2 / (ps4 * ps2 * ps);
        }
        if (!finite(rhoq)) {
            bad.store(true, std::memory_order_relaxed);
            continue;
        }
        w[p] = rhoq * dV;
    }
    if (bad.load()) return false;

    // (2) count depositing particles per positive cell.  The stencil box is
    // deposit()'s, character for character: h_d = max(h_a, hfac*h_grid),
    // support 2 h_d, floor/ceil half-cell box, clipped to [0, n-1].
    std::vector<std::atomic<int>> count(nc);
    for (size_t c = 0; c < nc; ++c)
        count[c].store(0, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (long long ii = 0; ii < (long long)N; ++ii) {
        const size_t i = (size_t)ii;
        if (!(amp[i] > 0.0)) continue;
        const double hd = std::max(ph[i], hfac * hg);
        if (!finite(hd) || !(hd > 0.0)) continue;
        const double sup = 2.0 * hd;
        int ia = (int)std::floor((px[i] - sup - x0) / hg - 0.5);
        int ib = (int)std::ceil ((px[i] + sup - x0) / hg - 0.5);
        int ja = (int)std::floor((py[i] - sup - y0) / hg - 0.5);
        int jb = (int)std::ceil ((py[i] + sup - y0) / hg - 0.5);
        int ka = (int)std::floor((pz[i] - sup - z0) / hg - 0.5);
        int kb = (int)std::ceil ((pz[i] + sup - z0) / hg - 0.5);
        ia = std::max(ia, 0); ib = std::min(ib, n - 1);
        ja = std::max(ja, 0); jb = std::min(jb, n - 1);
        ka = std::max(ka, 0); kb = std::min(kb, n - 1);
        for (int a = ia; a <= ib; ++a) {
            const double dx = g.xc(a) - px[i];
            for (int b = ja; b <= jb; ++b) {
                const double dy = g.yc(b) - py[i];
                const size_t base = ((size_t)a * n + (size_t)b) * n;
                for (int cc = ka; cc <= kb; ++cc) {
                    const size_t cell = base + (size_t)cc;
                    if (!(w[cell] > 0.0)) continue;
                    const double dz = g.zc(cc) - pz[i];
                    const double q =
                        std::sqrt(dx * dx + dy * dy + dz * dz) / hd;
                    if (q >= 2.0) continue;
                    count[cell].fetch_add(1, std::memory_order_relaxed);
                }
            }
        }
    }

    // (3) candidate rows in fixed cell-index order.  EVERY positive-weight
    // cell is a candidate: dropping a cell removes its weight from the Q
    // series the module differentiates five times, so retention must be as
    // stable as possible and every drop is booked, never silent.
    std::vector<long long> row_of_cell(nc, -1);
    std::vector<size_t> cell_of_row;
    std::vector<size_t> cand_offset;
    {
        size_t total = 0;
        for (size_t c = 0; c < nc; ++c) {
            const double wc = w[c];
            if (wc > 0.0) {
                const int k = count[c].load(std::memory_order_relaxed);
                row_of_cell[c] = (long long)cell_of_row.size();
                cell_of_row.push_back(c);
                cand_offset.push_back(total);
                total += (size_t)k;
                if (k == 0) ++stats.nodes_positive_no_particles;
            } else if (wc < 0.0) {
                stats.negative_weight_abs += -wc;
            }
        }
        cand_offset.push_back(total);
    }
    stats.nodes_candidate = (long long)cell_of_row.size();
    if (cell_of_row.empty()) return true; // retained.valid stays false

    // (4) serial fill in particle-index order: rows come out sorted by
    // canonical index, so the CSR bytes are independent of thread count.
    const size_t ncand = cell_of_row.size();
    std::vector<rr_bt::AdjointEntry> entry(cand_offset.back());
    {
        std::vector<size_t> cursor(cand_offset.begin(),
                                   cand_offset.end() - 1);
        for (size_t i = 0; i < N; ++i) {
            if (!(amp[i] > 0.0)) continue;
            const double hd = std::max(ph[i], hfac * hg);
            if (!finite(hd) || !(hd > 0.0)) continue;
            const double sup = 2.0 * hd;
            int ia = (int)std::floor((px[i] - sup - x0) / hg - 0.5);
            int ib = (int)std::ceil ((px[i] + sup - x0) / hg - 0.5);
            int ja = (int)std::floor((py[i] - sup - y0) / hg - 0.5);
            int jb = (int)std::ceil ((py[i] + sup - y0) / hg - 0.5);
            int ka = (int)std::floor((pz[i] - sup - z0) / hg - 0.5);
            int kb = (int)std::ceil ((pz[i] + sup - z0) / hg - 0.5);
            ia = std::max(ia, 0); ib = std::min(ib, n - 1);
            ja = std::max(ja, 0); jb = std::min(jb, n - 1);
            ka = std::max(ka, 0); kb = std::min(kb, n - 1);
            for (int a = ia; a <= ib; ++a) {
                const double dx = g.xc(a) - px[i];
                for (int b = ja; b <= jb; ++b) {
                    const double dy = g.yc(b) - py[i];
                    const size_t base = ((size_t)a * n + (size_t)b) * n;
                    for (int cc = ka; cc <= kb; ++cc) {
                        const size_t cell = base + (size_t)cc;
                        const long long r = row_of_cell[cell];
                        if (r < 0) continue;
                        const double dz = g.zc(cc) - pz[i];
                        const double q =
                            std::sqrt(dx * dx + dy * dy + dz * dz) / hd;
                        if (q >= 2.0) continue;
                        entry[cursor[(size_t)r]++] =
                            rr_bt::AdjointEntry{i, 0.0};
                    }
                }
            }
        }
    }

    // (5) per-row linear correction.  Base weight c_a = amp_a * W_M4; the
    // corrected coefficient c_a (l0 + l . (x_a - x_g)/hrow), renormalised by
    // its own compensated sum, reproduces constants to a few ulps and the
    // node position inside the module's refusal thresholds.
    //
    // A row whose own deposit stencil cannot support an affine solve (a
    // surface-skin cell seen by one or two particles, or a near-surface
    // field cell no particle covers) is NOT dropped: dropping would make the
    // retained set flicker as the stars move, and five causal derivatives
    // amplify exactly that flicker.  Instead the gather is widened
    // deterministically -- the particle union of every counted cell within
    // Chebyshev distance L, L = 1..4, with a smoothing length stretched so
    // all gathered particles keep positive weight -- until the affine solve
    // certifies.  Only a cell with no counted neighbour within distance 2
    // (a genuinely matter-free region, in production the far hatA^2 tail)
    // is excluded, and its weight is booked in the tail telemetry.
    struct RowFit {
        // 0 = unsolved, 1 = solved on the deposit stencil, 2 = widened
        unsigned char state = 0;
        std::vector<rr_bt::AdjointEntry> widened;
    };
    std::vector<RowFit> fit(ncand);
    // Shared per-row solve: correct, renormalise, and gate the base-weight
    // list in place.  Positions are measured about the node.
    auto correct_row = [&](rr_bt::AdjointEntry* e, size_t cnt,
                           double gx, double gy, double gz,
                           double hrow) -> bool {
        if (cnt < 4 || !(hrow > 0.0) || !finite(hrow)) return false;
        double M[4][4] = {{0}}, rhs[4] = {1.0, 0.0, 0.0, 0.0}, lam[4];
        for (size_t k = 0; k < cnt; ++k) {
            const size_t a = e[k].canonical_index;
            const double c = e[k].coefficient;
            if (!finite(c) || !(c > 0.0)) return false;
            const double dx = px[a] - gx, dy = py[a] - gy, dz = pz[a] - gz;
            const double b[4] = {1.0, dx / hrow, dy / hrow, dz / hrow};
            for (int u = 0; u < 4; ++u)
                for (int v = u; v < 4; ++v)
                    M[u][v] += c * b[u] * b[v];
        }
        for (int u = 1; u < 4; ++u)
            for (int v = 0; v < u; ++v)
                M[u][v] = M[v][u];
        if (!solve_moment4(M, rhs, lam)) return false;
        Compensated s0;
        for (size_t k = 0; k < cnt; ++k) {
            const size_t a = e[k].canonical_index;
            const double dx = px[a] - gx, dy = py[a] - gy, dz = pz[a] - gz;
            const double co = e[k].coefficient *
                (lam[0] + lam[1] * dx / hrow + lam[2] * dy / hrow +
                 lam[3] * dz / hrow);
            if (!finite(co)) return false;
            e[k].coefficient = co;
            s0.put(co);
        }
        const double norm = s0.value();
        if (!finite(norm) || std::fabs(norm - 1.0) > 0.5) return false;
        Compensated t0, t1x, t1y, t1z;
        for (size_t k = 0; k < cnt; ++k) {
            e[k].coefficient /= norm;
            const size_t a = e[k].canonical_index;
            t0.put(e[k].coefficient);
            t1x.put(e[k].coefficient * (px[a] - gx));
            t1y.put(e[k].coefficient * (py[a] - gy));
            t1z.put(e[k].coefficient * (pz[a] - gz));
        }
        const double e0 = std::fabs(t0.value() - 1.0);
        const double e1 = std::max({std::fabs(t1x.value()),
                                    std::fabs(t1y.value()),
                                    std::fabs(t1z.value())});
        return e0 <= 1.0e-13 && e1 <= 1.0e-12 * hrow;
    };
    auto cell_center = [&](size_t cell, double& gx, double& gy,
                           double& gz) {
        const int ci = (int)(cell / ((size_t)n * n));
        const int cj = (int)((cell / (size_t)n) % (size_t)n);
        const int ck = (int)(cell % (size_t)n);
        gx = g.xc(ci); gy = g.yc(cj); gz = g.zc(ck);
    };
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64)
#endif
    for (long long rr = 0; rr < (long long)ncand; ++rr) {
        const size_t r = (size_t)rr;
        const size_t cell = cell_of_row[r];
        double gx, gy, gz;
        cell_center(cell, gx, gy, gz);
        const size_t lo = cand_offset[r], hi = cand_offset[r + 1];
        if (hi > lo) {
            double hrow = 0.0;
            for (size_t k = lo; k < hi; ++k) {
                const size_t a = entry[k].canonical_index;
                const double hd = std::max(ph[a], hfac * hg);
                const double dx = px[a] - gx, dy = py[a] - gy,
                             dz = pz[a] - gz;
                const double q =
                    std::sqrt(dx * dx + dy * dy + dz * dz) / hd;
                entry[k].coefficient = amp[a] * kernelW(q, hd);
                hrow = std::max(hrow, hd);
            }
            if (correct_row(&entry[lo], hi - lo, gx, gy, gz, hrow)) {
                fit[r].state = 1;
                continue;
            }
        }
        // Widened deterministic gather.  Union the fill entries of every
        // counted cell in the (2L+1)^3 neighbourhood, in fixed cell order,
        // deduplicated by canonical index.
        const int ci = (int)(cell / ((size_t)n * n));
        const int cj = (int)((cell / (size_t)n) % (size_t)n);
        const int ck = (int)(cell % (size_t)n);
        for (int L = 1; L <= 4; ++L) {
            std::vector<size_t> gathered;
            for (int a = std::max(ci - L, 0);
                 a <= std::min(ci + L, n - 1); ++a)
                for (int b = std::max(cj - L, 0);
                     b <= std::min(cj + L, n - 1); ++b)
                    for (int cc = std::max(ck - L, 0);
                         cc <= std::min(ck + L, n - 1); ++cc) {
                        const size_t nb =
                            ((size_t)a * n + (size_t)b) * n + (size_t)cc;
                        const long long nr = row_of_cell[nb];
                        if (nr < 0) continue;
                        for (size_t k = cand_offset[(size_t)nr];
                             k < cand_offset[(size_t)nr + 1]; ++k)
                            gathered.push_back(
                                entry[k].canonical_index);
                    }
            std::sort(gathered.begin(), gathered.end());
            gathered.erase(std::unique(gathered.begin(), gathered.end()),
                           gathered.end());
            if (gathered.empty()) {
                if (L >= 2) break; // no matter within reach: exclude
                continue;
            }
            if (gathered.size() < 4) continue;
            double hmax = 0.0;
            for (size_t a2 : gathered)
                hmax = std::max(hmax, std::max(ph[a2], hfac * hg));
            // Stretched length: every gathered particle sits inside the
            // support 2 h_eff, so all base weights stay positive.
            const double heff = hmax + (double)(L + 3) * hg;
            std::vector<rr_bt::AdjointEntry> we;
            we.reserve(gathered.size());
            bool wok = true;
            for (size_t a2 : gathered) {
                const double dx = px[a2] - gx, dy = py[a2] - gy,
                             dz = pz[a2] - gz;
                const double q =
                    std::sqrt(dx * dx + dy * dy + dz * dz) / heff;
                const double c = amp[a2] * kernelW(q, heff);
                if (!finite(c) || !(c > 0.0)) { wok = false; break; }
                we.push_back(rr_bt::AdjointEntry{a2, c});
            }
            if (!wok) continue;
            if (correct_row(we.data(), we.size(), gx, gy, gz, heff)) {
                fit[r].state = 2;
                fit[r].widened = std::move(we);
                break;
            }
        }
    }

    // (6) compact the retained rows in fixed order.
    action.source_weight.reserve(ncand);
    action.source_position_box.reserve(ncand);
    action.row_offset.reserve(ncand + 1);
    action.row_offset.push_back(0);
    std::vector<rr_bt::AdjointEntry> out_entry;
    out_entry.reserve(entry.size());
    for (size_t r = 0; r < ncand; ++r) {
        const size_t cell = cell_of_row[r];
        if (fit[r].state == 0) {
            ++stats.nodes_dropped_unsolvable;
            stats.dropped_positive_weight += w[cell];
            continue;
        }
        if (fit[r].state == 2) ++stats.nodes_widened;
        double gx, gy, gz;
        cell_center(cell, gx, gy, gz);
        action.source_weight.push_back(w[cell]);
        action.source_position_box.push_back(rr_bt::Vec3{gx, gy, gz});
        if (fit[r].state == 1) {
            for (size_t k = cand_offset[r]; k < cand_offset[r + 1]; ++k)
                out_entry.push_back(entry[k]);
        } else {
            for (const rr_bt::AdjointEntry& e : fit[r].widened)
                out_entry.push_back(e);
        }
        action.row_offset.push_back(out_entry.size());
    }
    stats.entries = (long long)out_entry.size();
    action.entry = std::move(out_entry);
    stats.nodes_retained = (long long)action.source_weight.size();
    if (action.source_weight.empty()) {
        action = rr_bt::SameSourceAction{};
        return true;
    }

    action.canonical_position_box.resize(N);
    action.canonical_velocity_box.resize(N);
    for (size_t a = 0; a < N; ++a) {
        action.canonical_position_box[a] = rr_bt::Vec3{px[a], py[a], pz[a]};
        action.canonical_velocity_box[a] = rr_bt::Vec3{vx[a], vy[a], vz[a]};
    }

    // (7) retained-set moments, serial compensated in row order, from the
    // exact weight doubles the module receives.
    {
        Compensated m, dx, dy, dz, ixx, iyy, izz, ixy, ixz, iyz;
        for (size_t r2 = 0; r2 < action.source_weight.size(); ++r2) {
            const double wg = action.source_weight[r2];
            const rr_bt::Vec3& x = action.source_position_box[r2];
            m.put(wg);
            dx.put(wg * x.x); dy.put(wg * x.y); dz.put(wg * x.z);
            ixx.put(wg * x.x * x.x); iyy.put(wg * x.y * x.y);
            izz.put(wg * x.z * x.z);
            ixy.put(wg * x.x * x.y); ixz.put(wg * x.x * x.z);
            iyz.put(wg * x.y * x.z);
        }
        retained.m = m.value();
        retained.d[0] = dx.value(); retained.d[1] = dy.value();
        retained.d[2] = dz.value();
        const double tr = (ixx.value() + iyy.value() + izz.value()) / 3.0;
        retained.q[0] = ixx.value() - tr;
        retained.q[1] = iyy.value() - tr;
        retained.q[2] = izz.value() - tr;
        retained.q[3] = ixy.value(); retained.q[4] = ixz.value();
        retained.q[5] = iyz.value();
        retained.trace_abs =
            std::fabs(retained.q[0] + retained.q[1] + retained.q[2]);
        retained.valid = finite(retained.m) && retained.m > 0.0 &&
            finite(retained.d[0]) && finite(retained.d[1]) &&
            finite(retained.d[2]) && finite(retained.q[0]) &&
            finite(retained.q[1]) && finite(retained.q[2]) &&
            finite(retained.q[3]) && finite(retained.q[4]) &&
            finite(retained.q[5]);
    }

    // (8) tail telemetry against the full-grid extractor row.
    // The scales use the retained rms radius so a tiny far tail is measured
    // against the physical source size, matching the module's own scaling.
    return true;
}

void measure_tail(const FullGridMoments& full, const SourceMoments& ret,
                  BuildStats& stats) {
    if (!full.valid || !ret.valid) return;
    const double mscale = std::max(std::fabs(full.m), 1.0e-300);
    stats.tail_mass_rel = std::fabs(full.m - ret.m) / mscale;
    double qn_full = 0.0, qn_ret = 0.0, qd = 0.0;
    for (int k = 0; k < 6; ++k) {
        const double mul = k < 3 ? 1.0 : 2.0;
        qn_full += mul * full.q[k] * full.q[k];
        qn_ret  += mul * ret.q[k] * ret.q[k];
        const double dqk = full.q[k] - ret.q[k];
        qd += mul * dqk * dqk;
    }
    const double qscale =
        std::max(std::sqrt(std::max(qn_full, qn_ret)), 1.0e-300);
    stats.tail_quad_rel = std::sqrt(qd) / qscale;
    double dn = 0.0;
    for (int k = 0; k < 3; ++k) {
        const double ddk = full.d[k] - ret.d[k];
        dn += ddk * ddk;
    }
    const double rms = std::sqrt(std::max(0.0, qscale / mscale));
    const double dscale = std::max({std::sqrt(
        full.d[0] * full.d[0] + full.d[1] * full.d[1] +
        full.d[2] * full.d[2]), full.m * rms, 1.0e-300});
    stats.tail_dipole_rel = std::sqrt(dn) / dscale;
}

bool fit_launch_frame(const std::vector<FrameFitRow>& rows,
                      std::uint64_t frame_id,
                      rr_bt::InertialFrame& frame) {
    frame = rr_bt::InertialFrame{};
    if (rows.size() < 2 || frame_id == 0) return false;
    const long double t0 = (long double)rows.front().t;
    long double st = 0.0L, stt = 0.0L;
    long double sc[3] = {0.0L, 0.0L, 0.0L}, sct[3] = {0.0L, 0.0L, 0.0L};
    const long double nn = (long double)rows.size();
    for (const FrameFitRow& r : rows) {
        if (!finite(r.t) || !finite(r.mass) || !(r.mass > 0.0) ||
            !finite(r.d[0]) || !finite(r.d[1]) || !finite(r.d[2]))
            return false;
        const long double u = (long double)r.t - t0;
        st += u; stt += u * u;
        for (int k = 0; k < 3; ++k) {
            const long double c = (long double)r.d[k] / (long double)r.mass;
            sc[k] += c; sct[k] += c * u;
        }
    }
    const long double det = nn * stt - st * st;
    if (!(std::fabs((double)det) > 0.0)) return false;
    frame.model = rr_bt::FrameModel::launch_com_inertial_tangent;
    frame.id = frame_id;
    frame.t0 = (double)t0;
    double v_out[3], x_out[3];
    for (int k = 0; k < 3; ++k) {
        const long double v = (nn * sct[k] - st * sc[k]) / det;
        const long double x = (sc[k] - v * st) / nn;
        if (!finite((double)v) || !finite((double)x)) return false;
        v_out[k] = (double)v;
        x_out[k] = (double)x;
    }
    frame.v_ref = rr_bt::Vec3{v_out[0], v_out[1], v_out[2]};
    frame.x_ref_t0 = rr_bt::Vec3{x_out[0], x_out[1], x_out[2]};
    return true;
}

Production::StepResult Production::accepted_endpoint(
    long long accepted_step, double t, bool source_consistent,
    const Grid& g,
    const std::vector<double>& Estar,
    const std::vector<double>& psi,
    const std::vector<double>* hatA2,
    const FullGridMoments& full,
    const std::vector<double>& px, const std::vector<double>& py,
    const std::vector<double>& pz, const std::vector<double>& ph,
    const std::vector<double>& amp,
    const std::vector<double>& vx, const std::vector<double>& vy,
    const std::vector<double>& vz,
    const std::vector<double>& pm,
    std::vector<double>& sx, std::vector<double>& sy,
    std::vector<double>& sz, std::vector<double>& epsv,
    int nthr) {
    StepResult res;
    res.ok = false;
    const size_t N = px.size();
    if (pm.size() != N || sx.size() != N || sy.size() != N ||
        sz.size() != N || epsv.size() != N || N == 0) {
        res.stop_reason = "rr_bt_state_size_mismatch";
        return res;
    }
    if (have_prev_ && prev_force_.size() != N) {
        // The particle set changed identity under an armed reaction force.
        res.stop_reason = "rr_bt_particle_set_changed";
        return res;
    }
    if (!source_consistent) {
        res.stop_reason = "rr_bt_source_not_internally_closed";
        return res;
    }
    if (params_.frame_fit_samples < 9) {
        res.stop_reason = "rr_bt_frame_fit_samples_below_warmup";
        return res;
    }

    // Build the quadrature and action every step, including the buffering
    // phase: the retained node set must be decided by one rule for the whole
    // series, or the retention change itself would inject a step into Q that
    // five causal derivatives amplify.
    rr_bt::SameSourceAction action;
    if (!build_same_source_action(g, Estar, psi, hatA2, px, py, pz, ph,
                                  amp, vx, vy, vz, params_.hfac, nthr,
                                  action, last_retained_, last_build_)) {
        res.stop_reason = "rr_bt_quadrature_build_failed";
        return res;
    }
    measure_tail(full, last_retained_, last_build_);
    if (!last_retained_.valid) {
        res.stop_reason = "rr_bt_retained_quadrature_empty";
        return res;
    }

    if (!module_) {
        // Buffering phase: collect launch rows, then fit the frame once and
        // replay.  Rows are validated with the same continuity the module
        // enforces so a configuration hole fails here, not steps later.
        if (!buffer_.empty() &&
            (accepted_step != buffer_.back().step + 1 ||
             !(t > buffer_.back().t))) {
            res.stop_reason = "rr_bt_launch_rows_noncontiguous";
            return res;
        }
        FrameFitRow row;
        row.step = accepted_step;
        row.t = t;
        row.mass = last_retained_.m;
        for (int k = 0; k < 3; ++k) row.d[k] = last_retained_.d[k];
        for (int k = 0; k < 6; ++k) row.q[k] = last_retained_.q[k];
        row.trace_abs = last_retained_.trace_abs;
        buffer_.push_back(row);
        ++rows_;
        ++warmup_rows_;
        if ((int)buffer_.size() < params_.frame_fit_samples) {
            // Telemetry honesty: before the fit no Module exists, but the
            // stream must not print the default-constructed refusal code
            // (invalid_configuration) on a step that was accepted.  The
            // module's true state is warming up.
            last_accept_ = rr_bt::AcceptResult{};
            last_accept_.code = rr_bt::AcceptCode::warming_up;
            res.ok = true;
            res.stop_reason = "";
            return res;
        }
        rr_bt::InertialFrame frame;
        if (!fit_launch_frame(buffer_, params_.frame_id, frame)) {
            res.stop_reason = "rr_bt_frame_fit_failed";
            return res;
        }
        module_.reset(new rr_bt::Module(frame));
        ledger_.reset(new rr_bt::Ledger(frame.id));
        for (const FrameFitRow& r : buffer_) {
            rr_bt::AcceptedSource s;
            s.accepted_step = r.step;
            s.source_step = r.step;
            s.source_age_steps = 0;
            s.source_consistent = true;
            s.t = r.t;
            s.mass = r.mass;
            s.dipole_box = rr_bt::Vec3{r.d[0], r.d[1], r.d[2]};
            s.quadrupole_box = rr_bt::Stf3{r.q[0], r.q[1], r.q[2],
                                           r.q[3], r.q[4], r.q[5]};
            last_accept_ = module_->accept_endpoint(s);
            if (last_accept_.code != rr_bt::AcceptCode::warming_up &&
                last_accept_.code != rr_bt::AcceptCode::ready) {
                res.stop_reason = "rr_bt_launch_replay_refused";
                return res;
            }
        }
        buffer_.clear();
        buffer_.shrink_to_fit();
        if (!module_->ready()) {
            res.stop_reason = "rr_bt_not_ready_after_replay";
            return res;
        }
        // Fall through: evaluate at this endpoint (the newest replayed row).
    } else {
        rr_bt::AcceptedSource s;
        s.accepted_step = accepted_step;
        s.source_step = accepted_step;
        s.source_age_steps = 0;
        s.source_consistent = true;
        s.t = t;
        s.mass = last_retained_.m;
        s.dipole_box = rr_bt::Vec3{last_retained_.d[0], last_retained_.d[1],
                                   last_retained_.d[2]};
        s.quadrupole_box = rr_bt::Stf3{
            last_retained_.q[0], last_retained_.q[1], last_retained_.q[2],
            last_retained_.q[3], last_retained_.q[4], last_retained_.q[5]};
        last_accept_ = module_->accept_endpoint(s);
        ++rows_;
        if (last_accept_.code != rr_bt::AcceptCode::ready) {
            // After the fit the history is warm; anything but ready is the
            // module telling us the configuration broke its contract.
            res.stop_reason = "rr_bt_endpoint_refused";
            return res;
        }
    }

    action.model = rr_bt::ActionModel::same_constraint_source_affine_adjoint;
    action.source_model = rr_bt::SourceModel::
        cfc_slow_motion_constraint_source_stf_quadrupole;
    action.frame_id = params_.frame_id;
    action.accepted_step = accepted_step;
    action.source_step = accepted_step;
    action.source_age_steps = 0;
    action.source_consistent = true;

    last_eval_ = module_->evaluate_same_source(action, std::max(1, nthr));
    if (!last_eval_.valid) {
        res.stop_reason = "rr_bt_action_refused";
        return res;
    }
    const rr_bt::LedgerResult lr =
        ledger_->accept(last_eval_, rr_bt::FluxSeam::quadrupole_only(
                                        params_.frame_id));
    if (lr.code != rr_bt::LedgerCode::accepted &&
        lr.code != rr_bt::LedgerCode::initialized) {
        res.stop_reason = "rr_bt_ledger_refused";
        return res;
    }

    // Trapezoidal endpoint application.  The first valid evaluation only
    // initialises.  The booked applied WORK telescopes to the module
    // ledger's matter-energy trapezoid by construction; the booked TORQUE
    // is exact for the edit made (current positions cross the impulse) and
    // tracks the ledger's per-endpoint trapezoid to O(h^2) per step -- see
    // the header contract.
    if (have_prev_) {
        const double h = 0.5 * (t - prev_t_);
        if (!(h > 0.0) || !finite(h)) {
            res.stop_reason = "rr_bt_nonmonotone_application_time";
            return res;
        }
        Compensated jx, jy, jz, ax, ay, az, de;
        for (size_t a = 0; a < N; ++a) {
            const rr_bt::Vec3& f0 = prev_force_[a];
            const rr_bt::Vec3& f1 = last_eval_.canonical_force[a];
            const double dsx = h * (f0.x + f1.x) / pm[a];
            const double dsy = h * (f0.y + f1.y) / pm[a];
            const double dsz = h * (f0.z + f1.z) / pm[a];
            const double dep = h * (prev_power_[a] +
                (f1.x * vx[a] + f1.y * vy[a] + f1.z * vz[a])) / pm[a];
            sx[a] += dsx; sy[a] += dsy; sz[a] += dsz;
            epsv[a] += dep;
            const double mx = pm[a] * dsx, my = pm[a] * dsy,
                         mz = pm[a] * dsz;
            jx.put(py[a] * mz - pz[a] * my);
            jy.put(pz[a] * mx - px[a] * mz);
            jz.put(px[a] * my - py[a] * mx);
            ax.put(mx); ay.put(my); az.put(mz);
            de.put(pm[a] * dep);
        }
        res.applied = true;
        ++applied_steps_;
        res.dJ[0] = jx.value(); res.dJ[1] = jy.value();
        res.dJ[2] = jz.value();
        res.dP[0] = ax.value(); res.dP[1] = ay.value();
        res.dP[2] = az.value();
        res.dEps = de.value();
    }
    prev_force_ = last_eval_.canonical_force;
    prev_power_.resize(N);
    for (size_t a = 0; a < N; ++a) {
        const rr_bt::Vec3& f = last_eval_.canonical_force[a];
        prev_power_[a] = f.x * vx[a] + f.y * vy[a] + f.z * vz[a];
    }
    prev_t_ = t;
    have_prev_ = true;
    res.ok = true;
    res.stop_reason = "";
    return res;
}

bool prepare_specific_trapezoidal_impulse(
    double dt,
    const std::vector<rr_bt::Vec3>& current_position,
    const std::vector<double>& mass,
    const std::vector<rr_bt::Vec3>& previous_rate,
    const std::vector<rr_bt::Vec3>& current_rate,
    const std::vector<rr_bt::Vec3>& previous_velocity,
    const std::vector<rr_bt::Vec3>& current_velocity,
    SpecificImpulseResult& result) {
    result={};
    const std::size_t n=mass.size();
    if (!(finite(dt)&&dt>0.0) || n==0 || current_position.size()!=n ||
        previous_rate.size()!=n || current_rate.size()!=n ||
        previous_velocity.size()!=n || current_velocity.size()!=n) return false;
    result.delta_s.resize(n);
    result.specific_work_increment.resize(n);
    Compensated jx,jy,jz,px,py,pz,work;
    const double h=.5*dt;
    for (std::size_t a=0;a<n;++a) {
        const rr_bt::Vec3& r0=previous_rate[a];
        const rr_bt::Vec3& r1=current_rate[a];
        const rr_bt::Vec3& v0=previous_velocity[a];
        const rr_bt::Vec3& v1=current_velocity[a];
        const rr_bt::Vec3& x=current_position[a];
        const double m=mass[a];
        if (!(finite(m)&&m>0.0&&finite(r0.x)&&finite(r0.y)&&finite(r0.z)&&
              finite(r1.x)&&finite(r1.y)&&finite(r1.z)&&
              finite(v0.x)&&finite(v0.y)&&finite(v0.z)&&
              finite(v1.x)&&finite(v1.y)&&finite(v1.z)&&
              finite(x.x)&&finite(x.y)&&finite(x.z))) return false;
        result.delta_s[a]={h*(r0.x+r1.x),h*(r0.y+r1.y),h*(r0.z+r1.z)};
        result.specific_work_increment[a]=h*(
            r0.x*v0.x+r0.y*v0.y+r0.z*v0.z+
            r1.x*v1.x+r1.y*v1.y+r1.z*v1.z);
        if (!(finite(result.delta_s[a].x)&&finite(result.delta_s[a].y)&&
              finite(result.delta_s[a].z))) return false;
        const double mx=m*result.delta_s[a].x;
        const double my=m*result.delta_s[a].y;
        const double mz=m*result.delta_s[a].z;
        jx.put(x.y*mz-x.z*my); jy.put(x.z*mx-x.x*mz);
        jz.put(x.x*my-x.y*mx); px.put(mx);py.put(my);pz.put(mz);
        work.put(h*m*(r0.x*v0.x+r0.y*v0.y+r0.z*v0.z+
                      r1.x*v1.x+r1.y*v1.y+r1.z*v1.z));
    }
    result.ok=true;
    result.dJ[0]=jx.value();result.dJ[1]=jy.value();result.dJ[2]=jz.value();
    result.dP[0]=px.value();result.dP[1]=py.value();result.dP[2]=pz.value();
    result.work_quadrature=work.value();
    return true;
}

bool apply_specific_trapezoidal_impulse(
    double dt,
    const std::vector<rr_bt::Vec3>& current_position,
    const std::vector<double>& mass,
    const std::vector<rr_bt::Vec3>& previous_rate,
    const std::vector<rr_bt::Vec3>& current_rate,
    const std::vector<rr_bt::Vec3>& previous_velocity,
    const std::vector<rr_bt::Vec3>& current_velocity,
    std::vector<double>& sx, std::vector<double>& sy,
    std::vector<double>& sz, SpecificImpulseResult& result) {
    const std::size_t n=mass.size();
    if (sx.size()!=n || sy.size()!=n || sz.size()!=n ||
        !prepare_specific_trapezoidal_impulse(
            dt,current_position,mass,previous_rate,current_rate,
            previous_velocity,current_velocity,result)) return false;
    for (std::size_t a=0;a<n;++a) {
        sx[a]+=result.delta_s[a].x;
        sy[a]+=result.delta_s[a].y;
        sz[a]+=result.delta_s[a].z;
    }
    return true;
}

Production::StepResult Production::accepted_rest_mass_endpoint(
    long long accepted_step, double t, bool source_consistent,
    const FullGridMoments& full,
    const std::vector<double>& px, const std::vector<double>& py,
    const std::vector<double>& pz,
    const std::vector<double>& vx, const std::vector<double>& vy,
    const std::vector<double>& vz,
    const std::vector<double>& pm, int nthr) {
    (void)nthr; // all reductions are fixed-order and intentionally serial
    StepResult res;
    using_rest_mass_=true;
    // A refused endpoint must never inherit a previous accepted endpoint's
    // action/quality in the rejection row.  The detailed refusal remains in
    // last_flux_accept_/last_flux_eval_; the outward stop reason is namespaced
    // so the completed-boundary salvage policy cannot collide with another
    // subsystem's generic `fit_failure`-style reason.
    last_flux_accept_={};
    last_flux_eval_={};
    last_rest_source_={};
    last_accept_={};
    last_eval_={};
    last_build_={};
    last_retained_={};
    const std::size_t n=px.size();
    if (n==0 || py.size()!=n || pz.size()!=n || vx.size()!=n ||
        vy.size()!=n || vz.size()!=n || pm.size()!=n) {
        res.stop_reason="rr_bt_state_size_mismatch"; return res;
    }
    if (rest_proposal_pending_) {
        res.stop_reason="rr_bt_uncommitted_proposal"; return res;
    }
    if (have_rest_prev_ && prev_rest_rate_.size()!=n) {
        res.stop_reason="rr_bt_particle_set_changed"; return res;
    }
    if (!source_consistent) {
        res.stop_reason="rr_bt_source_not_internally_closed"; return res;
    }
    std::vector<rr_bt::Vec3> position(n),velocity(n);
    for (std::size_t a=0;a<n;++a) {
        position[a]={px[a],py[a],pz[a]}; velocity[a]={vx[a],vy[a],vz[a]};
    }
    rr_bt::RestMassSource source;
    if (!rr_bt::accumulate_rest_mass_source(accepted_step,t,position,
                                             velocity,pm,source)) {
        res.stop_reason="rr_bt_rest_mass_source_invalid"; return res;
    }
    last_rest_source_=source;
    ++rows_;
    // Accepted-row spacing for the requal zero-force clock (telemetry only;
    // the flag-off value is never read).
    const double requal_row_dt=
        (finite(requal_last_row_time_)&&t>requal_last_row_time_)
            ? t-requal_last_row_time_ : 0.0;
    requal_last_row_time_=t;
    auto requal_row=[&]() {
        ++requal_rows_;
        requal_zero_force_time_+=requal_row_dt;
        res.requal=true;
    };

    // Fixed-box rest-mass row for the independent rho_Q comparison and the
    // launch-tangent reporting frame.  It is not differentiated or forced.
    const double c2=source.com.x*source.com.x+
                    source.com.y*source.com.y+source.com.z*source.com.z;
    const double ct=c2/3.0,m=source.mass;
    last_retained_={}; last_retained_.valid=true;last_retained_.m=m;
    last_retained_.d[0]=m*source.com.x;
    last_retained_.d[1]=m*source.com.y;
    last_retained_.d[2]=m*source.com.z;
    last_retained_.q[0]=source.quadrupole.xx+m*(source.com.x*source.com.x-ct);
    last_retained_.q[1]=source.quadrupole.yy+m*(source.com.y*source.com.y-ct);
    last_retained_.q[2]=source.quadrupole.zz+m*(source.com.z*source.com.z-ct);
    last_retained_.q[3]=source.quadrupole.xy+m*source.com.x*source.com.y;
    last_retained_.q[4]=source.quadrupole.xz+m*source.com.x*source.com.z;
    last_retained_.q[5]=source.quadrupole.yz+m*source.com.y*source.com.z;
    last_retained_.trace_abs=std::fabs(last_retained_.q[0]+
        last_retained_.q[1]+last_retained_.q[2]);
    last_build_={};
    last_build_.nodes_candidate=(long long)n;
    last_build_.nodes_retained=(long long)n;
    last_build_.entries=(long long)n;
    measure_tail(full,last_retained_,last_build_);

    if (!report_frame_) {
        FrameFitRow row;row.step=accepted_step;row.t=t;row.mass=m;
        for (int k=0;k<3;++k) row.d[k]=last_retained_.d[k];
        for (int k=0;k<6;++k) row.q[k]=last_retained_.q[k];
        row.trace_abs=last_retained_.trace_abs;buffer_.push_back(row);
        if ((int)buffer_.size()>=params_.frame_fit_samples) {
            rr_bt::InertialFrame frame;
            if (!fit_launch_frame(buffer_,params_.frame_id,frame)) {
                res.stop_reason="rr_bt_frame_fit_failed"; return res;
            }
            report_frame_.reset(new rr_bt::InertialFrame(frame));
            buffer_.clear();buffer_.shrink_to_fit();
        }
    }

    last_flux_accept_=flux_module_->accept_endpoint(source,true);
    last_accept_={};last_accept_.history_mutated=
        last_flux_accept_.history_mutated;
    const rr_bt::FluxMatchQuality& fq=last_flux_accept_.quality;
    last_accept_.quality.ready=fq.ready;
    last_accept_.quality.source_age_steps=0;
    last_accept_.quality.derivative_age_steps=0;
    last_accept_.quality.primary_points=fq.fit_points;
    last_accept_.quality.control_points=fq.validation_fit_points>0
        ? fq.validation_fit_points : fq.control_fit_points;
    last_accept_.quality.history_span=fq.actual_span;
    last_accept_.quality.dt_ratio=1.0;
    last_accept_.quality.relative_disagreement[0]=fq.q2_relative_disagreement;
    last_accept_.quality.relative_disagreement[1]=fq.q3_relative_disagreement;
    last_accept_.quality.worst_relative_disagreement=std::max(
        fq.q2_relative_disagreement,fq.q3_relative_disagreement);
    if (!rest_flux_evaluation_ever_valid_ && derivative_wait_started_) {
        derivative_wait_duration_=std::max(
            0.0,t-derivative_wait_start_time_);
        if (derivative_wait_duration_>params_.flux_match.max_history_span) {
            // Once derivative evidence has first failed, neither a renewed
            // warm-up state nor a late isolated pass may evade the one-span
            // startup bound.
            res.stop_reason="rr_bt_derivative_wait_exceeded";
            return res;
        }
    }
    if (requal_active_ && requal_derivative_wait_started_ &&
        t-requal_derivative_wait_start_time_>
            params_.flux_match.max_history_span) {
        // The re-entered startup contract keeps startup's one-span bound on
        // its derivative wait (fade disabled; with fade enabled such rows
        // are fade rows and this wait never starts).
        res.stop_reason="rr_bt_requal_derivative_wait_exceeded";
        return res;
    }
    if (last_flux_accept_.code==rr_bt::FluxMatchCode::warming_up) {
        // Preserve the compatibility facade diagnosis even on the fatal
        // post-ready path; flux_code remains the authoritative detailed code.
        last_accept_.code=rr_bt::AcceptCode::warming_up;
        // Warm-up is a startup-only state.  Once a valid force evaluation has
        // anchored the trapezoidal application/ledger, losing enough causal
        // history (for example after a sustained cadence contraction) must
        // fail closed.  Treating it as another harmless warm-up would silently
        // thin the reaction and leave the old application anchor live.
        if (requal_active_) {
            // Startup re-entered after a receipted particle-set change: the
            // application anchor was dropped at notification, so no stale
            // impulse can be bridged -- the defect the fatality below
            // guards.  Warm-up rows are zero-force coast rows of the
            // episode (and of an open fade episode, for the durable record).
            ++warmup_rows_;
            requal_row();
            if (fade_active_) { ++faded_rows_; res.faded=true; }
            res.ok=true;res.stop_reason="";return res;
        }
        if (rest_flux_evaluation_ever_valid_ ||
            flux_module_->startup_qualification_deadline_started()) {
            res.stop_reason="rr_bt_operator_refused";
            return res;
        }
        ++warmup_rows_;
        res.ok=true;res.stop_reason="";return res;
    }
    if (last_flux_accept_.code==
            rr_bt::FluxMatchCode::startup_qualifying) {
        // The core has checked the full unactivated operator but deliberately
        // keeps ready=false, activation disarmed, and the reaction tensor zero
        // until one continuous 1.4H3 evidence interval has elapsed.
        last_accept_.code=rr_bt::AcceptCode::warming_up;
        ++startup_qualification_rows_;
        if (requal_active_) requal_row();
        if (fade_active_) {
            // Re-qualification rows inside an open fade episode are still
            // zero-force fade rows for the durable record; they also count
            // toward the ordinary qualification telemetry above.
            ++faded_rows_;
            res.faded=true;
        }
        res.ok=true;res.stop_reason="";return res;
    }
    const bool derivative_quality_refusal=
        last_flux_accept_.history_mutated &&
        (last_flux_accept_.code==
             rr_bt::FluxMatchCode::derivative_error_exceeded ||
         last_flux_accept_.code==
             rr_bt::FluxMatchCode::derivative_signal_unresolved);
    const bool startup_derivative_wait=
        !rest_flux_evaluation_ever_valid_ && derivative_quality_refusal;
    if (startup_derivative_wait) {
        if (!derivative_wait_started_) {
            derivative_wait_started_=true;
            derivative_wait_start_time_=t;
        }
        derivative_wait_duration_=std::max(
            0.0,t-derivative_wait_start_time_);
        // The core history has already consumed this endpoint.  Keep its
        // exact refusal in last_flux_accept_, but do not manufacture an
        // evaluation, proposal, trapezoid anchor, or ledger row.  Once any
        // valid evaluation has occurred this exception is permanently closed.
        last_accept_.code=rr_bt::AcceptCode::warming_up;
        ++derivative_wait_rows_;
        res.ok=true;res.stop_reason="";return res;
    }
    // Post-activation evidence fade (owner decision 2026-08-18, default
    // OFF).  Scope is deliberately the two evidence-class codes only: the
    // certified signal has decayed or de-tuned below the derivative-evidence
    // floors, which for a remnant relaxing toward axisymmetry is the SUCCESS
    // regime in which the Burke-Thorne operator should switch itself off.
    // Structural refusals (force cap, budget incompatibilities, cadence
    // fit_failure, post-ready warming_up history loss, transaction and
    // particle-set violations) remain fatal in both flag states.  While the
    // fade episode is open, startup_qualification_exceeded is also a coast
    // row: the core's bounded deadline is suspended during re-qualification
    // and the episode is bounded by the run end instead.
    // A re-qualification episode (removal composition v2) that reaches the
    // re-entered startup's bounded deadline without re-qualifying is, with
    // fade enabled, the same statement as an evidence refusal -- the
    // survivor set's signal did not certify -- and opens a fade episode
    // (deadline suspended, bounded by the run end).  With fade disabled it
    // is fatal under its own token below.
    if (params_.fade_enabled && rest_flux_evaluation_ever_valid_ &&
        (derivative_quality_refusal ||
         ((fade_active_ || requal_active_) &&
          last_flux_accept_.code==
              rr_bt::FluxMatchCode::startup_qualification_exceeded))) {
        if (!fade_active_) {
            fade_active_=true;
            ++fade_intervals_;
            if (fade_intervals_==1) fade_first_time_=t;
            // The trapezoid anchor dies with the certified signal: keeping
            // it live would bridge one stale impulse across the whole fade
            // (the exact defect the post-ready warming_up fatality guards).
            have_rest_prev_=false;
            prev_rest_rate_.clear();
            prev_rest_velocity_.clear();
            // Stale certified evaluations must not leak into faded rows:
            // the true flux here is unavailable-not-zero.
            last_flux_eval_={};
            last_eval_={};
            // No work or torque accrues at zero force; the post-fade anchor
            // re-initializes the trapezoid endpoint, totals preserved.
            if (ledger_) ledger_->rebase_for_gap();
            // Recovery must re-earn one continuous evidence interval and
            // re-ramp the C2 activation from zero.
            flux_module_->rearm_startup_qualification();
        }
        ++faded_rows_;
        if (requal_active_) requal_row();
        last_accept_.code=(last_flux_accept_.code==
                rr_bt::FluxMatchCode::derivative_error_exceeded)
            ? rr_bt::AcceptCode::derivative_error_exceeded
            : rr_bt::AcceptCode::derivative_failure;
        res.faded=true;
        res.ok=true;res.stop_reason="";return res;
    }
    if (requal_active_ && derivative_quality_refusal) {
        // Re-entered startup contract with fade disabled: the evidence
        // refusal is the same bounded startup derivative wait as at t=0.
        // The core history has consumed the endpoint; no evaluation,
        // proposal, anchor or ledger row is manufactured.  (With fade
        // enabled the branch above already took such a row.)
        if (!requal_derivative_wait_started_) {
            requal_derivative_wait_started_=true;
            requal_derivative_wait_start_time_=t;
        }
        last_accept_.code=rr_bt::AcceptCode::warming_up;
        requal_row();
        ++requal_derivative_wait_rows_;
        res.ok=true;res.stop_reason="";return res;
    }
    if (last_flux_accept_.code!=rr_bt::FluxMatchCode::ready &&
        last_flux_accept_.code!=rr_bt::FluxMatchCode::ready_zero_flux) {
        last_accept_.code=(last_flux_accept_.code==
                rr_bt::FluxMatchCode::derivative_error_exceeded)
            ? rr_bt::AcceptCode::derivative_error_exceeded
            : rr_bt::AcceptCode::derivative_failure;
        if (requal_active_ && last_flux_accept_.code==
                rr_bt::FluxMatchCode::startup_qualification_exceeded) {
            // Re-entered startup contract, fade disabled: the survivor set
            // did not re-qualify inside startup's bounded deadline.  Named
            // so the stop is attributable to the composition, not to the
            // operator's generic refusal class.
            res.stop_reason="rr_bt_requal_startup_qualification_exceeded";
            return res;
        }
        res.stop_reason="rr_bt_operator_refused";
        return res;
    }
    if (fade_active_) {
        // Evidence returned and one full re-qualification interval elapsed:
        // this ready row closes the fade episode.  have_rest_prev_ is false,
        // so it re-anchors and applies nothing, exactly like the first valid
        // evaluation at startup; the fresh C2 ramp then rebuilds the force.
        fade_active_=false;
        ++reactivations_;
    }
    if (requal_active_) {
        // The survivor set re-earned the continuous startup interval: this
        // ready row closes the re-qualification episode.  have_rest_prev_
        // is false, so it re-anchors and applies nothing; the fresh C2 ramp
        // then rebuilds the force.
        requal_active_=false;
        requal_derivative_wait_started_=false;
        ++requal_reactivations_;
    }
    last_accept_.code=rr_bt::AcceptCode::ready;

    rr_bt::RestMassAction action;action.accepted_step=accepted_step;action.t=t;
    action.position=position;action.velocity=velocity;action.mass=pm;
    last_flux_eval_=flux_module_->evaluate(action);
    if (!last_flux_eval_.valid) {
        res.stop_reason="rr_bt_operator_refused";
        return res;
    }
    // This is the terminal sample of the bounded startup wait.  Once the
    // first valid evaluation anchors the reaction path, keep the recovery
    // latency frozen instead of extending it on every later ready endpoint.
    if (derivative_wait_started_ && !rest_flux_evaluation_ever_valid_)
        derivative_wait_duration_=std::max(
            0.0,t-derivative_wait_start_time_);
    rest_flux_evaluation_ever_valid_=true;

    // Compatibility facade for the existing ledger/CSV while its schema is
    // migrated.  Values are the new particle operator's direct sums; old Q5
    // Schott terms are deliberately zero.
    last_eval_={};last_eval_.valid=true;
    last_eval_.action_code=rr_bt::ActionCode::same_source_action_valid;
    last_eval_.frame_id=params_.frame_id;last_eval_.accepted_step=accepted_step;
    last_eval_.t=t;last_eval_.frame_origin=source.com;
    last_eval_.frame_velocity=source.com_velocity;
    last_eval_.canonical_force.resize(n);
    Compensated wb,tbx,tby,tbz;
    for (std::size_t a=0;a<n;++a) {
        const rr_bt::Vec3 rate=last_flux_eval_.specific_momentum_rate[a];
        const rr_bt::Vec3 force{pm[a]*rate.x,pm[a]*rate.y,pm[a]*rate.z};
        last_eval_.canonical_force[a]=force;
        wb.put(force.x*vx[a]+force.y*vy[a]+force.z*vz[a]);
        tbx.put(py[a]*force.z-pz[a]*force.y);
        tby.put(pz[a]*force.x-px[a]*force.z);
        tbz.put(px[a]*force.y-py[a]*force.x);
    }
    last_eval_.canonical_work_box=wb.value();
    last_eval_.canonical_work_frame=last_flux_eval_.matter_work;
    last_eval_.canonical_torque_box={tbx.value(),tby.value(),tbz.value()};
    last_eval_.canonical_torque_frame=last_flux_eval_.matter_torque;
    last_eval_.canonical_linear_rate=last_flux_eval_.matter_linear_rate;
    last_eval_.source_work_identity_frame=last_flux_eval_.matter_work;
    last_eval_.source_work_identity_box=last_eval_.canonical_work_box;
    last_eval_.source_torque_identity_frame=last_flux_eval_.matter_torque;
    last_eval_.source_torque_identity_box=last_eval_.canonical_torque_box;
    last_eval_.source_linear_identity=last_flux_eval_.matter_linear_rate;
    last_eval_.flux=last_flux_eval_.flux;
    last_eval_.schott.linear_valid=true;
    last_eval_.derivative_quality=last_accept_.quality;
    last_eval_.action_quality.work_identity_relative_error=
        last_flux_eval_.quality.direct_work_relative_error;
    last_eval_.action_quality.torque_identity_relative_error=
        last_flux_eval_.quality.direct_torque_relative_error;
    last_eval_.action_quality.linear_identity_relative_error=
        last_flux_eval_.quality.direct_linear_relative_error;

    // Ledger acceptance is part of the physical proposal, not of prepare.
    // Work on a deep copy so recovery/CSV/token failures leave durable totals
    // and the ledger's previous trapezoid endpoint unchanged.
    std::unique_ptr<rr_bt::Ledger> candidate_ledger(
        ledger_ ? new rr_bt::Ledger(*ledger_)
                : new rr_bt::Ledger(params_.frame_id));
    const rr_bt::LedgerResult lr=candidate_ledger->accept(last_eval_,
        rr_bt::FluxSeam::quadrupole_only(params_.frame_id));
    if (lr.code!=rr_bt::LedgerCode::accepted&&
        lr.code!=rr_bt::LedgerCode::initialized) {
        res.stop_reason="rr_bt_ledger_refused";return res;
    }

    if (have_rest_prev_) {
        SpecificImpulseResult ir;
        if (!prepare_specific_trapezoidal_impulse(t-prev_rest_t_,position,pm,
                prev_rest_rate_,last_flux_eval_.specific_momentum_rate,
                prev_rest_velocity_,velocity,ir)) {
            res.stop_reason="rr_bt_impulse_invalid";return res;
        }
        res.applied=true;
        for (int k=0;k<3;++k){res.dJ[k]=ir.dJ[k];res.dP[k]=ir.dP[k];}
        res.work_quadrature=ir.work_quadrature;
        res.dEps=ir.work_quadrature;
        res.delta_s=std::move(ir.delta_s);
        res.specific_work_increment=std::move(ir.specific_work_increment);
    }
    if (next_rest_token_==0) {
        res.stop_reason="rr_bt_proposal_token_exhausted";
        return res;
    }
    rest_proposal_pending_=true;
    pending_rest_applied_=res.applied;
    pending_rest_t_=t;
    pending_rest_rate_=last_flux_eval_.specific_momentum_rate;
    pending_rest_velocity_=velocity;
    pending_rest_ledger_=std::move(candidate_ledger);
    pending_rest_token_=next_rest_token_++;
    res.needs_commit=true;
    res.proposal_token=pending_rest_token_;
    res.ok=true;res.stop_reason="";return res;
}

bool Production::commit_rest_mass_endpoint(std::uint64_t proposal_token) {
    if (!rest_proposal_pending_ || proposal_token==0 ||
        proposal_token!=pending_rest_token_ || !pending_rest_ledger_)
        return false;
    ledger_=std::move(pending_rest_ledger_);
    prev_rest_rate_=std::move(pending_rest_rate_);
    prev_rest_velocity_=std::move(pending_rest_velocity_);
    prev_rest_t_=pending_rest_t_;
    have_rest_prev_=true;
    if (pending_rest_applied_) ++applied_steps_;
    rest_proposal_pending_=false;
    pending_rest_applied_=false;
    pending_rest_token_=0;
    return true;
}

bool Production::notify_particle_set_changed(long long accepted_step,double t,
                                             long long removed_count) {
    if (!params_.requal_on_source_change) return false;
    if (rest_proposal_pending_) return false;
    if (!(removed_count>0) || !finite(t)) return false;
    using_rest_mass_=true;
    // The trapezoid anchor and every stale per-particle evaluation die with
    // the particle set: both are sized to the pre-removal N, and an impulse
    // straddling the compaction would apply a pre-removal rate to
    // re-indexed matter.  (The legacy grid-path anchor is cleared for the
    // same reason; the production evolver never arms it.)
    have_rest_prev_=false;
    prev_rest_rate_.clear();
    prev_rest_velocity_.clear();
    have_prev_=false;
    prev_force_.clear();
    prev_power_.clear();
    if (!rest_flux_evaluation_ever_valid_) {
        // A removal BEFORE the first activation: the startup derivative
        // wait was timing refusals of a history that no longer exists, so
        // its one-span clock restarts with the fresh startup (the row
        // counter stays monotone).
        derivative_wait_started_=false;
        derivative_wait_start_time_=std::numeric_limits<double>::quiet_NaN();
        derivative_wait_duration_=0.0;
    }
    last_flux_eval_={};
    last_eval_={};
    last_rest_source_={};
    // No work or torque accrues across the gap; the post-requalification
    // anchor re-initializes the trapezoid endpoint, totals preserved.
    if (ledger_) ledger_->rebase_for_gap();
    // A launch-frame fit still in progress was sampling the pre-removal set;
    // restart it on the survivors (reporting frame only, never forced).
    if (!report_frame_) { buffer_.clear(); buffer_.shrink_to_fit(); }
    // The derivative history is not evidence across the jump.
    flux_module_->reset_for_source_change();
    if (!requal_active_) {
        requal_active_=true;
        ++requal_episodes_;
        if (requal_episodes_==1) requal_first_time_=t;
    } else {
        ++requal_restarts_;
    }
    requal_derivative_wait_started_=false;
    requal_derivative_wait_start_time_=
        std::numeric_limits<double>::quiet_NaN();
    requal_last_event_step_=accepted_step;
    requal_last_event_time_=t;
    requal_removed_total_+=removed_count;
    return true;
}

} } // namespace xcfc::rr_bt_bridge
