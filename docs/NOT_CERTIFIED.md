# What is NOT certified

A short, standing list of the gaps between "the code does this" and "this is
established". It exists because the two are easy to conflate in a repository
where the code compiles, the tests pass, and the receipts are detailed.

Default scope and the separate implemented/tested/certified states are
canonical in [`STATUS_MATRIX.md`](STATUS_MATRIX.md).

Rule of the list: an item leaves it only when a RUN produces the receipts,
never when the implementation looks right.

"Merger test" below means a full merger simulation at low, fixed particle
number: about 1000 to 1200 particles per star.

---

## Implemented, with live-validation gaps

| # | what | evidence that is missing |
|---|---|---|
| 1 | **The compiled right-physics defaults** (positive-duration binary hold). Merger tests have run with the full default set as selected by the resolver. | There is no A/B that switches the defaults off and compares bit for bit against the same choices made with explicit flags, and the fixed-N evidence stops at 1200 particles per star. Running with the defaults is not a general physics certification. |
| 2 | **Removal + reaction composition v2** (`--gw-reaction-requal-on-removal`), off by default. Unit-test covered in the bridge and module suites. | There is no merger test that composes an escaper removal with an armed `bt25`. |
| 3 | Combustion + artificial viscosity: tested in full runs, so it is listed in the next table as item 6b. | — |
| 4 | **The merged core-guard variable** (`--bin-core-guard-merged-maxrho`), on by default with the merger guard. Selected and latched in merger tests with combustion; therefore implemented and tested in full runs. | The case that motivated the variable, a false guard stop long after the merger of a quark star with a neutron star, has not been repeated with it. |
| 4b | **Combustion + escaper removal** (`--combustion-escaper-removal`). Implemented in the shipped source, off by default, never tested in a full run. Combustion makes default removal yield; the two compose only when `--remove-escapers` and `--combustion-escaper-removal` are both given explicitly. | No harness in `src/tests/` and no selftest arm references the switch, and there is no merger test of the composition. |

## Tested in full runs, but not certified

| # | what | why it is not enough |
|---|---|---|
| 5 | **Escaper removal.** Works as designed in one quark star + neutron star merger test: no mass collects at the box wall (`m_out_box_max = 0`), and the M0 and events ledgers close exactly. | One test, N = 1000/star, no matched control. The same merger without removal can be compared only up to the first removal. |
| 6 | **`bt25` radiation reaction**, off by default. Operational through post-merger; both validity edges measured. | No matched reaction-off/on family, no quasi-circular validation; `J_status` and `ADM_status` are `NOT_EVALUABLE` by design and `campaign_certified` is false. |
| 6b | **Combustion + artificial viscosity.** Tested in two mergers: one with 27 conversions (every identity check passed, implicit-kick2 residual 3.4e-16) and one with 35 conversions (exact event closure). | One resolution per test, one fixed speed law. Only the second test has a twin without combustion. Nothing may be said about burning + AV *causing* the collapse that the first test reached; see item 8c. |
| 6c | **M0 conservation verdict on a collapse-stopped material-AV run.** In the shipped source the thermodynamic validator and the AV schedule verdicts key on the same `collapse_imminent` whitelist. | Merger tests made before the two were aligned reported `RUN_NOT_ACCEPTED` with `M0_total_change` exactly 0, and they were not repeated. That verdict came from the older logic, not from the measurement. |

## Structural — no certificate exists to be earned yet

| # | what | statement to make instead |
|---|---|---|
| 7 | **ADM conservation on a burning run.** The endpoint ADM replay does not refuse combustion (it is species-aware end to end). The replay can still be blocked at the end by the stop itself: a run that stops because matter left the grid (`mass_left_grid`) gets no final replay (`allow_reason = blocked_stop_reason`). One burning merger test produced an endpoint replay pair at the `collapse_imminent` instrument endpoint, with about 1.03% replay ADM drift. | That single test is fixed-N diagnostic evidence with drift above the preferred 1% tier; it is not ADM conservation. On a run without an endpoint pair, quote the ADM numbers as falloff/stage diagnostics on a KDK half-state. `run_report.py` and `explain_run.py` print which case applies. |
| 8 | **Burning front speed at production resolution.** Worse than a bias: in the merger test where this was measured, the prescribed 0.03c supplied only 4–52% (median 36%) of each conversion's gap closure — the rest was material advection through the re-anchoring ratchet, and a purely countdown-paced front would have produced ZERO conversions in that window. | Quote the PRESCRIBED speed and say it is prescribed AND that it did not pace the front. No test has a post-contact window long enough for one particle layer at the prescribed speed (~0.4 ms at this resolution). One test with a sound-speed front (`--burn-cs-frac`, 1133 conversions at fixed N) exists; it is a detonation proxy, not a calibrated front measurement. |
| 8b | **The maximum-mass argument for a collapse.** In the burning quark star + neutron star test that reached the collapse detector, the claim that the total rest mass M0 = 3.1363 exceeds the product (quark) branch's cold maximum baryon mass even at 100% conversion rests on separate TOV integrations, **present on no receipt**. | Say that the argument is arithmetic, not a receipt. No receipt records the cold maximum baryon mass for `configs/eos_QS_B135_a4075.cfg` or `configs/eos_NS_SFHoHD.cfg` (a `star ... --relax 0` TOV probe on each is the form such a receipt takes). |
| 8c | **Any statement that burning helped, hastened or delayed the collapse.** Not established. The burning test that reached the collapse detector has no control: no test without combustion shares its stars, launch, box and numerical settings. One matched pair of tests exists (1195 particles per star, `--burn-v 0.03`, the two differing only in the combustion controls): both stop at the `collapse_imminent` instrument endpoint at essentially the same time (t = 175.45 without burning, t = 175.52 with 35 conversions). | Say that this one pair does not show burning causing, hastening or delaying the contraction endpoint, and say no more. It is one pair, one resolution, one speed law, with about 1.2% endpoint J drift; it is not a causal measurement. |
| 8d | **Prompt radiation (`--burn-radiated-fraction F > 0`).** Never tested in a full run. The only nonzero values ever exercised are `F = 0.10` and `F = 0.05` in a module unit test (`src/tests/xcfc_combustion_test.cpp`) that links the combustion and primitive-recovery translation units only — no evolve loop, no metric, and only three of the seven ledger components asserted. | Say the flag is implemented and unit-tested but not tested in a full run, and that every merger test to date assumed complete heat retention (`F = 0`). Any production use of the flag is its first full run. |
| 9 | **`bds25`.** Not implemented; the selector name is recognized and refused. | Nothing to quote. |

---

**Related:** [`STATUS_MATRIX.md`](STATUS_MATRIX.md) (defaults and
certification status per capability),
[`GW_RADIATION_CERTIFICATION.md`](GW_RADIATION_CERTIFICATION.md) (the
radiation-reaction evidence and its limits),
[`EXAMPLES_XCFC.md`](EXAMPLES_XCFC.md) (worked examples).
