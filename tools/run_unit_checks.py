#!/usr/bin/env python3
"""Run the automatic, non-physical Group A checks.

This runner is deliberately allow-list based.  It has no "run all" option:
tests that call ``evolve()`` or solve a physical star/initial-data model need
the owner's explicit approval and are always reported as skipped here.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from urllib.parse import unquote


ROOT = Path(__file__).resolve().parents[1]

# Executable name, arguments.  Arguments containing {work} are expanded to the
# temporary working directory.  xcfc_tov_test is admitted only through its
# early, non-physical C1 sampler branch.
CPP_GROUP_A: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("xcfc_av_switch_test", ()),
    ("xcfc_binary_relax_test", ()),
    ("xcfc_cohesive_evolve_test", ()),
    ("xcfc_combustion_test", ()),
    ("xcfc_exact_j_test", ()),
    ("xcfc_gradh_status_test", ()),
    ("xcfc_id_status_test", ()),
    (
        "xcfc_isotropy_test",
        ("--out", "{work}/xcfc_isotropy.json", "--threads", "2"),
    ),
    ("xcfc_material_av_test", ()),
    ("xcfc_mixed_eos_test", ()),
    ("xcfc_prim_test", ()),
    ("xcfc_rr_bt_bridge_test", ()),
    ("xcfc_rr_bt_test", ()),
    ("xcfc_strange_eos_test", ()),
    ("xcfc_tensile_test", ()),
    ("xcfc_tov_test", ("--c1-selftest", "--threads", "2")),
)

PYTHON_GROUP_A: tuple[tuple[str, tuple[str, ...]], ...] = (
    (
        "python: validate_xcfc_qsqs unittest",
        (
            "-m",
            "unittest",
            "discover",
            "-s",
            "{root}/tests",
            "-p",
            "test_validate_xcfc_qsqs.py",
        ),
    ),
    ("python: reader selftest", ("{root}/analysis/reader.py", "--selftest")),
    ("python: baryons selftest", ("{root}/analysis/baryons.py", "--selftest")),
    (
        "python: temperature selftest",
        ("{root}/analysis/temperature.py", "--selftest"),
    ),
    (
        "python: run_report selftest",
        (
            "{root}/tools/run_report.py",
            "--selftest",
            "--selftest-dir",
            "{work}/run_report",
        ),
    ),
    (
        "python: remnant_omega_profile selftest",
        ("{root}/tools/remnant_omega_profile.py", "--selftest"),
    ),
    (
        "python: xcfc_gw_flux selftest",
        ("{root}/tools/xcfc_gw_flux.py", "--selftest"),
    ),
    (
        "python: xcfc_gw_plot selftest",
        ("{root}/tools/xcfc_gw_plot.py", "--selftest"),
    ),
    (
        "python: tidal_love_measure selftest",
        ("{root}/tools/tidal_love_measure.py", "--selftest"),
    ),
)

# These lists are output on every run.  They are not executable through this
# program, so a typo or convenience flag cannot silently broaden CI scope.
GROUP_B_SKIPS: tuple[tuple[str, str], ...] = (
    ("xcfc_binary_id_test", "builds physical TOV/static initial data"),
    ("xcfc_id_test", "physical ID scans exceed N<=1200"),
    ("xcfc_strange_tov_test", "solves physical TOV models"),
    ("xcfc_surface_id_test", "solves physical TOV/static initial data"),
    ("xcfc_surface_test", "physical particle ladders include N=2000 and N=4000"),
    ("xcfc_tov_test (default mode)", "physical scans reach N=100000"),
    ("tidal_love_tov.py --selftest", "solves physical TOV models"),
    ("tidal_love.py --selftest", "invokes the physical TOV suite"),
)

GROUP_C_SKIPS: tuple[tuple[str, str], ...] = (
    (
        "production --selftest",
        "builds a ~3995-particle physical ID and calls evolve(); also exceeds N<=1200",
    ),
    ("xcfc_combustion_evolve_test", "calls evolve()"),
    ("xcfc_mixed_evolve_test", "calls evolve(), including refusal arms"),
    ("xcfc_tensile_material_test", "calls evolve()"),
)

DIAGNOSTIC_SKIPS: tuple[tuple[str, str], ...] = (
    ("xcfc_prim_negp_sweep", "diagnostic sweep returns zero for scientific failures"),
    ("xcfc_test", "long 32^3..192^3 solver/performance study"),
    ("xcfc_vector_test", "writes PASS/REVIEW but unconditionally returns zero"),
    ("tools/archive selftests", "archived campaign diagnostics are not CI gates"),
)


MARKDOWN_LINK = re.compile(
    r"!?\[[^\]]*\]\(\s*(?P<target><[^>]+>|[^\s\)]+)"
)
MARKDOWN_REFERENCE = re.compile(
    r"^\s*\[[^\]]+\]:\s*(?P<target><[^>]+>|\S+)"
)

# (file, target prefix) pairs for links that intentionally point at evidence
# excluded from the repository.  The list is empty: every local link must
# resolve.  Keep any entry file- and prefix-specific; do not add a general
# missing-link escape hatch.
MISSING_EVIDENCE_LINK_EXCLUSIONS: tuple[tuple[str, str], ...] = ()


def _expand(parts: tuple[str, ...], work: Path) -> list[str]:
    values = {"root": str(ROOT), "work": str(work)}
    return [part.format(**values) for part in parts]


def _tail(text: str, limit: int = 80) -> str:
    lines = text.rstrip().splitlines()
    return "\n".join(lines[-limit:])


def _run_command(
    label: str,
    command: list[str],
    *,
    cwd: Path,
    env: dict[str, str],
    timeout_seconds: int,
) -> bool:
    print(f"[RUN ] {label}")
    try:
        completed = subprocess.run(
            command,
            cwd=cwd,
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=timeout_seconds,
            check=False,
        )
    except FileNotFoundError as exc:
        print(f"[FAIL] {label}: {exc}")
        return False
    except subprocess.TimeoutExpired as exc:
        print(f"[FAIL] {label}: timed out after {timeout_seconds}s")
        if exc.stdout:
            print(_tail(str(exc.stdout)))
        if exc.stderr:
            print(_tail(str(exc.stderr)))
        return False

    if completed.returncode == 0:
        print(f"[PASS] {label}")
        return True

    print(f"[FAIL] {label}: exit {completed.returncode}")
    if completed.stdout.strip():
        print("  stdout (tail):")
        print(_tail(completed.stdout))
    if completed.stderr.strip():
        print("  stderr (tail):")
        print(_tail(completed.stderr))
    return False


def _workspace_markdown() -> tuple[list[Path], str | None]:
    completed = subprocess.run(
        [
            "git",
            "-C",
            str(ROOT),
            "ls-files",
            "--cached",
            "--others",
            "--exclude-standard",
            "-z",
            "--",
            "*.md",
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=False,
    )
    if completed.returncode != 0:
        detail = completed.stderr.decode("utf-8", errors="replace").strip()
        return [], f"git ls-files failed: {detail}"
    names = completed.stdout.decode("utf-8", errors="strict").split("\0")
    files = [ROOT / name for name in names if name and not name.startswith("docs/archive/")]
    return files, None


def _excluded_missing_link(relative_file: str, target: str) -> bool:
    normalized = target.replace("\\", "/")
    return any(
        relative_file == allowed_file and normalized.startswith(allowed_prefix)
        for allowed_file, allowed_prefix in MISSING_EVIDENCE_LINK_EXCLUSIONS
    )


def _check_link(relative_file: str, source: Path, target: str) -> str | None:
    target = target.strip()
    if target.startswith("<") and target.endswith(">"):
        target = target[1:-1]
    if not target or target.startswith("#"):
        return None
    lowered = target.lower()
    if lowered.startswith(("http://", "https://", "mailto:", "data:", "ftp://", "//")):
        return None
    if _excluded_missing_link(relative_file, target):
        return None

    path_text = unquote(target.split("#", 1)[0].split("?", 1)[0])
    if not path_text:
        return None
    if path_text.startswith("/"):
        destination = ROOT / path_text.lstrip("/")
    else:
        destination = source.parent / path_text
    if destination.exists():
        return None
    return target


def _docs_link_sanity() -> tuple[bool, str]:
    markdown, error = _workspace_markdown()
    if error:
        return False, error

    failures: list[str] = []
    checked = 0
    for source in markdown:
        relative_file = source.relative_to(ROOT).as_posix()
        try:
            lines = source.read_text(encoding="utf-8").splitlines()
        except (OSError, UnicodeError) as exc:
            failures.append(f"{relative_file}: cannot read as UTF-8: {exc}")
            continue

        in_fence = False
        for line_number, line in enumerate(lines, start=1):
            stripped = line.lstrip()
            if stripped.startswith("```") or stripped.startswith("~~~"):
                in_fence = not in_fence
                continue
            if in_fence:
                continue
            if line.startswith(("<<<<<<< ", ">>>>>>> ")):
                failures.append(f"{relative_file}:{line_number}: merge marker")
            matches = list(MARKDOWN_LINK.finditer(line))
            reference = MARKDOWN_REFERENCE.match(line)
            if reference:
                matches.append(reference)
            for match in matches:
                target = match.group("target")
                checked += 1
                missing = _check_link(relative_file, source, target)
                if missing is not None:
                    failures.append(
                        f"{relative_file}:{line_number}: missing local target {missing}"
                    )

    if failures:
        return False, "\n".join(failures)
    return True, f"{len(markdown)} Markdown files, {checked} links checked"


def _print_skips() -> None:
    for label, reason in GROUP_B_SKIPS:
        print(f"[SKIP] B {label}: {reason}")
    for label, reason in GROUP_C_SKIPS:
        print(f"[SKIP] C {label}: {reason}")
    for label, reason in DIAGNOSTIC_SKIPS:
        print(f"[SKIP] diagnostic {label}: {reason}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bin-dir",
        type=Path,
        default=ROOT,
        help="directory containing the compiled Group A .exe files",
    )
    parser.add_argument(
        "--threads",
        type=int,
        choices=(1, 2),
        default=2,
        help="OpenMP thread ceiling (only 1 or 2 are accepted)",
    )
    parser.add_argument(
        "--timeout-seconds",
        type=int,
        default=900,
        help="per-check timeout",
    )
    args = parser.parse_args(argv)
    if args.timeout_seconds < 1:
        parser.error("--timeout-seconds must be positive")

    bin_dir = args.bin_dir.resolve()
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(args.threads)
    env["OMP_THREAD_LIMIT"] = str(args.threads)
    env["OMP_DYNAMIC"] = "FALSE"
    env["MPLBACKEND"] = "Agg"

    _print_skips()
    passed = 0
    failed = 0
    with tempfile.TemporaryDirectory(prefix="sph_merger_group_a_") as raw_work:
        work = Path(raw_work)
        (work / "tests").mkdir()

        for name, argument_template in CPP_GROUP_A:
            executable = bin_dir / f"{name}.exe"
            command = [str(executable), *_expand(argument_template, work)]
            if _run_command(
                f"C++: {name}",
                command,
                cwd=work,
                env=env,
                timeout_seconds=args.timeout_seconds,
            ):
                passed += 1
            else:
                failed += 1

        for label, argument_template in PYTHON_GROUP_A:
            command = [sys.executable, *_expand(argument_template, work)]
            if _run_command(
                label,
                command,
                cwd=work,
                env=env,
                timeout_seconds=args.timeout_seconds,
            ):
                passed += 1
            else:
                failed += 1

    print("[RUN ] docs/link sanity")
    docs_ok, docs_detail = _docs_link_sanity()
    if docs_ok:
        print(f"[PASS] docs/link sanity: {docs_detail}")
        passed += 1
    else:
        print("[FAIL] docs/link sanity")
        print(docs_detail)
        failed += 1

    print(f"Group A summary: {passed} passed, {failed} failed")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
