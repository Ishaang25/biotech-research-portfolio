"""Run every project's test suite from the portfolio root.

Each project's tests do a flat ``sys.path.insert(0, .../src)`` and import a
bare ``core`` module, so a single ``pytest`` invocation from the root
cross-contaminates ``sys.modules`` between projects with the same basename.
Running pytest once PER PROJECT (separate interpreter, separate
``sys.modules``) is the reliable way to run the whole-repo suite, and it is
what each project's "reproduce" command in its report already documents.

Usage:  python scripts/run_all_tests.py            (all 20 projects)
        python scripts/run_all_tests.py 08 15       (a subset)
"""
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ALL = [f"project_{i:02d}" for i in range(1, 21)]


def main() -> int:
    sel = sys.argv[1:] or ALL
    ok = []
    failed = []
    skip = []
    for proj in sel:
        pdir = ROOT / proj
        if not pdir.exists():
            print(f"[SKIP] {proj}: not found")
            continue
        t0 = time.time()
        r = subprocess.run(
            [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider"],
            cwd=pdir,
            capture_output=True,
            text=True,
            env={**__import__("os").environ, "PYTHONIOENCODING": "utf-8"},
        )
        secs = time.time() - t0
        tail = " | ".join(
            line for line in r.stdout.strip().splitlines() if line.strip()
        )[-200:]
        # Exploratory-tier projects have no (or empty) test dirs; pytest
        # reports "no tests ran" - classify that as SKIP, not FAIL.
        no_tests = "no tests ran" in r.stdout
        if r.returncode != 0 and not no_tests:
            status = "FAIL"
            failed.append(proj)
        elif no_tests:
            status = "SKIP"
            skip.append(proj)
        else:
            status = "PASS"
            ok.append(proj)
        print(f"[{status}] {proj} ({secs:.1f}s) {tail}")
    print()
    print(f"projects: {len(sel)}  passed: {len(ok)}  skipped(no tests): {len(skip)}"
          f"  failed: {len(failed)}")
    if skip:
        print(f"skipped: {', '.join(skip)}")
    if failed:
        print(f"failed: {', '.join(failed)}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
