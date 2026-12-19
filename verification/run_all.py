"""Run the tests of the paper's algorithm (Tests 1 and 3); logs go to results/<test>.log.

The side tests (2, 4-7) live in ../extras/verification/."""
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
TESTS = [
    ("test1", ["test1_orbits.py"]),
    ("test3", ["test3_algorithm.py", "11", "25", "16"]),
]


def main():
    (HERE / "results").mkdir(exist_ok=True)
    summary = []
    for name, args in TESTS:
        t0 = time.time()
        proc = subprocess.run([sys.executable, *args], cwd=HERE, capture_output=True, text=True, encoding="utf-8")
        log = proc.stdout + proc.stderr
        (HERE / "results" / f"{name}.log").write_text(log, encoding="utf-8")
        n_pass, n_fail = log.count("[PASS]"), log.count("[FAIL]")
        summary.append(f"{name}: {n_pass} pass, {n_fail} fail, exit {proc.returncode}, {time.time() - t0:.1f}s")
        print(summary[-1], flush=True)
    (HERE / "results" / "summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
