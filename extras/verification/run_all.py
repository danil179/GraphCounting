"""Run the side tests (claims of the source document not used by the paper); logs go to results/<test>.log."""
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
TESTS = [
    ("test2", ["test2_hessenberg.py"]),
    ("test4", ["test4_hypercontractive.py", "10"]),
    ("test5", ["test5_gram.py", "8"]),
    ("test6", ["test6_poles.py", "36"]),
    ("test7", ["test7_order4.py"]),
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
