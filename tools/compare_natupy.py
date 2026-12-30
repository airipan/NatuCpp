"""Compare natucpp with the original NatuPy on real motions, for all 36 cases.

Usage: PYTHONPATH=path/to/NatuPy/src python3 tools/compare_natupy.py path/to/natucpp
Exits 1 if any displacement differs by more than one unit in the last printed digit (1e-6 mm).
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path

from natupy import CONDITIONS, VOLUMES_ML

DATA = Path(__file__).resolve().parent.parent / "tests" / "data"
MOTIONS = ["run_unseen.csv", "dance.csv"]
TUNINGS = [[], ["--side", "R", "--softness", "1.5", "--damping", "0.5"]]


def output(command):
    return subprocess.run(command, check=True, stdout=subprocess.PIPE).stdout.decode()


def compare(case):
    """The largest difference in mm, and whether the two texts are identical."""
    motion, volume, condition, tuning = case
    args = [str(DATA / motion), "--volume", f"{volume:g}", "--condition", condition, "--adult", *tuning]
    a, b = output([sys.executable, "-m", "natupy", *args]), output([sys.argv[1], *args])
    rows_a, rows_b = ([x.split(",") for x in t.splitlines()] for t in (a, b))
    if rows_a[0] != rows_b[0] or [(r[0], len(r)) for r in rows_a] != [(r[0], len(r)) for r in rows_b]:
        sys.exit(f"FAIL {args}: different layout")
    worst = max(abs(float(x) - float(y)) for r, s in zip(rows_a[1:], rows_b[1:]) for x, y in zip(r[1:], s[1:]))
    return worst, a == b


# Threads are enough: the work happens in the two commands. Half the cores leaves the computer usable.
with ThreadPoolExecutor(max(1, (os.cpu_count() or 2) // 2)) as pool:
    results = list(pool.map(compare, product(MOTIONS, VOLUMES_ML, CONDITIONS, TUNINGS)))
worst = max(w for w, _ in results)
print(f"{len(results)} runs, {sum(s for _, s in results)} with identical text, largest difference {worst:.3g} mm")
sys.exit(worst > 1.5e-6)
