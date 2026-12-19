"""Test 1 -- Spectral orbit formula (Lemma 1.1 / Step 1 of Theorem 1.1).

c(pi) = (1/2)(-D_1 + D_2 + sum_d phi(d) D_d^2)  vs. the classical Redfield-Polya exponent,
vs. brute-force orbit counting of explicit permutations on the C(n,2) vertex pairs.
"""
import itertools
from math import factorial
from common import (partitions, mult, c_classical, c_spectral, g_burnside, z_of,
                    OEIS_A000088, Report)


def cycle_type(perm):
    n, seen, m = len(perm), [False] * len(perm), {}
    for i in range(n):
        if not seen[i]:
            L, j = 0, i
            while not seen[j]:
                seen[j] = True
                j = perm[j]
                L += 1
            m[L] = m.get(L, 0) + 1
    return m


def edge_orbits(perm):
    n = len(perm)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    idx = {e: t for t, e in enumerate(edges)}
    seen, orbits = [False] * len(edges), 0
    for t in range(len(edges)):
        if not seen[t]:
            orbits += 1
            u = t
            while not seen[u]:
                seen[u] = True
                a, b = edges[u]
                pa, pb = perm[a], perm[b]
                u = idx[(min(pa, pb), max(pa, pb))]
    return orbits


def canonical_count(n):
    """Count graphs on n vertices up to isomorphism by canonical forms (independent check)."""
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    perms = list(itertools.permutations(range(n)))
    eidx = {e: t for t, e in enumerate(edges)}
    perm_maps = []
    for p in perms:
        perm_maps.append([eidx[(min(p[a], p[b]), max(p[a], p[b]))] for a, b in edges])
    seen = set()
    for mask in range(1 << len(edges)):
        best = None
        for pm in perm_maps:
            img = 0
            for t in range(len(edges)):
                if mask >> t & 1:
                    img |= 1 << pm[t]
            if best is None or img < best:
                best = img
        seen.add(best)
    return len(seen)


def main():
    R = Report("Test 1: spectral orbit formula")

    # (a) classical vs spectral for every partition, n <= 15
    bad, total = [], 0
    for n in range(1, 16):
        for lam in partitions(n):
            m = mult(lam)
            total += 1
            if c_classical(m) != c_spectral(m, n):
                bad.append((n, lam))
    R.check(not bad, "classical == spectral exponent for all partitions, n = 1..15",
            f"{total} partitions checked" + (f"; mismatches {bad[:5]}" if bad else ""))

    # (b) brute-force orbit counting on every permutation of S_n, n <= 7
    bad, total = [], 0
    for n in range(1, 8):
        for perm in itertools.permutations(range(n)):
            m = cycle_type(perm)
            total += 1
            if edge_orbits(perm) != c_spectral(m, n):
                bad.append((n, perm))
    R.check(not bad, "brute-force edge orbits == spectral formula for every pi in S_n, n = 1..7",
            f"{total} permutations checked")

    # (c) g_n from the spectral formula vs Burnside(classical) vs OEIS
    ok_all = True
    for n in range(0, 20):
        nf = factorial(n)
        spec = sum((nf // z_of(mult(l))) * 2 ** c_spectral(mult(l), max(n, 1)) for l in partitions(n)) // nf if n else 1
        clas = g_burnside(n) if n else 1
        ok = spec == clas == OEIS_A000088[n]
        ok_all &= ok
        if not ok:
            R.check(False, f"g_{n}", f"spectral={spec} classical={clas} oeis={OEIS_A000088[n]}")
    R.check(ok_all, "g_n (spectral) == g_n (classical Burnside) == OEIS A000088, n = 0..19")

    # (d) fully independent canonical-form enumeration
    for n in range(1, 6):
        cc = canonical_count(n)
        R.check(cc == OEIS_A000088[n], f"canonical-form enumeration n={n}", f"{cc} graphs")

    return R.finish()


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
