"""Test 5 -- Gram positivity of B(q), G(q) (Theorem 2.3) and the Total Positivity Conjecture 2.4.

b_{n,m}(q) = sum_{lambda |- n, mu |- m} q^{b(lambda,mu)} / (z_lambda z_mu)       (bipartite, sides fixed)
g_{n,m}(q) = sum q^{c(lambda) + c(mu) + b(lambda,mu)} / (z_lambda z_mu)          (bicoloured)
"""
import itertools
import sys
from fractions import Fraction
from math import gcd, factorial
import sympy as sp
from sympy.polys.matrices import DomainMatrix
import sys as _sys, pathlib as _pl  # shared helpers live in verification/common.py
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "verification"))
from common import partitions, mult, z_of, c_spectral, Report

PART_CACHE = {}


def parts_of(n):
    if n not in PART_CACHE:
        PART_CACHE[n] = [(mult(l), z_of(mult(l))) for l in partitions(n)]
    return PART_CACHE[n]


def bexp(m1, m2):
    return sum(a * b * gcd(j, k) for j, a in m1.items() for k, b in m2.items())


def b_entry(n, m, q):
    tot = Fraction(0)
    for m1, z1 in parts_of(n):
        for m2, z2 in parts_of(m):
            tot += Fraction(q) ** bexp(m1, m2) / (z1 * z2)
    return tot


def g_entry(n, m, q):
    tot = Fraction(0)
    for m1, z1 in parts_of(n):
        c1 = c_spectral(m1, max(n, 1)) if n else 0
        for m2, z2 in parts_of(m):
            c2 = c_spectral(m2, max(m, 1)) if m else 0
            tot += Fraction(q) ** (c1 + c2 + bexp(m1, m2)) / (z1 * z2)
    return tot


def det_frac(M):
    """Exact determinant of a small matrix of Fractions (Gaussian elimination)."""
    M = [row[:] for row in M]
    n, det = len(M), Fraction(1)
    for i in range(n):
        piv = next((r for r in range(i, n) if M[r][i] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != i:
            M[i], M[piv] = M[piv], M[i]
            det = -det
        det *= M[i][i]
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            if f:
                for c in range(i, n):
                    M[r][c] -= f * M[i][c]
    return det


def det_int(M):
    """Bareiss fraction-free determinant for integer matrices."""
    M = [row[:] for row in M]
    n, sign, prev = len(M), 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            sw = next((r for r in range(k + 1, n) if M[r][k] != 0), None)
            if sw is None:
                return 0
            M[k], M[sw] = M[sw], M[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


def brute_bipartite(n, m):
    """Bipartite graphs with fixed sides of sizes n, m up to side-preserving isomorphism (canonical forms)."""
    pairs = [(i, j) for i in range(n) for j in range(m)]
    idx = {p: t for t, p in enumerate(pairs)}
    maps = []
    for s in itertools.permutations(range(n)):
        for t in itertools.permutations(range(m)):
            maps.append([idx[(s[i], t[j])] for i, j in pairs])
    seen = set()
    for mask in range(1 << len(pairs)):
        best = min(sum(1 << pm[e] for e in range(len(pairs)) if mask >> e & 1) for pm in maps)
        seen.add(best)
    return len(seen)


def main():
    R = Report("Test 5: Gram positivity & total positivity of B(q)")
    K = int(sys.argv[1]) if len(sys.argv) > 1 else 10      # size of the B(2) block tested for TP

    B2 = [[b_entry(n, m, 2) for m in range(K)] for n in range(K)]
    assert all(x.denominator == 1 for row in B2 for x in row)
    B2i = [[int(x) for x in row] for row in B2]
    R.check([r[:4] for r in B2i[:4]] == [[1, 1, 1, 1], [1, 2, 3, 4], [1, 3, 7, 13], [1, 4, 13, 36]],
            "4x4 block of B(2) matches the document")
    R.note("B(2) rows 0..5", str([r[:6] for r in B2i[:6]]))
    for n in range(1, 4):
        for m in range(n, 4):
            bb = brute_bipartite(n, m)
            R.check(bb == B2i[n][m], f"brute-force bipartite count b_{{{n},{m}}}(2)", str(bb))

    # Theorem 2.3: leading principal minors of B(q), G(q) for several q > 1
    for q in (Fraction(2), Fraction(3), Fraction(11, 10), Fraction(101, 100)):
        kk = 8 if q.denominator == 1 else 6
        Bq = [[b_entry(n, m, q) for m in range(kk)] for n in range(kk)]
        Gq = [[g_entry(n, m, q) for m in range(kk)] for n in range(kk)]
        bm = [det_frac([r[:k] for r in Bq[:k]]) for k in range(1, kk + 1)]
        gm = [det_frac([r[:k] for r in Gq[:k]]) for k in range(1, kk + 1)]
        R.check(all(x > 0 for x in bm) and all(x > 0 for x in gm),
                f"q={q}: all leading principal minors of B(q), G(q) up to {kk}x{kk} are > 0",
                f"smallest B minor ~ {float(min(bm)):.3g}")
    q = Fraction(1)
    B1 = [[b_entry(n, m, q) for m in range(3)] for n in range(3)]
    R.check(det_frac([r[:2] for r in B1[:2]]) == 0, "q=1: leading 2x2 minor vanishes (phase transition)")
    q = Fraction(9, 10)
    R.check(det_frac([[b_entry(n, m, q) for m in range(2)] for n in range(2)]) < 0, "q=0.9: leading 2x2 minor < 0")

    # Conjecture 2.4: ALL minors of the K x K block of B(2)
    worst = {}
    neg = []
    for k in range(1, K + 1):
        cnt, mn = 0, None
        for rows in itertools.combinations(range(K), k):
            for cols in itertools.combinations(range(K), k):
                d = det_int([[B2i[r][c] for c in cols] for r in rows])
                cnt += 1
                if mn is None or d < mn[0]:
                    mn = (d, rows, cols)
                if d <= 0:
                    neg.append((k, rows, cols, d))
        worst[k] = (cnt, mn)
    R.check(not neg, f"Conjecture 2.4: every minor (all sizes 1..{K}) of the {K}x{K} block of B(2) is > 0",
            f"{sum(v[0] for v in worst.values())} minors" + (f"; NON-POSITIVE: {neg[:3]}" if neg else ""))
    R.note("smallest minor per size", "; ".join(f"k={k}: {v[1][0]}" for k, v in worst.items()))

    # Independent recomputation of b_{n,m}(2) by explicit cycle decomposition on the n x m cell set
    def rep_perm(m):
        perm, start = [], 0
        for k in sorted(m):
            for _ in range(m[k]):
                perm += [start + (i + 1) % k for i in range(k)]
                start += k
        return perm

    def cell_orbits(s, t_):
        n, m = len(s), len(t_)
        seen, orb = [[False] * m for _ in range(n)], 0
        for i in range(n):
            for j in range(m):
                if not seen[i][j]:
                    orb += 1
                    a, b = i, j
                    while not seen[a][b]:
                        seen[a][b] = True
                        a, b = s[a], t_[b]
        return orb

    ok = True
    for n in range(0, 8):
        for m in range(0, 8):
            tot = Fraction(0)
            for m1, z1 in parts_of(n):
                for m2, z2 in parts_of(m):
                    tot += Fraction(2 ** cell_orbits(rep_perm(m1), rep_perm(m2)), z1 * z2)
            ok &= tot == B2i[n][m]
    R.check(ok, "b_{n,m}(2), 0<=n,m<=7, recomputed by explicit cycle decomposition on cells (no gcd formula)")
    R.check([B2i[n][n] for n in range(min(K, 8))] == [1, 2, 7, 36, 317, 5624, 251610, 33642660][:min(K, 8)],
            "diagonal b_{n,n}(2) == OEIS A002724 (binary matrices up to row/col permutation)")

    # The minimal counterexample: contiguous (Fekete) 6x6 minor rows 0..5, cols 1..6, as a function of q
    qs = sp.symbols("q")
    Mq = sp.Matrix(6, 6, lambda i, j: sum(sp.Rational(1, z1 * z2) * qs ** bexp(m1, m2)
                                         for m1, z1 in parts_of(i) for m2, z2 in parts_of(j + 1)))
    detq = sp.factor(sp.expand(Mq.det(method="berkowitz")))
    d2 = detq.subs(qs, 2)
    R.check(d2 == -4535420, "contiguous minor det(b_{i,j+1}(2))_{0<=i,j<=5} = -4535420 < 0  =>  B(2) is NOT totally positive",
            f"value {d2}")
    poly = sp.Poly(sp.expand(detq), qs)
    roots = [r for r in sp.real_roots(poly) if r > 1]
    R.note("same minor as a polynomial in q: real roots > 1", str([sp.N(r, 8) for r in roots]))
    R.note("same minor at q = 1.5, 2, 3, 5, 10, 100",
           str([sp.N(detq.subs(qs, v), 5) for v in (sp.Rational(3, 2), 2, 3, 5, 10, 100)]))

    # the 3x3 minor rows (0,1,2), cols (0,2,3) near q = 1
    m3 = sp.Matrix(3, 3, lambda i, j: sum(sp.Rational(1, z1 * z2) * qs ** bexp(m1, m2)
                                         for m1, z1 in parts_of([0, 1, 2][i]) for m2, z2 in parts_of([0, 2, 3][j])))
    p3 = sp.Poly(sp.expand(m3.det()), qs)
    r3 = [sp.N(r, 8) for r in sp.real_roots(p3) if r > 1]
    R.check(m3.det().subs(qs, sp.Rational(21, 20)) < 0,
            "3x3 minor rows (0,1,2), cols (0,2,3) of B(q) is negative at q = 1.05  =>  B(q) not TP for q near 1",
            f"its real roots > 1: {r3}")

    # does TP hold for larger q?  all minors of the 8x8 block at q = 3, 5, 10
    for qv in (3, 5, 10):
        Bv = [[int(b_entry(n, m, qv)) for m in range(8)] for n in range(8)]
        negs = 0
        for k in range(1, 9):
            for rows in itertools.combinations(range(8), k):
                for cols in itertools.combinations(range(8), k):
                    if det_int([[Bv[r][c] for c in cols] for r in rows]) <= 0:
                        negs += 1
        R.note(f"q={qv}: number of non-positive minors in the 8x8 block of B(q)", str(negs))

    # Symbolic: minors of b_{n,m}(q), 0 <= n,m <= 5, as polynomials in t = q - 1
    t = sp.symbols("t")
    S = 6
    dom = sp.QQ[t]
    entries = [[None] * S for _ in range(S)]
    for n in range(S):
        for m in range(S):
            poly = sum(sp.Rational(1, z1 * z2) * (1 + t) ** bexp(m1, m2)
                       for m1, z1 in parts_of(n) for m2, z2 in parts_of(m))
            entries[n][m] = dom.from_sympy(sp.expand(poly))
    bad, cnt, tight = [], 0, []
    for k in range(1, S + 1):
        for rows in itertools.combinations(range(S), k):
            for cols in itertools.combinations(range(S), k):
                Mk = DomainMatrix([[entries[r][c] for c in cols] for r in rows], (k, k), dom)
                d = dom.to_sympy(Mk.det())
                coeffs = sp.Poly(d, t).all_coeffs() if d != 0 else [0]
                cnt += 1
                if d == 0 or any(c < 0 for c in coeffs):
                    if not bad:
                        R.note(f"first minor with a negative (q-1)-coefficient: rows {rows}, cols {cols}",
                               str(sp.expand(d)) + f"   value at q=2: {d.subs(t, 1)}")
                    bad.append((rows, cols))
                elif sp.Poly(d, t).TC() == 0 and k <= 2 and len(tight) < 3:
                    tight.append((rows, cols, sp.factor(d)))
    R.check(not bad, f"every minor of (b_{{n,m}}(q))_{{0..5}} is a nonzero polynomial in (q-1) with non-negative coefficients",
            f"{cnt} minors" + (f"; failures {bad[:3]}" if bad else ""))

    return R.finish()


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
