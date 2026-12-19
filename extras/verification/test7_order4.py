"""Test 7 -- The pi^4 = id barrier sequence N_n^(4) (Theorem 3.6).

(a) O(n^2)-term double sum  ==  Burnside sum over cycle types with parts in {1,2,4}, n = 1..40
(b) brute force: |{(pi, G) : pi^4 = id, pi in Aut(G)}| over all labelled graphs, n <= 5
(c) R^(4) core decomposition: N_n^(4)/2^C(n,2) == sum over {2,4}-cores of 2^B (n)_S / z_core 2^{-dn}
    and the Laurent coefficients at x = 2^-M + s contain only (4^j) defects, with no Lambda dependence.
"""
import itertools
from fractions import Fraction
from math import factorial, comb
import sys as _sys, pathlib as _pl  # shared helpers live in verification/common.py
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "verification"))
from common import partitions_upto, z_of, c_classical, c_spectral, Report


def N4_double_sum(n):
    tot = 0
    for m4 in range(n // 4 + 1):
        for m2 in range((n - 4 * m4) // 2 + 1):
            m1 = n - 2 * m2 - 4 * m4
            coeff = factorial(n) // (factorial(m1) * 2 ** m2 * factorial(m2) * 4 ** m4 * factorial(m4))
            ex = m1 * (m1 - 1) // 2 + m2 ** 2 + 2 * m4 ** 2 + m1 * m2 + m1 * m4 + 2 * m2 * m4
            tot += coeff * 2 ** ex
    return tot


def N4_burnside(n):
    tot = 0
    for s, m in partitions_upto(n, [1, 2, 4]):
        if s == n:
            tot += factorial(n) // z_of(m) * 2 ** c_classical(m)
    return tot


def N4_brute(n):
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    eidx = {e: t for t, e in enumerate(edges)}
    perms = []
    for p in itertools.permutations(range(n)):
        q = p
        for _ in range(3):
            q = tuple(p[x] for x in q)
        if q == tuple(range(n)):
            perms.append([eidx[(min(p[a], p[b]), max(p[a], p[b]))] for a, b in edges])
    cnt = 0
    for mask in range(1 << len(edges)):
        for pm in perms:
            img = 0
            for t in range(len(edges)):
                if mask >> t & 1:
                    img |= 1 << pm[t]
            cnt += img == mask
    return cnt


def falling(n, s):
    r = 1
    for i in range(s):
        r *= n - i
    return r


def B_of_core(m):
    """B(core) = d(d+1)/2 + D_2/2 + (1/2) sum_{d>=2} phi(d) D_d^2  (Theorem 3.2 proof)."""
    S = sum(k * v for k, v in m.items())
    d = sum((k - 1) * v for k, v in m.items())
    # c(core on S points) - C(S,2) = -d S + B   =>  B = c - C(S,2) + d S
    c = c_spectral(m, max(S, 1)) if S else 0
    return c - comb(S, 2) + d * S


def main():
    R = Report("Test 7: pi^4 = id barrier sequence")

    ok = all(N4_double_sum(n) == N4_burnside(n) for n in range(1, 41))
    R.check(ok, "double-sum formula == Burnside over parts {1,2,4}, n = 1..40")
    R.note("N_n^(4), n=1..10", str([N4_double_sum(n) for n in range(1, 11)]))

    for n in range(1, 6):
        b = N4_brute(n)
        R.check(b == N4_double_sum(n), f"brute-force count of (pi,G) with pi^4=id, n={n}", str(b))

    # core decomposition with {2,4}-cores
    ok = True
    for n in range(0, 25):
        lhs = Fraction(N4_double_sum(n) if n else 1, 2 ** comb(n, 2))
        rhs = Fraction(0)
        for S, m in partitions_upto(n, [2, 4]):
            d = sum((k - 1) * v for k, v in m.items())
            rhs += Fraction(2 ** B_of_core(m) * falling(n, S), z_of(m)) / 2 ** (d * n) if S <= n else 0
        ok &= lhs == rhs
    R.check(ok, "N_n^(4)/2^C(n,2) == sum over {2,4}-cores 2^B (n)_S / z / 2^{dn}, n = 0..24")

    # Laurent structure: for each M, cores with d = M are 2^{m2} 4^{j}, m2 = M - 3j; coefficient / alpha_M
    # must equal c_tau(p) for tau = (4^j) (document formula), independent of Lambda except through p.
    def c_tau_doc(j, p, E, z_tau, k):
        num = Fraction(2 ** (2 * j * j - j) * 2 ** E, z_tau)
        for i in range(j, 2 * j + k):
            num *= (p - 2 * i - 1)
        den = 1
        for i in range(1, j + 1):
            den *= (p - 2 * i)
        return num / den

    ok = True
    for M in range(1, 13):
        Lam, p = 2 ** M, 2 * M + 1
        alpha = Fraction(factorial(2 * M), factorial(M)) / 2 ** (M * M)
        for j in range(0, M // 3 + 1):
            m = {2: M - 3 * j, 4: j}
            m = {k: v for k, v in m.items() if v}
            S = sum(k * v for k, v in m.items())
            coeff = Fraction(2 ** B_of_core(m) * factorial(S), z_of(m)) / Fraction(Lam) ** S   # coefficient of s^-(S+1)
            ratio = coeff / alpha
            if j == 0:
                ok &= ratio == 1
            else:
                ok &= ratio == c_tau_doc(j, p, j * j, 4 ** j * factorial(j), j)
    R.check(ok, "Y_M^(4)(2^-M + s): every coefficient equals the (4^j) term c_tau(p), no Lambda^-l terms, M = 1..12")

    return R.finish()


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
