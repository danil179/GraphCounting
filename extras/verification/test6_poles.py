"""Test 6 -- Pole tower, Laurent defect expansion, residues rho_{q,j}, (4^j)-dominance, b_{j,r} asymptotics
(Theorems 3.2, 3.3, 3.5; Section 3.3).

(a) Cayley-core decomposition r_n = sum_cores 2^B (n)_S / z_core 2^{-dn}  (exact, n <= 22)
(b) remainder bound e_{M,n} = O(n^{2M+2} 2^{-(M+1)n})
(c) Laurent coefficients of Y_M at x = 2^-M + s for EVERY core with d = M (M <= 12):
    pure-even defects match the document's c_tau(p); odd defects scale exactly as Lambda^{-o(tau)} times a rational
    function of p
(d) exact rho_{q,j}, q in {1,2,3}; the three audited values; individual defect contributions
(e) (4^j)-dominance ratio, the energy bound, and |rho_{1,j}| >= 2^{3j^2 - 4j}
(f) P_3(W_1) leading term; (g) b_{j,r} asymptotics; (h) kappa_j identity and the degree-3 leading-pole cancellation
"""
import sys
from fractions import Fraction
from math import factorial, comb, gcd, log2, pi
import mpmath as mp
import sympy as sp
import sys as _sys, pathlib as _pl  # shared helpers live in verification/common.py
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "verification"))
from common import partitions, mult, z_of, D_vec, phi_list, c_spectral, g_burnside, Report

JMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 36


def falling(n, s):
    r = 1
    for i in range(s):
        r *= n - i
    return r


def core_stats(m):
    """Cayley distance d, moved points S, and B for a derangement core of cycle type m (all parts >= 2)."""
    S = sum(k * v for k, v in m.items())
    d = sum((k - 1) * v for k, v in m.items())
    c = c_spectral(m, max(S, 2)) if S else 0
    return d, S, c - comb(S, 2) + d * S


def defect_stats(tau):
    """For a defect tau (cycles of length >= 3): d, S, r, o, a, E (direct definitions), z."""
    S = sum(k * v for k, v in tau.items())
    d = sum((k - 1) * v for k, v in tau.items())
    r = sum((k - 2) * v for k, v in tau.items())
    o = sum(v for k, v in tau.items() if k % 2)
    D = D_vec(tau, max(S, 3))
    ph = phi_list(max(S, 3))
    E2 = sum(ph[dd] * D[dd] ** 2 for dd in range(3, max(S, 3) + 1))
    assert E2 % 2 == 0
    a = d - D[2]
    return dict(S=S, d=d, r=r, o=o, a=a, E=E2 // 2, z=z_of(tau) if tau else 1)


def c_tau_doc_even(j, k, E, z, p):
    num = Fraction(2 ** (2 * j * j - j) * 2 ** E, z)
    for i in range(j, 2 * j + k):
        num *= (p - 2 * i - 1)
    den = 1
    for i in range(1, j + 1):
        den *= (p - 2 * i)
    return num / den


def c_tau_general(st, M):
    """Derived closed form: 2^{a(a-1)/2 + E + d}/z * (2M-r)!/(2M)! * M!/(M-d)!  (times Lambda^{-o})."""
    if st["d"] > M:
        return Fraction(0)
    a = st["a"]
    return (Fraction(2 ** (a * (a - 1) // 2 + st["E"] + st["d"]), st["z"])
            * Fraction(factorial(2 * M - st["r"]), factorial(2 * M))
            * Fraction(factorial(M), factorial(M - st["d"])))


def even_defects(j):
    """Pure even defects of weight r = 2j  <->  partitions x of j; cycle lengths 2(x_b + 1)."""
    for lam in partitions(j):
        tau = mult(tuple(2 * (x + 1) for x in lam))
        jb = [x + 1 for x in lam]
        E_formula = sum(gcd(u, v) - 1 for u in jb for v in jb)
        yield lam, tau, len(lam), E_formula, z_of(tau)


def rho(q, j, detail=False):
    """Res_{p=2q} e_{2j}(p)."""
    tot, parts = Fraction(0), []
    for lam, tau, k, E, z in even_defects(j):
        if q > j:
            continue
        num = Fraction(2 ** (2 * j * j - j) * 2 ** E, z)
        for i in range(j, 2 * j + k):
            num *= (2 * q - 2 * i - 1)
        den = 1
        for i in range(1, j + 1):
            if i != q:
                den *= (2 * q - 2 * i)
        val = num / den
        tot += val
        if detail:
            parts.append((tuple(sorted((2 * (x + 1) for x in lam), reverse=True)), val))
    return (tot, parts) if detail else tot


def T_of(j, k, E, z):
    v = Fraction(2 ** E, z)
    for i in range(j, 2 * j + k):
        v *= (2 * i - 1)
    return v


def main():
    R = Report("Test 6: pole tower, residues, dominance")

    # (a) core decomposition of r_n
    ok = True
    for n in range(0, 23):
        lhs = Fraction(factorial(n) * g_burnside(n) if n else 1, 2 ** comb(n, 2))
        rhs = Fraction(0)
        for S in range(0, n + 1):
            for lam in partitions(S, S):
                if lam and min(lam) < 2:
                    continue
                m = mult(lam)
                d, S_, B = core_stats(m)
                rhs += Fraction(2 ** B * falling(n, S_), z_of(m) if m else 1) / 2 ** (d * n)
        ok &= lhs == rhs
    R.check(ok, "r_n = n! g_n / 2^C(n,2) == sum over derangement cores of 2^B (n)_S / z / 2^{dn}, n = 0..22")

    # leading coefficient of the pole of order 2m+1: unique core 2^m, value (2m)! 2^{m^2} / m!
    ok = True
    for M in range(1, 15):
        best = []
        for lam in partitions(M):
            m = mult(tuple(x + 1 for x in lam))
            d, S, B = core_stats(m)
            best.append((S, Fraction(2 ** B * factorial(S), z_of(m)), m))
        Smax = max(b[0] for b in best)
        tops = [b for b in best if b[0] == Smax]
        ok &= Smax == 2 * M and len(tops) == 1 and tops[0][1] == Fraction(factorial(2 * M) * 2 ** (M * M), factorial(M))
    R.check(ok, "pole at z=2^M has order exactly 2M+1, unique top core 2^M, coefficient (2M)! 2^{M^2}/M!, M = 1..14")

    # (b) remainder e_{M,n}
    rows = []
    cores = []
    for S in range(2, 31):
        for lam in partitions(S):
            if min(lam) >= 2:
                m = mult(lam)
                d, S_, B = core_stats(m)
                cores.append((d, S_, B, z_of(m)))
    for M in (0, 1, 2):
        vals = []
        for n in (10, 15, 20, 25, 30):
            e = Fraction(0)
            for d, S, B, z in cores:
                if d >= M + 1 and S <= n:
                    e += Fraction(2 ** B * falling(n, S), z) / 2 ** (d * n)
            vals.append(float(e * 2 ** ((M + 1) * n) / n ** (2 * M + 2)))
        rows.append(f"M={M}: " + ", ".join(f"{v:.4g}" for v in vals) +
                    f"  (limit 2^((M+1)^2)/(M+1)!/... leading ~ {2 ** ((M + 1) ** 2) / factorial(M + 1):.4g})")
    R.note("e_{M,n} 2^{(M+1)n} / n^{2M+2} at n = 10,15,20,25,30 (should stay bounded)", " | ".join(rows))

    # (c) Laurent coefficients at every pole M <= 12, all cores, even and odd defects
    ok_even, ok_odd, n_even, n_odd = True, True, 0, 0
    for M in range(1, 13):
        Lam, p = 2 ** M, 2 * M + 1
        alpha = Fraction(factorial(2 * M), factorial(M)) / 2 ** (M * M)
        for lam in partitions(M):
            m = mult(tuple(x + 1 for x in lam))
            d, S, B = core_stats(m)
            coeff = Fraction(2 ** B * factorial(S), z_of(m)) / Fraction(Lam) ** S
            ratio = coeff / alpha
            tau = {k: v for k, v in m.items() if k >= 3}
            st = defect_stats(tau)
            assert S == 2 * M - st["r"] and st["a"] == st["r"] + st["o"]
            gen = c_tau_general(st, M) / Fraction(Lam) ** st["o"]
            if st["o"] == 0:
                n_even += 1
                jj, kk = st["r"] // 2, sum(tau.values())
                doc = c_tau_doc_even(jj, kk, st["E"], st["z"], p) if tau else Fraction(1)
                ok_even &= ratio == doc == gen
            else:
                n_odd += 1
                ok_odd &= ratio == gen
    R.check(ok_even, "pure-even defects: direct Laurent coefficient == document's c_tau(p), all cores, M = 1..12",
            f"{n_even} cores")
    R.check(ok_odd, "odd defects: Laurent coefficient == Lambda^{-o(tau)} * (rational function of p), M = 1..12",
            f"{n_odd} cores")

    # E(tau) formula sum_{a,b}(gcd(j_a,j_b)-1) == (1/2) sum_{d>=3} phi(d) D_d^2 for pure-even defects
    ok = all(E == defect_stats(tau)["E"] for j in range(1, 16) for lam, tau, k, E, z in even_defects(j))
    R.check(ok, "E(tau) = sum_{a,b} (gcd(j_a,j_b) - 1) for pure even defects, j <= 15")

    # (d) residues
    r11, r12, (r13, parts13) = rho(1, 1), rho(1, 2), rho(1, 3, detail=True)
    R.check((r11, r12, r13) == (3, -12880, 3642777600), "rho_{1,1}=3, rho_{1,2}=-12880, rho_{1,3}=3642777600",
            f"got {r11}, {r12}, {r13}")
    R.note("rho_{1,3} contributions", "; ".join(f"{t}: {v}" for t, v in parts13))
    pvar = sp.symbols("p")
    simple = True
    for j in range(1, 9):
        e2j = sum(sp.Rational(2 ** (2 * j * j - j) * 2 ** E, z) *
                  sp.Mul(*[(pvar - 2 * i - 1) for i in range(j, 2 * j + k)]) /
                  sp.Mul(*[(pvar - 2 * i) for i in range(1, j + 1)])
                  for lam, tau, k, E, z in even_defects(j))
        e2j = sp.together(e2j)
        for q in range(1, j + 1):
            simple &= sp.cancel((pvar - 2 * q) ** 2 * e2j).subs(pvar, 2 * q) == 0
            simple &= sp.cancel((pvar - 2 * q) * e2j).subs(pvar, 2 * q) == rho(q, j)
    R.check(simple, "e_{2j}(p) has at most simple poles at p = 2q, residues = rho_{q,j}, j <= 8")
    tab = {q: [rho(q, j) for j in range(1, 7)] for q in (1, 2, 3)}
    for q in (1, 2, 3):
        R.note(f"rho_{{{q},j}}, j = 1..6", str([str(x) for x in tab[q]]))

    # (e) dominance, energy bound, lower bound on |rho_{1,j}|
    first_dom, dom_rows, energy_ok, lb_rows, lb_fail_after10 = None, [], True, [], []
    for j in range(2, JMAX + 1):
        Tmax, others, sgn_ok = None, Fraction(0), True
        for lam, tau, k, E, z in even_defects(j):
            T = T_of(j, k, E, z)
            if lam == tuple([1] * j):
                Tmax = T
            else:
                others += T
                n1 = lam.count(1)
                s = j - n1
                energy_ok &= 2 * E <= 2 * j * j - s * j      # E <= j^2 - s j / 2
        ratio = others / Tmax
        if j <= 15 or j % 5 == 0:
            dom_rows.append(f"j={j}: {float(ratio):.4g}")
        if ratio < Fraction(1, 2) and first_dom is None:
            first_dom = j
        if j >= 10 and ratio >= Fraction(1, 2):
            lb_fail_after10.append(j)
        rj = rho(1, j)
        lhs = log2(abs(rj.numerator)) - log2(rj.denominator)
        holds = lhs >= 3 * j * j - 4 * j
        if j <= 12 or j % 6 == 0:
            lb_rows.append(f"j={j}: log2|rho|={lhs:.1f} vs {3 * j * j - 4 * j} {'ok' if holds else 'NO'}")
        if j >= 10 and not holds:
            lb_fail_after10.append(("lb", j))
    R.note("(4^j)-dominance ratio sum_{tau != 4^j} T/T(4^j)", "; ".join(dom_rows))
    R.check(not lb_fail_after10, f"dominance ratio < 1/2 and |rho_{{1,j}}| >= 2^(3j^2-4j) for all 10 <= j <= {JMAX}",
            f"dominance first < 1/2 at j = {first_dom}")
    R.check(energy_ok, f"energy bound E(tau) <= j^2 - s j / 2 for every tau != (4^j), j <= {JMAX}")
    R.note("|rho_{1,j}| vs 2^(3j^2-4j)", "; ".join(lb_rows))

    # (f) P_3(W_1) leading term
    s = sp.symbols("s")
    W1 = sum(sp.Integer(rho(1, j)) * s ** (2 * (j - 1)) for j in range(1, 8))
    Y1, Y2, Y3, Y4 = [sp.diff(W1, s, i) for i in range(1, 5)]
    P3 = sp.expand(Y1 ** 2 * Y2 * Y4 - 2 * Y1 ** 2 * Y3 ** 2 + Y1 * Y2 ** 2 * Y3)
    lead = sp.Poly(P3, s).terms()[-1]
    R.check(lead[0] == (2,) and lead[1] == 384 * rho(1, 2) ** 3 * rho(1, 3),
            "P_3(W_1) = 384 rho_{1,2}^3 rho_{1,3} s^2 + O(s^4)  (non-zero)", f"leading coefficient {float(lead[1]):.6e}")

    # (g) b_{j,r} asymptotics
    mp.mp.dps = 40
    g_rows = []
    for j in range(0, 4):
        mu = Fraction(factorial(j), 2 ** (j * j - j))
        Cj = mp.mpf(2) ** (2 * j * j + 3 * j) * mp.mpf(36) ** (j + 1) / (2 * mp.pi)
        vals = []
        for r in (5, 10, 15, 20, 25, JMAX - j - 1):
            b = mu * rho(j + 1, r + j + 1) / 2 ** (2 * j * r)
            pred = (-1) ** r * Cj * mp.mpf(2) ** (3 * r * r + (4 * j + 2) * r) * mp.mpf(108) ** r * mp.mpf(r) ** j
            vals.append(f"r={r}:{mp.nstr(mp.mpf(b.numerator) / b.denominator / pred, 6)}")
        g_rows.append(f"j={j}: " + ", ".join(vals))
    for row in g_rows:
        R.note("b_{j,r} / predicted (should -> 1)", row)

    # (h) kappa_j identity and degree-3 cancellation
    ok = True
    for M in range(1, 10):
        for j in range(0, 6):
            p = 2 * M + 1
            aM = Fraction(factorial(2 * M), factorial(M)) / 2 ** (M * M)
            aMj = Fraction(factorial(2 * M + 2 * j), factorial(M + j)) / 2 ** ((M + j) ** 2)
            kappa = 2 ** (j * j + 2 * j)
            for i in range(1, j + 1):
                kappa *= (p + 2 * i - 2)
            ok &= aMj * 2 ** (j * (p + 2 * j)) / aM == kappa
    R.check(ok, "alpha_{M+j} 2^{j(p+2j)} / alpha_M == kappa_j(p) = 2^{j^2+2j} prod (p+2i-2)")
    Mv = sp.symbols("M")
    f = lambda j: sp.Mul(*[(2 * Mv + 2 * i - 1) for i in range(1, j + 1)])
    R.check(sp.expand(f(3) * f(1) - 2 * f(2) ** 2 + f(2) * f(1) ** 2) == 0, "f_3 f_1 - 2 f_2^2 + f_2 f_1^2 == 0")

    return R.finish()


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
