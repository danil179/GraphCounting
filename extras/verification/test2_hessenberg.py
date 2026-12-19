"""Test 2 -- Hessenberg determinant identity and log-normal moments (Theorem 1.1, Section 1.3 table).

(i)   det H_n(w) == sum_{lambda |- n} (n!/z_lambda) prod_k w_k^{m_k}   (symbolic, n <= 8)
(ii)  Cholesky-type factorisation  sum_{d | gcd(j,k)} phi(d) = gcd(j,k)  -> Cov(Y) = gcd * ln 2
(iii) (1/n!) E[det H_n(w)] reproduces five graph families, using exact Gaussian moments
      E[prod w_k^{m_k}] = prod eta_k^{m_k} * exp(1/2 m^T Sigma m), against brute-force
      Burnside orbit counting on explicit pair sets and OEIS.
"""
import itertools
from math import factorial, gcd
import sympy as sp
import sys as _sys, pathlib as _pl  # shared helpers live in verification/common.py
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "verification"))
from common import partitions, mult, z_of, phi, Report, OEIS_A000088, OEIS_A000666, OEIS_A000273, OEIS_A000595


def hessenberg(n, w):
    H = sp.zeros(n, n)
    for i in range(n):
        for j in range(n):
            if i >= j:
                H[i, j] = w[i - j]          # w_{i-j+1}, 0-based list
            elif j == i + 1:
                H[i, j] = -(i + 1)
    return H


def brute_orbits(perm, kind):
    """Number of orbits of perm on the 'slot set' of the given graph family."""
    n = len(perm)
    if kind == "simple":
        slots = [(i, j) for i in range(n) for j in range(i + 1, n)]
        act = lambda s: tuple(sorted((perm[s[0]], perm[s[1]])))
    elif kind == "loops":
        slots = [(i, j) for i in range(n) for j in range(i, n)]
        act = lambda s: tuple(sorted((perm[s[0]], perm[s[1]])))
    elif kind == "digraph":
        slots = [(i, j) for i in range(n) for j in range(n) if i != j]
        act = lambda s: (perm[s[0]], perm[s[1]])
    elif kind == "digraph_loops":
        slots = [(i, j) for i in range(n) for j in range(n)]
        act = lambda s: (perm[s[0]], perm[s[1]])
    idx = {s: t for t, s in enumerate(slots)}
    seen, orb = [False] * len(slots), 0
    for t in range(len(slots)):
        if not seen[t]:
            orb += 1
            u = t
            while not seen[u]:
                seen[u] = True
                u = idx[act(slots[u])]
    return orb


def brute_count(n, kind, q=2):
    tot = sum(q ** brute_orbits(p, kind) for p in itertools.permutations(range(n)))
    assert tot % factorial(n) == 0
    return tot // factorial(n)


# Families: (eta exponent base b, eta_k = b^(alpha - beta*(k mod 2)), Sigma = kappa * gcd * ln b)
FAMILIES = {
    "simple":        dict(alpha=sp.Integer(0), beta=sp.Rational(1, 2), kappa=1, oeis=OEIS_A000088),
    "loops":         dict(alpha=sp.Integer(1), beta=sp.Rational(1, 2), kappa=1, oeis=OEIS_A000666),
    "digraph":       dict(alpha=sp.Integer(-1), beta=sp.Integer(0), kappa=2, oeis=OEIS_A000273),
    "digraph_loops": dict(alpha=sp.Integer(0), beta=sp.Integer(0), kappa=2, oeis=OEIS_A000595),
}


def moment_exponent(m, fam):
    """log_b E[prod w_k^{m_k}] as an exact rational."""
    lin = sum(mk * (fam["alpha"] - fam["beta"] * (k % 2)) for k, mk in m.items())
    quad = sum(m[j] * m[k] * gcd(j, k) for j in m for k in m)
    return lin + sp.Rational(fam["kappa"], 2) * quad


def main():
    R = Report("Test 2: Hessenberg determinant & log-normal moments")
    NMAX = 8
    w = sp.symbols(f"w1:{NMAX + 1}")

    # (i) determinant == n! * cycle index
    polys = {}
    for n in range(1, NMAX + 1):
        det = sp.expand(hessenberg(n, w).det(method="berkowitz"))
        target = sp.expand(sum(sp.Integer(factorial(n) // z_of(mult(l))) *
                               sp.Mul(*[w[k - 1] ** mk for k, mk in mult(l).items()])
                               for l in partitions(n)))
        polys[n] = det
        R.check(sp.expand(det - target) == 0, f"det H_{n}(w) == n! Z(S_{n}; w)",
                f"{len(sp.Poly(det, *w[:n]).terms())} monomials")
    R.note("det H_3 =", str(polys[3]))
    R.note("det H_4 =", str(polys[4]))

    # (ii) GCD-matrix factorisation
    ok = True
    for n in range(1, 31):
        L = sp.Matrix(n, n, lambda k, d: sp.sqrt(phi(d + 1)) if (k + 1) % (d + 1) == 0 else 0)
        G = sp.Matrix(n, n, lambda j, k: gcd(j + 1, k + 1))
        ok &= sp.simplify(L * L.T - G) == sp.zeros(n, n)
    R.check(ok, "L L^T = (gcd(j,k)) with L_{kd} = sqrt(phi(d)) [d|k], n = 1..30")

    # (iii) five families via exact moments
    for name, fam in FAMILIES.items():
        vals = []
        for n in range(1, NMAX + 1):
            poly = sp.Poly(polys[n], *w[:n])
            tot = 0
            for monom, coeff in poly.terms():
                m = {k + 1: e for k, e in enumerate(monom) if e}
                ex = moment_exponent(m, fam)
                tot += coeff * sp.Integer(2) ** ex
            g = sp.nsimplify(sp.simplify(tot / factorial(n)))
            vals.append(g)
        oeis = fam["oeis"]
        ok_oeis = all(vals[n - 1] == oeis[n] for n in range(1, min(NMAX + 1, len(oeis))))
        brute = [brute_count(n, name) for n in range(1, 6)]
        ok_brute = all(vals[n - 1] == brute[n - 1] for n in range(1, 6))
        R.check(ok_oeis and ok_brute, f"family '{name}': (1/n!) E[det H_n] matches brute force (n<=5) and OEIS",
                f"values n=1..{NMAX}: {[int(v) for v in vals]}")

    # q-edge-coloured graphs, symbolic q:  eta_k = q^{-(k mod 2)/2}, Sigma = gcd ln q
    q = sp.symbols("q", positive=True)
    ok = True
    for n in range(1, 7):
        poly = sp.Poly(polys[n], *w[:n])
        tot = 0
        for monom, coeff in poly.terms():
            m = {k + 1: e for k, e in enumerate(monom) if e}
            ex = moment_exponent(m, FAMILIES["simple"])
            tot += coeff * q ** ex
        gq = sp.expand(tot / factorial(n))
        brute = sp.expand(sum(q ** brute_orbits(p, "simple") for p in itertools.permutations(range(n))) / factorial(n))
        ok &= sp.expand(gq - brute) == 0
        if n == 3:
            R.note("q-coloured n=3 polynomial", str(gq))
    R.check(ok, "q-edge-coloured family: symbolic polynomial in q matches brute force, n = 1..6")

    return R.finish()


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
