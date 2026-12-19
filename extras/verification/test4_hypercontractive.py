"""Test 4 -- Hypercontractive inequality H(n; 2p-1)^p <= D(n; p)^(2p-1) and its asymptotic gap (Theorem 2.1).

Exact integers via a bilinear reduction of the Burnside sums:
  b(pi, sigma) = sum_d phi(d) D_d(pi) D_d(sigma),   c_dir(pi) = sum_d phi(d) D_d(pi)^2 - D_1(pi).
With S = sum_i D(pi_i):
  (n!)^p D(n;p)       = sum_S conv^p[n!/z](S) * 2^{F(S) - S_1},                F(S) = sum_d phi(d) S_d^2
  (n!)^r H(n;r)       = sum_S conv^r[n!/z * 2^{e'}](S) * 2^{(F(S)+S_1+S_2)/2},  e' = (F(D)-D_1-D_2)/2 - D_1
The two reductions are cross-checked against direct tuple sums for small (n, p).
Also: an independent brute-force count of 2-coloured digraphs / 3-layered digraphs at n = 2.
"""
import itertools
import sys
from fractions import Fraction
from math import factorial, comb, gcd
import mpmath as mp
import sys as _sys, pathlib as _pl  # shared helpers live in verification/common.py
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "verification"))
from common import partitions, mult, z_of, D_vec, phi_list, Report


def part_data(n):
    ph = phi_list(max(n, 2))
    out = []
    for lam in partitions(n):
        m = mult(lam)
        D = D_vec(m, max(n, 2))
        F = sum(ph[d] * D[d] ** 2 for d in range(1, n + 1))
        out.append(dict(m=m, D=tuple(D[1:n + 1]), F=F, D1=D[1], D2=D[2], w=factorial(n) // z_of(m)))
    return out, ph


def convolve_power(items, r):
    cur = {tuple([0] * len(items[0][0])): 1}
    for _ in range(r):
        new = {}
        for S, a in cur.items():
            for D, b in items:
                key = tuple(x + y for x, y in zip(S, D))
                new[key] = new.get(key, 0) + a * b
        cur = new
    return cur


def D_count(n, p):
    data, ph = part_data(n)
    conv = convolve_power([(d["D"], d["w"]) for d in data], p)
    tot = 0
    for S, a in conv.items():
        F = sum(ph[d + 1] * S[d] ** 2 for d in range(n))
        tot += a * 2 ** (F - S[0])
    q, rem = divmod(tot, factorial(n) ** p)
    assert rem == 0
    return q


def H_count(n, r):
    data, ph = part_data(n)
    shift = 2 * n
    items = []
    for d in data:
        e2 = d["F"] - d["D1"] - d["D2"]
        assert e2 % 2 == 0
        e = e2 // 2 - d["D1"] + shift
        assert e >= 0
        items.append((d["D"], d["w"] * 2 ** e))
    conv = convolve_power(items, r)
    tot = 0
    for S, a in conv.items():
        F = sum(ph[d + 1] * S[d] ** 2 for d in range(n))
        S1, S2 = S[0], (S[1] if n >= 2 else 0)
        assert (F + S1 + S2) % 2 == 0
        tot += a * 2 ** ((F + S1 + S2) // 2)
    den = factorial(n) ** r * 2 ** (shift * r)
    q, rem = divmod(tot, den)
    assert rem == 0
    return q


def direct_counts(n, p):
    """Direct tuple sums (no bilinear trick) for cross-checking, small cases only."""
    data, ph = part_data(n)

    def b(Da, Db):
        return sum(ph[d + 1] * Da[d] * Db[d] for d in range(n))

    def cdir(d):
        return d["F"] - d["D1"]

    Dtot = 0
    for tup in itertools.product(data, repeat=p):
        w = 1
        for d in tup:
            w *= d["w"]
        e = sum(cdir(d) for d in tup) + 2 * sum(b(tup[i]["D"], tup[j]["D"]) for i in range(p) for j in range(i + 1, p))
        Dtot += w * 2 ** e
    r = 2 * p - 1
    Htot = 0
    for tup in itertools.product(data, repeat=r):
        w = 1
        for d in tup:
            w *= d["w"]
        e = sum(cdir(d) for d in tup) + sum(b(tup[i]["D"], tup[j]["D"]) for i in range(r) for j in range(i + 1, r))
        Htot += w * 2 ** e
    return Dtot // factorial(n) ** p, Htot // factorial(n) ** r


def brute_D_H_n2():
    """Brute force at n=2, p=2: 2-coloured digraphs (D) and 3-layer forward-arc digraphs (H)."""
    # D(2;2): vertices a0,a1 | b0,b1 ; arcs: all ordered pairs of distinct vertices (12 arcs)
    V = [(c, i) for c in range(2) for i in range(2)]
    arcs = [(u, v) for u in V for v in V if u != v]
    group = []
    for s0 in itertools.permutations(range(2)):
        for s1 in itertools.permutations(range(2)):
            sig = {(0, i): (0, s0[i]) for i in range(2)}
            sig.update({(1, i): (1, s1[i]) for i in range(2)})
            group.append(sig)
    def orbits(slots, act):
        idx = {s: t for t, s in enumerate(slots)}
        tot = 0
        for g in group:
            seen, orb = [False] * len(slots), 0
            for t in range(len(slots)):
                if not seen[t]:
                    orb += 1
                    u = t
                    while not seen[u]:
                        seen[u] = True
                        u = idx[act(g, slots[u])]
            tot += 2 ** orb
        return tot // len(group)
    Dval = orbits(arcs, lambda g, a: (g[a[0]], g[a[1]]))
    # H(2;3): classes 0,1,2; arcs inside a class: ordered distinct pairs; between i<j: only i->j
    V = [(c, i) for c in range(3) for i in range(2)]
    arcs = [(u, v) for u in V for v in V if u != v and (u[0] == v[0] or u[0] < v[0])]
    group = []
    for ss in itertools.product(list(itertools.permutations(range(2))), repeat=3):
        sig = {(c, i): (c, ss[c][i]) for c in range(3) for i in range(2)}
        group.append(sig)
    Hval = orbits(arcs, lambda g, a: (g[a[0]], g[a[1]]))
    return Dval, Hval


def main():
    R = Report("Test 4: hypercontractive inequality")
    NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    mp.mp.dps = 60

    # cross-check of the reductions
    ok = True
    for n in range(1, 5):
        for p in (2, 3):
            if n >= 4 and p == 3:
                continue
            Dd, Hd = direct_counts(n, p)
            ok &= Dd == D_count(n, p) and Hd == H_count(n, 2 * p - 1)
    R.check(ok, "bilinear reductions == direct tuple sums (n <= 4, p in {2,3})")
    Db, Hb = brute_D_H_n2()
    R.check(Db == D_count(2, 2) == 1104 and Hb == H_count(2, 3) == 36288,
            "brute-force colour-class orbit count at n=2, p=2 matches document (D=1104, H=36288)", f"D={Db}, H={Hb}")

    for p in (2, 3, 4):
        rows = []
        all_ok = True
        for n in range(1, NMAX + 1):
            if p == 4 and n > NMAX - 2:
                break
            Dv, Hv = D_count(n, p), H_count(n, 2 * p - 1)
            lhs, rhs = Hv ** p, Dv ** (2 * p - 1)
            if n == 1:
                all_ok &= lhs == rhs
                rows.append(f"n=1 equality {lhs == rhs}")
                continue
            all_ok &= lhs < rhs
            delta = Fraction(rhs - lhs, rhs)          # 1 - H^p/D^(2p-1)
            gap = mp.log1p(-mp.mpf(delta.numerator) / mp.mpf(delta.denominator)) / (p * (2 * p - 1))
            pred = -mp.mpf(9) / 2 * (p - 1) * comb(n, 2) ** 2 * mp.mpf(2) ** (-4 * p * n + 6)
            rows.append(f"n={n}: gap/pred={mp.nstr(gap / pred, 8)}")
        R.check(all_ok, f"p={p}: equality at n=1 and strict H^p < D^(2p-1) for n>=2")
        R.note(f"p={p} normalised gap ratio (should -> 1)", "; ".join(rows))

    return R.finish()


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
