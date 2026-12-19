"""Test 3 -- Rough-Part Decoupling Lemma, Divisor Isolation and the exact DP algorithm (Section 4).

(a) Lemma 4.1 and Corollary 4.2 exhaustively for U <= 500, Y <= 50.
(b) Exact implementation of the Section 4.3 algorithm (C_1-first initialisation, sparse T_r
    convolutions, small-part updates, boundary closing), run
      - modulo one large prime P > n! 2^C(n,2) for every parameter triple (Y,U,A), n <= NSTRESS;
      - with the document's default parameters for n <= 25 and every Y in {2,3,4,5,7};
      - with genuine CRT over primes in (n, n^3) (as specified) for n <= NCRT.
(c) A rough cost model: where would the claimed 2^{o(sqrt n)} bound actually beat p(n)?
"""
import sys
import time
from math import factorial, ceil, isqrt, comb, log, pi, sqrt, exp
from common import (phi_list, rough_part, primes_in, partitions_upto, D_vec, z_of,
                    g_burnside, OEIS_A000088, Report)

P_BIG = (1 << 2203) - 1   # Mersenne prime, > 2^(n^2) for n <= 46


def zones(n, Y, U, A):
    blocks = {}
    for k in range(A + 1, U + 1):
        blocks.setdefault(rough_part(k, Y), []).append(k)
    return blocks, list(range(U + 1, n + 1))


def count_algorithm(n, Y, U, A, P, stats=None):
    """n! g_n mod P via the rough-part decoupling DP of Section 4.3."""
    assert A >= 2 and U >= A and A * Y >= U, (n, Y, U, A)
    N = max(n, U, 2)
    ph = phi_list(N)
    blocks, huge = zones(n, Y, U, A)
    small_divs = {k: [d for d in range(1, A + 1) if k % d == 0] for k in range(1, A + 1)}
    total = 0
    n_states = 0
    for s_h, mh in partitions_upto(n, huge):
        if s_h > n:
            continue
        Dh = D_vec(mh, N)
        rem = n - s_h

        def block_table(parts):
            T = {}
            for s, mb in partitions_upto(rem, parts):
                Db = D_vec(mb, N)
                e2 = sum(ph[d] * (Dh[d] + Db[d]) ** 2 for d in parts)
                assert e2 % 2 == 0
                key = (s, tuple(Db[1:A + 1]))
                T[key] = (T.get(key, 0) + pow(z_of(mb), -1, P) * pow(2, e2 // 2, P)) % P
            return T

        # C_1 first (smooth block), directly as the initial table
        DP = block_table(blocks.get(1, []))
        # remaining rough blocks
        for r, parts in sorted(blocks.items()):
            if r == 1:
                continue
            T = block_table(parts)
            new = {}
            for (s1, v1), a in DP.items():
                for (s2, v2), b in T.items():
                    if s1 + s2 <= rem:
                        key = (s1 + s2, tuple(x + y for x, y in zip(v1, v2)))
                        new[key] = (new.get(key, 0) + a * b) % P
            DP = new
        # small parts 1..A
        for k in range(1, A + 1):
            new = {}
            divs = small_divs[k]
            for (s, v), a in DP.items():
                wk = 1
                for m in range((rem - s) // k + 1):
                    if m:
                        wk = wk * pow(k * m, -1, P) % P       # 1/(k^m m!)
                    vv = list(v)
                    for d in divs:
                        vv[d - 1] += m
                    key = (s + k * m, tuple(vv))
                    new[key] = (new.get(key, 0) + a * wk) % P
            DP = new
        n_states += len(DP)
        # close the boundary
        e_huge2 = sum(ph[d] * Dh[d] ** 2 for d in range(U + 1, N + 1))
        assert e_huge2 % 2 == 0
        pref = factorial(n) * pow(z_of(mh), -1, P) % P
        for (s, v), a in DP.items():
            if s != rem:
                continue
            D = [0] + [Dh[d] + v[d - 1] for d in range(1, A + 1)]
            e2 = -D[1] + D[2] + sum(ph[d] * D[d] ** 2 for d in range(1, A + 1))
            assert e2 % 2 == 0, "parity guard failed"
            total = (total + a * pref % P * pow(2, (e2 + e_huge2) // 2, P)) % P
    if stats is not None:
        stats["states"] = stats.get("states", 0) + n_states
    return total


def default_params(n, Y):
    U = isqrt(n * Y)
    A = max(2, ceil(U / Y))
    U = max(U, A)
    return U, A


def crt_count(n, Y):
    U, A = default_params(n, Y)
    bound = factorial(n) * 2 ** comb(n, 2)
    primes = primes_in(n, max(n ** 3, 30))[::-1]
    chosen, prod = [], 1
    for q in primes:
        chosen.append(q)
        prod *= q
        if prod > bound:
            break
    assert prod > bound, "not enough primes in (n, n^3)"
    x, M = 0, 1
    for q in chosen:
        rq = count_algorithm(n, Y, U, A, q)
        # combine x mod M with rq mod q
        t = ((rq - x) * pow(M, -1, q)) % q
        x, M = x + M * t, M * q
    return x, len(chosen)


# ------------------------------------------------------------- cost model (part c)

def dickman_rho_table(umax=40.0, h=1e-3):
    n = int(umax / h) + 1
    rho = [1.0] * n
    k1 = int(1 / h)
    for i in range(k1 + 1, n):
        u = i * h
        # u rho'(u) = -rho(u-1)  (trapezoid on the integral form)
        rho[i] = rho[i - 1] - h * 0.5 * (rho[i - k1] / u + rho[i - 1 - k1] / (u - h))
    return rho, h


RHO, RHO_H = dickman_rho_table()


def rho(u):
    if u <= 1:
        return 1.0
    i = int(u / RHO_H)
    if i >= len(RHO):
        return 0.0
    return max(RHO[i], 1e-300)


def log_cost(n, Y):
    """Max of the four log-cost bounds of the Theorem 4.3 proof (natural log)."""
    U = sqrt(n * Y)
    A = max(2.0, U / Y)
    c1 = sqrt(n / Y) * log(3 * n)
    c2 = (A + 1) * log(n + 1)
    c3 = pi * sqrt(2 * (n / Y) / 3) + log(n + 1)
    psi = U * rho(log(U) / log(Y)) if Y < U else U
    best4 = min(g * n + psi * log(1 + 1 / (g * A)) for g in [10 ** (e / 20) / U for e in range(-60, 61)])
    return max(c1, c2, c3, best4)


def log_partition(n):
    return pi * sqrt(2 * n / 3) - log(4 * n * sqrt(3))


def main():
    R = Report("Test 3: rough-part decoupling & exact DP algorithm")
    NSTRESS = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    NDEF = int(sys.argv[2]) if len(sys.argv) > 2 else 25
    NCRT = int(sys.argv[3]) if len(sys.argv) > 3 else 14

    # (a) Lemma 4.1 / Corollary 4.2 exhaustively
    worst_ratio, lemma_ok, cor_ok = 0.0, True, True
    for Y in range(2, 51):
        rp = [0] + [rough_part(k, Y) for k in range(1, 501)]
        running_max = 0
        for U in range(1, 501):
            from math import gcd
            for k2 in range(1, U):
                if rp[k2] != rp[U]:
                    g = gcd(U, k2)
                    if g > running_max:
                        running_max = g
            A = max(2, ceil(U / Y))
            if running_max > A:
                lemma_ok = False
            if running_max * Y >= U and running_max > 0:   # proof claims gcd < U/Y strictly
                lemma_ok = False
            if U > 1 and running_max:
                worst_ratio = max(worst_ratio, running_max * Y / U)
            # Corollary 4.2: d in C_r (d > A), d | k <= U  =>  rp[k] == rp[d]
        for U in range(2, 501, 7):
            A = max(2, ceil(U / Y))
            for d in range(A + 1, U + 1):
                for k in range(d, U + 1, d):
                    if rp[k] != rp[d]:
                        cor_ok = False
    R.check(lemma_ok, "Lemma 4.1: r_Y(k1) != r_Y(k2), k1,k2 <= U  =>  gcd < U/Y <= A   (all U<=500, Y<=50)",
            f"max observed gcd*Y/U = {worst_ratio:.4f} (< 1 required)")
    R.check(cor_ok, "Corollary 4.2 (divisor isolation), U <= 500 (step 7), Y <= 50")

    # (b1) stress test over every parameter triple
    t0 = time.time()
    runs, fails = 0, []
    for n in range(1, NSTRESS + 1):
        target = factorial(n) * g_burnside(n)
        for Y in (2, 3, 4, 5, 7):
            for U in range(2, max(n, 2) + 1):
                for A in range(max(2, ceil(U / Y)), U + 1):
                    runs += 1
                    got = count_algorithm(n, Y, U, A, P_BIG)
                    if got != target:
                        fails.append((n, Y, U, A))
    R.check(not fails, f"DP algorithm == n! g_n for EVERY (Y,U,A) triple, n = 1..{NSTRESS}",
            f"{runs} runs in {time.time() - t0:.1f}s" + (f"; failures {fails[:5]}" if fails else ""))

    # (b2) default parameters up to n = NDEF
    t0 = time.time()
    fails, rows = [], []
    for n in range(1, NDEF + 1):
        ref = OEIS_A000088[n] if n < len(OEIS_A000088) else g_burnside(n)
        for Y in (2, 3, 4, 5, 7):
            U, A = default_params(n, Y)
            st = {}
            got = count_algorithm(n, Y, U, A, P_BIG, st)
            if got % factorial(n) or got // factorial(n) != ref:
                fails.append((n, Y))
        rows.append(n)
    R.check(not fails, f"DP algorithm (default U=floor(sqrt(nY)), A=max(2,ceil(U/Y))) == A000088, n = 1..{NDEF}, Y in {{2,3,4,5,7}}",
            f"{time.time() - t0:.1f}s" + (f"; failures {fails}" if fails else ""))

    # (b3) genuine CRT over primes in (n, n^3)
    t0 = time.time()
    fails, info = [], []
    for n in range(2, NCRT + 1):
        x, k = crt_count(n, 2)
        if x != factorial(n) * OEIS_A000088[n]:
            fails.append(n)
        info.append(f"n={n}:{k}p")
    R.check(not fails, f"CRT reconstruction over primes in (n, n^3), Y=2, n = 2..{NCRT}",
            f"{time.time() - t0:.1f}s; primes used {', '.join(info[-3:])}" + (f"; failures {fails}" if fails else ""))

    # (c) cost model
    lines = []
    cross = None
    for e in range(2, 41, 2):
        n = 10.0 ** e
        best = min((log_cost(n, 10 ** (t / 4)), 10 ** (t / 4)) for t in range(1, 4 * e))
        lp = log_partition(n)
        lines.append(f"n=1e{e}: bound ln T={best[0]:.3g} (Y~{best[1]:.2g}) vs ln p(n)={lp:.3g}  ratio {best[0] / lp:.3f}")
        if cross is None and best[0] < lp:
            cross = e
    for ln_ in lines:
        R.note("cost model", ln_)
    R.note("cost model: first n = 10^e (e even) where the proof's own bound beats p(n)",
           f"e = {cross}" if cross else "none up to 1e40")

    return R.finish()


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
