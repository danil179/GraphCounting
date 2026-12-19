"""Shared helpers for the verification suite of the Gemini graph-enumeration document.

Everything here is exact integer / rational arithmetic unless stated otherwise.
"""
from math import gcd, factorial, comb, isqrt
from fractions import Fraction
from functools import lru_cache
import sys
import time

# ---------------------------------------------------------------- number theory

def phi(n: int) -> int:
    result, m, p = n, n, 2
    while p * p <= m:
        if m % p == 0:
            while m % p == 0:
                m //= p
            result -= result // p
        p += 1
    if m > 1:
        result -= result // m
    return result


@lru_cache(maxsize=None)
def phi_list(N: int):
    return [0] + [phi(k) for k in range(1, N + 1)]


def rough_part(k: int, Y: int) -> int:
    """Product of p^{v_p(k)} over primes p > Y."""
    r, x, p = 1, k, 2
    while p * p <= x:
        if x % p == 0:
            pe = 1
            while x % p == 0:
                x //= p
                pe *= p
            if p > Y:
                r *= pe
        p += 1
    if x > 1 and x > Y:
        r *= x
    return r


def primes_in(lo: int, hi: int):
    """Primes p with lo < p < hi (simple sieve)."""
    sieve = bytearray([1]) * hi
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(hi - 1) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    return [p for p in range(lo + 1, hi) if sieve[p]]


# ---------------------------------------------------------------- partitions

def partitions(n: int, maxpart: int = None):
    """Partitions of n as non-increasing tuples."""
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield ()
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def partitions_upto(nmax: int, parts):
    """All multisets of `parts` (distinct positive ints) with sum <= nmax.

    Yields (total, multiplicity_dict)."""
    parts = sorted(set(parts), reverse=True)

    def rec(i, remaining, cur):
        if i == len(parts):
            yield nmax - remaining, dict(cur)
            return
        k = parts[i]
        for m in range(remaining // k + 1):
            if m:
                cur[k] = m
            yield from rec(i + 1, remaining - m * k, cur)
        cur.pop(k, None)

    yield from rec(0, nmax, {})


def mult(parts_tuple):
    m = {}
    for k in parts_tuple:
        m[k] = m.get(k, 0) + 1
    return m


def z_of(m) -> int:
    z = 1
    for k, mk in m.items():
        z *= k ** mk * factorial(mk)
    return z


def D_vec(m, n):
    """D[d] = sum_{k : d | k} m_k for d = 1..n (index 0 unused)."""
    D = [0] * (n + 1)
    for k, mk in m.items():
        for d in range(1, k + 1):
            if k % d == 0 and d <= n:
                D[d] += mk
    return D


def c_classical(m) -> int:
    """Redfield-Polya orbit count of a permutation of cycle type m on unordered pairs."""
    ks = sorted(m)
    tot = 0
    for k in ks:
        tot += m[k] * (k // 2) + comb(m[k], 2) * k
    for a in range(len(ks)):
        for b in range(a + 1, len(ks)):
            tot += m[ks[a]] * m[ks[b]] * gcd(ks[a], ks[b])
    return tot


def c_spectral(m, n) -> int:
    N = max(n, 2)
    ph = phi_list(N)
    D = D_vec(m, N)
    val = -D[1] + D[2] + sum(ph[d] * D[d] ** 2 for d in range(1, N + 1))
    assert val % 2 == 0, (m, val)
    return val // 2


def g_burnside(n: int) -> int:
    nf = factorial(n)
    tot = 0
    for lam in partitions(n):
        m = mult(lam)
        tot += (nf // z_of(m)) * 2 ** c_classical(m)
    assert tot % nf == 0
    return tot // nf


# OEIS A000088 (number of graphs on n unlabeled nodes), n = 0..19, quoted from memory;
# used only as a secondary cross-check (the primary reference is Burnside + brute force).
OEIS_A000088 = [
    1, 1, 2, 4, 11, 34, 156, 1044, 12346, 274668, 12005168, 1018997864,
    165091172592, 50502031367952, 29054155657235488, 31426485969804308768,
    64001015704527557894928, 245935864153532932683719776,
    1787577725145611700547878190848, 24637809253125004524383007491432768,
]
OEIS_A000666 = [1, 2, 6, 20, 90, 544, 5096, 79264, 2208612]      # graphs with loops
OEIS_A000273 = [1, 1, 3, 16, 218, 9608, 1540944, 882033440]      # digraphs
OEIS_A000595 = [1, 2, 10, 104, 3044, 291968, 96928992]           # digraphs with loops


# ---------------------------------------------------------------- reporting

class Report:
    def __init__(self, name):
        self.name = name
        self.rows = []  # (status, label, detail)
        self.t0 = time.time()
        print(f"=== {name} ===", flush=True)

    def check(self, ok: bool, label: str, detail: str = ""):
        status = "PASS" if ok else "FAIL"
        self.rows.append((status, label, detail))
        print(f"[{status}] {label}" + (f"  -- {detail}" if detail else ""), flush=True)
        return ok

    def note(self, label: str, detail: str = ""):
        self.rows.append(("NOTE", label, detail))
        print(f"[NOTE] {label}" + (f"  -- {detail}" if detail else ""), flush=True)

    def finish(self):
        n_fail = sum(1 for r in self.rows if r[0] == "FAIL")
        n_pass = sum(1 for r in self.rows if r[0] == "PASS")
        print(f"--- {self.name}: {n_pass} pass, {n_fail} fail, {time.time() - self.t0:.1f}s ---", flush=True)
        return n_fail == 0
