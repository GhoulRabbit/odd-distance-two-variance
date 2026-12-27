"""Integer verification of the supplementary distance-two bounds.

Each entry records a list [n, K, low, high, multipliers]. Endpoints are
in units of 1/10000. No external solver or third-party library is used.
"""

import json
import sys
from collections import defaultdict
from itertools import combinations_with_replacement, permutations
from math import comb, factorial
from pathlib import Path

Q = 10000


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def poly(j, t, n):
    return sum(
        (-1) ** i * 3 ** (j - i) * choose(t, i) * choose(n - t, j - i)
        for i in range(j + 1)
    )


def gram_weight(h, l, a, b, c, d, e):
    # Coefficients from labeled sites and disjoint pairs of sites.
    if e < 0 or c + d < h:
        return 0
    p = sum(
        choose(c, j) * choose(d, h - j) * 2**j * (-1) ** (h - j) for j in range(h + 1)
    )

    def pairs(x, y, k):
        return choose(x, k) * choose(y, k) * factorial(k)

    return p * sum(
        (-1) ** j * pairs(a, b, j) * pairs(c + d - h, e, l - j) for j in range(l + 1)
    )


def types(n):
    for h in range(0, n + 1, 2):
        for x in combinations_with_replacement(range(n - h + 1), 3):
            e = n - h - sum(x)
            if e < 0:
                continue
            for a, b, c in set(permutations(x)):
                yield a, b, c, h, e, b + c + h, a + c + h, a + b + h


def test(certificate):
    n, K, lo, hi, data = certificate
    assert n >= 5 and n % 2 == 1 and 0 <= lo < hi <= Q
    P = 2 ** (n - 2)
    assert 4 * P <= 5 * K <= 5 * P
    row = defaultdict(int)
    seen = set()

    def z(a, b, c, d=0):
        return (*sorted((a, b, c)), d)

    def u(j):
        return z(0, 0, j)

    def mul(k, free=False):
        seen.add(k)
        a = data.get(k, 0)
        assert type(a) is int and (free or a >= 0)
        return a

    # The compression and weight constraints.
    for t in range(n + 1):
        row[u(t)] += K * (3 * n - 4 * t) * mul("KL", True) + mul("u" + str(t))
        for j in range(n + 1):
            row[u(t)] += poly(j, t, n) * (
                (-1) ** t * mul("flip" + str(j)) + K * mul("B" + str(j))
            )
        row[u(t)] -= 4 * P * mul("B" + str(t))
    row[u(1)] -= 4 * P * mul("KL", True)
    row[u(1)] += Q**2 * (mul("low") - mul("sigma"))
    row[u(0)] += n * (hi**2 * mul("sigma") - lo**2 * mul("low"))
    for k in range(n + 1):
        row[u(k)] -= 4 * P * mul("idem" + str(k), True)
        if k:
            row[z(1, k - 1, 0)] -= 4 * P * mul("ins" + str(k), True)
        if k < n:
            row[z(1, k, 0)] -= 4 * P * mul("out" + str(k), True)
    for a, b, c, d, e, i, j, k in types(n):
        row[z(a, b, c, d)] += K * (
            mul("idem" + str(k), True)
            + (k - 2 * d) * mul("ins" + str(k), True)
            + (3 * (n - k) - 4 * c) * mul("out" + str(k), True)
        )
    # Titov's signed rows.
    for f in (0, 1):
        for j in range(n):
            y = mul("R" + str(f) + str(j))
            v = [y * (-1) ** (f * t) * poly(j, t, n - 1) for t in range(n)]
            row[u(0)] += n * (P - K) ** 2 * v[0]
            row[u(1)] += P * (4 * K - P) * v[0]
            for t in range(n):
                row[z(1, t, 0)] -= 2 * K**2 * v[t]
                if t:
                    row[u(t)] += K**2 * (n - t) * v[t]
    # A key rhlfb consists of the omitted-site flag r, two kernel
    # degrees h,l, the spin-flip flag f and the complement flag b.
    orbits = list(types(n))
    for key in data.keys() - seen:
        assert len(key) == 5 and key.isdigit()
        r, h, l, f, comp = map(int, key)
        assert r <= 1 and f <= 1 and comp <= 1 and h + 2 * l <= n - r
        low, high = h + l, n - r - l
        width = high - low + 1
        factors = data[key]
        if type(factors) is int:
            assert width == 1 and factors >= 0
            W = [[factors]]
        else:
            assert factors and all(len(v) == width for v in factors)
            assert all(type(x) is int for v in factors for x in v)
            W = [
                [sum(v[i] * v[j] for v in factors) for i in range(width)]
                for j in range(width)
            ]
        for a, b, c, d, e, i, j, k in orbits:
            if e < r or not (low <= i <= high and low <= j <= high):
                continue
            w = gram_weight(h, l, a, b, c, d, e - r)
            if not w:
                continue
            sign = (-1) ** (f * k)
            coeff = (4**r) * K * Q * sign
            if comp:
                coeff = 4 * P * (Q + r * hi) * (k == 0) - coeff
            row[z(a, b, c, d)] += w * (e if r else 1) * coeff * W[i - low][j - low]
    constant = row.pop(u(0))
    bound = max(map(abs, row.values()))
    assert constant + 12 * (2**n) * bound < 0, (constant, bound)
    return n, K, lo, hi, constant, bound


def check_set(rows, expected):
    groups = defaultdict(list)
    for certificate in rows:
        n, K, lo, hi, c, b = test(certificate)
        print(n, K, lo, hi, c, b)
        groups[n, K].append((lo, hi))
    assert set(groups) == set(expected)
    for n, K in sorted(groups):
        end = 0
        for a, b in sorted(groups[n, K]):
            assert a <= end
            end = max(end, b)
        # Eliminate larger biases from the first moment and spin flip.
        P = 2 ** (n - 2)
        assert (
            n * K * ((n - 1) * K - P) * end**2
            >= (n * K * (P - K) - P**2 + (P - K) ** 2) * Q**2
        )
        print("Unrestricted upper bound at length", n, "is", K - 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O")
    if len(sys.argv) != 1:
        raise RuntimeError("Run python certcheck.py")
    path = Path(__file__).resolve().with_name("certificates.json")
    rows = json.loads(path.read_text(encoding="utf-8"))
    check_set(rows, [(11, 445), (13, 1816), (15, 7380), (17, 29880), (19, 120670)])
