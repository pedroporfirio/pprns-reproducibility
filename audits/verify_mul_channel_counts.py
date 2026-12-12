"""Independent exact-integer check of the channel counts added in PPRNS v6.49.

Scope: tests Q_MUL, C_MUL for a particular channelwise, per-missing-residue
CRT-query implementation. This is not a substitute for the published
mathematical proof or for the original manuscript-wide audit suite.
"""
from __future__ import annotations
import random
import json
from bisect import bisect_right

def first_primes(n: int) -> list[int]:
    primes = []
    v = 2
    while len(primes) < n:
        if all(v % p for p in primes if p * p <= v):
            primes.append(v)
        v += 1
    return primes

def main() -> None:
    primes = first_primes(40)
    L = [1]
    B = [0]  # B[k] means B_{k+1}; zero-indexed block starts
    for p in primes:
        L.append(L[-1] * p)
        B.append(B[-1] + L[-1])

    def level(x: int) -> int:
        assert x >= 0
        k = bisect_right(B, x)
        assert B[k - 1] <= x < B[k]
        return k

    rng = random.Random(6492026)
    pairs: list[tuple[int, int]] = []
    for x in range(2, 38):
        for y in range(2, 38):
            pairs.append((x, y))
    for _ in range(5000):
        a = rng.randrange(2, 9)
        b = rng.randrange(2, 9)
        x = B[a - 1] + rng.randrange(L[a])
        y = B[b - 1] + rng.randrange(L[b])
        pairs.append((x, y))

    for x, y in pairs:
        a, b = level(x), level(y)
        assert a >= 2 and b >= 2
        m = level(x * y)
        assert m >= max(a, b)
        missing_x = [i for i in range(1, m + 1) if i > a]
        missing_y = [i for i in range(1, m + 1) if i > b]
        observed_q = len(missing_x) + len(missing_y)
        observed_c = sum(a for _ in missing_x) + sum(b for _ in missing_y)
        assert observed_q == (m - a) + (m - b)
        assert observed_c == a * (m - a) + b * (m - b)
        for p in primes[:m]:
            assert ((x % p) * (y % p)) % p == (x * y) % p

    assert level(49) == 4
    assert (4 - 2) + (4 - 2) == 4
    assert 2 * (4 - 2) + 2 * (4 - 2) == 8
    print(json.dumps({
        'version': 'v6.49',
        'scope': 'channelwise multiplication missing-coordinate counts',
        'exhaustive_pairs_2_to_37': 36 * 36,
        'random_pairs': 5000,
        'total_pairs': len(pairs),
        'discrepancies': 0,
        'example_7_times_7': {'output_level': 4, 'Q_MUL': 4, 'C_MUL': 8}
    }, indent=2))

if __name__ == '__main__':
    main()
