"""Exact small checks for CUBE.md. Standard library, no protocol randomness."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb, log, log2, ceil


def sample(D, m):
    """Count every signed substitution by its output multiplicities."""
    pts = range(1 << D)
    ys = range(1 << m)
    choices = Counter()
    for h in product(range(m), repeat=D):
        images = [sum(((y >> j) & 1) << k for k, j in enumerate(h)) for y in ys]
        for z in pts:
            c = Counter(x ^ z for x in images)
            choices[tuple(c[x] for x in pts)] += 1
    count = sum(choices.values())
    assert count == (2 * m) ** D
    worst = Q(0)
    for subset in range(1, 1 << (1 << D)):
        S = [x for x in pts if subset >> x & 1]
        mu = Q(len(S), 1 << D)
        vals = [(Q(sum(v[x] for x in S), 1 << m), n) for v, n in choices.items()]
        first = sum(v*n for v, n in vals) / count
        second = sum(v*v*n for v, n in vals) / count
        hit = Q(sum(n for v, n in vals if v), count)
        assert first == mu and hit*second >= mu**2
        # Conditional on the distance l between y,y', mismatch rate is l/m.
        check = Q(0)
        for l in range(m+1):
            q = Q(l, m)
            joint = sum(q**((x ^ z).bit_count()) *
                        (1-q)**(D-(x ^ z).bit_count()) for x in S for z in S) / (1 << D)
            # Rational form of joint <= mu^(2/(1+|rho|)).
            assert joint**max(l, m-l) <= mu**m
            check += Q(comb(m, l), 1 << m)*joint
        assert second == check
        worst = max(worst, second / mu**2)
    print(f"D={D} m={m} restrictions={count} subsets={subset} max E[T^2]/mu^2={worst}")


def rank(rows, p):
    basis = {}
    for x in rows:
        x = list(x)
        for i in range(len(x)):
            a = x[i] % p
            if not a:
                continue
            if i not in basis:
                basis[i] = [v*pow(a, -1, p) % p for v in x]
                break
            x = [(u-a*v) % p for u, v in zip(x, basis[i])]
    return len(basis)


def partitions(n, k=0):
    if n == 0:
        yield ()
        return
    for b in range(k+1):
        for part in partitions(n-1, max(k, b+1)):
            yield (b,) + part


def check_ranks():
    D = 3
    stats = Counter()
    for labels in partitions(1 << D):
        for d in [1, 2]:
            monos = [j for j in range(1 << D) if j.bit_count() <= d]
            evals = [tuple(int(x & j == j) for j in monos) for x in range(1 << D)]
            rows = [[u-v for u, v in zip(evals[x], evals[y])]
                    for x, y in combinations(range(1 << D), 2) if labels[x] == labels[y]]
            dim = {p: len(monos) - rank(rows, p) for p in [2, 3, 5, 65537]}
            # For these row differences Hadamard bounds minors by 6^3 < 65537.
            assert dim[65537] <= min(dim.values())
            stats[d, dim[3]-dim[2]] += 1
            if labels == tuple(x.bit_count() % 3 for x in range(1 << D)) and d == 1:
                assert dim[2] == dim[65537] == 1 and dim[3] == 2
                print("mod-3 grouping, d=1", dim)
    assert sum(stats.values()) == 2*4140
    print("all partitions of 8 points, (d,dim3-dim2):", sorted(stats.items()))


def weights(D, d, p):
    mon = [j for j in range(1 << D) if j.bit_count() <= d]
    vals = [[int(x & j == j) for j in mon] for x in range(1 << D)]
    def weight(c):
        return sum(sum(i*j for i,j in zip(c, row)) % p != 0 for row in vals)
    minimum = min(weight(c) for c in product(range(p), repeat=len(mon)) if any(c))
    assert minimum == (1 << (D-d))
    print(f"p={p} D={D} d={d} min support={minimum}/{1<<D}")


def log_bound(v, d):
    def lb(m):
        total = term = 1
        for j in range(1, d+1):
            term = term * (m+1-j) // j
            total += term
        return log2(total)
    L = v+d+2
    m = (L*L+d-1)//d
    # For the illustrative bound only, round log2 of the repetition count up.
    logT = log2(2*(d+2)*log(2)) + 2*L**2*log(2)/m
    return m, ceil(lb(v+d+1)), ceil(lb(m)) + ceil(logT)


if __name__ == "__main__":
    for i in [1, 2, 3, 4, 8]:
        sample(3, i)
    check_ranks()
    for p0 in [2, 3, 5]:
        weights(3, 2, p0)
    print("v d m log2R(0/2) log2R(any field) rounded up for illustration")
    for v0, d0 in [(1024, 32), (4096, 256), (65536, 4096)]:
        print(v0, d0, *log_bound(v0, d0))
