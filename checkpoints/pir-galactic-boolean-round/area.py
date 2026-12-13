"""Finite checks for AREA and NOISY. Pure integer / rational arithmetic."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def proj2(a, b, i):
    aa, ab, bb = dot(a, a), dot(a, b), dot(b, b)
    det = aa*bb-ab*ab
    if det == 0:
        if aa:
            return F(a[i]**2, aa)
        return F(b[i]**2, bb) if bb else F()
    return F(bb*a[i]**2+aa*b[i]**2-2*ab*a[i]*b[i], det)


def diff2(a, b, i):
    d = tuple(x-y for x, y in zip(a, b))
    return F(d[i]**2, dot(d, d)) if d != (0,)*len(a) else F()


def geometry():
    for d in range(2, 9):
        half = list(product((-1, 1), repeat=d-1))
        full = list(product((-1, 1), repeat=d))
        s = t = 0
        for i in range(d):
            for h in half:
                a = (1,)+h
                b = tuple(-x if (j == i) != (i == 0) else x
                          for j, x in enumerate(a))
                assert a < b or b < a
                if a < b:
                    s += proj2(a, b, i)
            for v in full:
                w = list(v)
                w[i] *= -1
                if v < tuple(w):
                    t += diff2(v, w, i)
        assert 2*s/len(half) == 2*t/len(full) == d
        print(f'd={d} half={len(half)} span={2*s/len(half)} full={len(full)} diff={2*t/len(full)}')
    # Rational unit directions of lengths 65, including parallel and antipodal.
    u = [(65, 0, 0), (-65, 0, 0), (63, 16, 0), (60, 0, 25), (39, -52, 0)]
    for a, b in product(u, repeat=2):
        plus = tuple(x+y for x, y in zip(a, b))
        minus = tuple(x-y for x, y in zip(a, b))
        assert dot(plus, minus) == 0
        for i in range(3):
            assert proj2(a, b, i) == diff2(a, b, i)+diff2(a, tuple(-x for x in b), i)
    print('checked orthogonal sign decomposition for 25 ordered pairs')
    # Two orthogonal coordinate planes, each carrying one rotation.
    s1, s2 = F(16, 65)**2, F(25, 65)**2
    kappa = 2*(s1+s2)/min(s1, s2)
    assert kappa == F(881, 128)
    print(f'two angles: K={kappa}')


def maj(x, k):
    return int(x.bit_count() > k//2)


def weak(k):
    signs = range(1 << k)
    mean = F(comb(k-1, (k-1)//2), 1 << (k-1))
    assert mean**2 >= F(1, 2*k)
    for i in range(k):
        wrong = []
        for d in signs:
            wrong.append({s for s in signs if maj(s ^ d, k) != (((d ^ s) >> i) & 1)})
        assert {1-2*F(len(w), 1 << k) for w in wrong} == {mean}
        assert set.union(*wrong) == set(signs)
        assert not set.intersection(*wrong)
    print(f'k={k} weak signed bias={mean} universal good seeds per target=0')


def walks(limit):
    # Exact Pr[|S_j|>|S_{k-j}|] and the uniform separation bound.
    rows = [[comb(m, i) for i in range(m+1)] for m in range(limit+1)]
    total = 0
    for k in range(3, limit+1, 2):
        for j in range(1, k+1):
            ways = sum(a*b for r, a in enumerate(rows[j])
                       for z, b in enumerate(rows[k-j])
                       if abs(j-2*r) > abs(k-j-2*z))
            assert ways**2 * 192**2 * k >= j * (1 << (2*k))
            if k <= 11:
                assert ways == sum(maj(s, k) != maj(s ^ ((1 << j)-1), k)
                                   for s in range(1 << k))
            total += 1
    print(f'checked {total} separation counts, odd k through {limit}')


def erasure():
    k, rows = 5, (0, 1, 2, 3, 4, 5, 10)
    words = range(1 << k)
    enc = [sum(maj(x ^ r, k) << j for j, r in enumerate(rows)) for x in words]
    multiplicity = Counter(enc)
    bad = [x for x in words if multiplicity[enc[x]] > 1]
    assert len(bad) == 4
    assert {sum(x ^ h in bad for h in words) for x in words} == {4}
    print(f'k={k} rows={len(rows)} singleton={len(words)-len(bad)} erased={bad}')
    # All 2^10 databases, both target blocks, all h, all block masks.
    seen = []
    for j in range(2):
        left, right = Counter(), Counter()
        for h, s in product(words, range(4)):
            left[h, s] += 1
            right[h, s ^ (1 << j)] += 1
        seen.append((left, right))
    assert seen[0] == seen[1]
    dec = {enc[x]: x for x in words if x not in bad}
    trials = erased = 0
    for x, y, h in product(words, repeat=3):
        a, b = enc[x ^ h], enc[y ^ h]
        answers = [0, a, b, a ^ b]
        for j, target in enumerate((x, y)):
            for s in range(4):
                v = answers[s] ^ answers[s ^ (1 << j)]
                if v in dec:
                    assert dec[v] ^ h == target
                else:
                    erased += 1
                    assert target ^ h in bad
                trials += 1
    assert erased*8 == trials
    print(f'full two-block experiments={trials} false certificates=0 erased={erased} TV=0,0')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    geometry()
    for k in (3, 5, 7, 9):
        weak(k)
    walks(101)
    erasure()
