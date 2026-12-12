"""Exact calibration of the tensor interpolation lemma and row specialisation."""
from itertools import combinations, product
from math import comb
from collections import Counter


def alljets(d, t, r):
    # Coordinates in tensor basis indexed by words in [0,d], little-endian.
    for b in range(1 << d):
        for s in range(t + 1):
            for support in combinations(range(r), s):
                for errors in product(range(d), repeat=s):
                    v = 1
                    masks = {i: 2 << j for i, j in zip(support, errors)}
                    for j in range(r):
                        mask = masks.get(j, 1 + 2*b)
                        v = sum(v << (k*(d+1)**j) for k in range(d+1) if mask & (1 << k))
                    yield v, int(s == 0 and b == (1 << d)-1)


def rank_system(d,t,r):
    basis = {}
    n = 0
    failures = 0
    for v, b in alljets(d,t,r):
        n += 1
        while v:
            idx = v.bit_length()-1
            if idx not in basis:
                basis[idx] = v,b
                break
            w, c = basis[idx]
            v ^= w
            b ^= c
        if not v and b:
            failures += 1
    assert n == 2**d * sum(comb(r,s)*d**s for s in range(t+1))
    if r >= d+2*t:
        assert len(basis) == n
    print(f'd={d} t={t} r={r} independent={len(basis)}/{n} AND_feasible={not failures}')
    if failures:
        return None
    pol = 0
    for idx,(v,b) in sorted(basis.items()):
        if (v & pol).bit_count() % 2 != b:
            pol |= 1 << idx
    assert all((v & pol).bit_count() % 2 == b for v,b in alljets(d,t,r))
    return pol


def row_check(d,t,r,pol):
    exps = []
    while pol:
        a = pol & -pol
        pol -= a
        idx = a.bit_length()-1
        e = [0]*d
        for j in range(r):
            idx, letter = divmod(idx, d+1)
            if letter:
                e[letter-1] |= 1 << j
        exps.append(e)
    assert all(sum(e) < 2**r for e in exps)
    for b in range(1 << d):
        residual = Counter()
        for e in exps:
            subsets = []
            for j, a in enumerate(e):
                u = a
                support = [u]
                if b & (1<<j):
                    while u:
                        u = (u-1) & a
                        support.append(u)
                subsets.append(support)
            residual.update(product(*subsets))
        assert residual[(0,)*d] % 2 == (b == (1<<d)-1)
        assert all(not (0 < sum(e).bit_count() <= t)
                   for e,v in residual.items() if v & 1)
    print(f'  row terms={len(exps)} degree={max(map(sum,exps))}, all translates OK')


if __name__ == '__main__':
    for d,t in [(1,2),(2,1),(2,2),(3,2),(2,3)]:
        for r in [d+2*t-1, d+2*t]:
            pol = rank_system(d,t,r)
            if pol is not None: row_check(d,t,r,pol)
