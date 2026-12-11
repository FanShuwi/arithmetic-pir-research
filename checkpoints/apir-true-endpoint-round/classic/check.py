"""Tiny honest-edge checks for the AIS cubic and all-field bit-mask protocols."""
from fractions import Fraction
from itertools import combinations, product
from math import comb


def indicator(m, support, scalar, p):
    return tuple(scalar % p if j in support else 0 for j in range(m))


def check_ais():
    m = 12
    edges = {tuple(sorted((j, (j + k) % m))) for j in range(m) for k in (1, 2)}
    degree = 4
    assert len(edges) * 2 == m * degree
    target_sets = set(combinations(range(m), 3))
    for p in (3, 5):
        for node1, node2 in ((1, 2), (2, 1)):
            kappa = node2 * pow(node1, -1, p) % p
            pair_addr = {e: indicator(m, e, 1-kappa, p) for e in edges}
            singles = {j: indicator(m, (j,), -(1-kappa)*pow(kappa, -1, p), p)
                       for j in range(m)}
            assert len(set(pair_addr.values())) == len(edges)
            assert len(set(singles.values())) == m
            caught = set()
            directed_encounters = 0
            for s in target_sets:
                qtarget = indicator(m, s, 1, p)
                for root in s:
                    e = tuple(i for i in s if i != root)
                    if e not in edges:
                        continue
                    left = singles[root]
                    honest = tuple((a-b)*pow(node1, -1, p) % p for a,b in zip(left,qtarget))
                    right = tuple((a+node2*b) % p for a,b in zip(qtarget,honest))
                    assert right == pair_addr[e]
                    caught.add(s)
                    directed_encounters += 1
            expected = {s for s in target_sets if any(t in edges for t in combinations(s,2))}
            assert caught == expected
            assert directed_encounters == len(edges)*(m-2)
            assert len(caught) >= len(edges)*(m-degree-1)
        print(f"AIS F_{p}: both orientations; {m} singleton/{len(edges)} pair addresses;"
              f" {directed_encounters} true incidences; {len(caught)} distinct triples;"
              f" theoretical minimum {len(edges)*(m-degree-1)}")


def mask_graph():
    h = 3
    k = 3
    naddr = 1 << h
    optimum = Fraction(0)
    covered_dict = {a: [0] * naddr for a in range(naddr)}
    for a,r in product(range(naddr),range(h)):
        covered_dict[a][a^(1 << r)] = 1 << r
    for aa in range(1, 1 << naddr):
        caught_from_b = [0] * naddr
        for a in range(naddr):
            if aa >> a & 1:
                for b in range(naddr):
                    caught_from_b[b] |= covered_dict[a][b]
        rowmask = [0] * (1 << naddr)
        for bb in range(1, 1 << naddr):
            low = bb & -bb
            rowmask[bb] = rowmask[bb-low] | caught_from_b[low.bit_length()-1]
            t = rowmask[bb].bit_count()
            endpoints = aa.bit_count()+bb.bit_count()
            assert t <= min(h,endpoints-1)
            optimum = max(optimum, Fraction(t*k, endpoints))
    assert optimum == Fraction(h*k,h+1)
    unit_tests = 0
    for a,r,c,j,d in product(range(naddr),range(h),range(k),range(h),range(k)):
        b = a ^ (1<<r)
        sign = 1-2*((a>>r)&1)
        val = sign * (((b>>j)&1)-((a>>j)&1)) * int(d==c)
        assert val == int((j,d)==(r,c))
        unit_tests += 1
    print(f"bit-mask graph: {(2**naddr-1)**2} named endpoint selections; "
          f"max density {optimum}; {unit_tests} integer decoder coefficients")


if __name__ == '__main__':
    check_ais()
    mask_graph()
