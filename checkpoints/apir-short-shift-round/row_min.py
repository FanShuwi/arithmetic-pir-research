"""Least total degrees in a few small unrestricted row-polynomial instances."""
from itertools import product
from functools import cache


@cache
def divisors(mask):
    out = []
    z = mask
    while z:
        out.append(z)
        z = (z-1) & mask
    return out+[0]


def candidates(D,M):
    if D == 1:
        if M > 0:
            yield (M,)
        return
    for i in range(1,M-D+2):
        for t in candidates(D-1,M-i):
            yield (i,)+t


def least(D,h,M):
    basis = {}
    rows = {}
    cols = []
    for B in range(D,M+1):
        if B.bit_count() < h:
            continue
        for b in candidates(D,B):
            label = 1 << len(cols)
            cols.append(b)
            eq = 1
            for e in product(*(divisors(i) for i in b)):
                if not any(e) or sum(e).bit_count() >= h:
                    continue
                support = tuple(int(a != z) for a,z in zip(b,e))
                pos = e+support
                eq ^= 1 << rows.setdefault(pos,len(rows)+1)
            while eq > 1:
                i = eq.bit_length()-1
                if i in basis:
                    vec,mask = basis[i]
                    eq ^= vec
                    label ^= mask
                else:
                    basis[i] = (eq,label)
                    break
            if eq == 1:
                result = [v for i,v in enumerate(cols) if label >> i & 1]
                # Check the affirmative solution on the full set of Boolean centers.
                for center in product(range(2),repeat=D):
                    seen = set()
                    for mon in result:
                        for e in product(*(divisors(i) if v else (i,) for i,v in zip(mon,center))):
                            if sum(e).bit_count() < h:
                                seen ^= {e}
                    assert seen == ({(0,)*D} if all(center) else set())
                return B,len(basis),len(cols),len(result)
    raise ValueError('cap too small')


if __name__ == '__main__':
    for h,limits in [(2,[6,7,11,13,14,15]),(3,[30,31,47]),(4,[120,126])]:
        for D,M in enumerate(limits,1):
            res = least(D,h,M)
            assert res[0] == M
            print('h D minimum rank columns used',h,D,*res,flush=True)
