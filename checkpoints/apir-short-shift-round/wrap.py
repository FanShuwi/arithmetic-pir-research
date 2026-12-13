"""Cyclic row constraints with and without the zero column-arithmetic condition."""
from functools import cache
from itertools import product


@cache
def submasks(x):
    return tuple(i for i in range(x+1) if (x & i) == i)


def ranks(D,m,h,zero):
    M = (1 << m)-1
    rows, basis = {}, {}
    cols = 0
    reps = range(1,M+1)
    for a in product(reps, repeat=D):
        if 0 < (sum(a) % M).bit_count() < h:
            continue
        cols += 1
        col = 1
        for b in product(*(submasks(i) for i in a)):
            t = sum(b)
            if not t:
                continue
            w = (t % M).bit_count()
            if 0 < w < h or (zero and not w and b != a):
                center = tuple(i != j for i,j in zip(a,b))
                col ^= 1 << rows.setdefault((b,center),len(rows)+1)
        while col:
            i = col.bit_length()-1
            if i not in basis:
                basis[i] = col
                break
            col ^= basis[i]
    # The target has just bit 0, the last pivot tested by this convention.
    result = (len(basis),len(basis)+int(0 not in basis))
    print('D m h zero cols rows ranks',D,m,h,zero,cols,1+len(rows),*result,flush=True)
    return result


def product4(xs):
    r = 1
    for v in xs:
        b = r << 1
        if b & 4:
            b ^= 7
        r = (r if v & 1 else 0) ^ (b if v & 2 else 0)
    return r


def example():
    cnt = miss = 0
    for Y in product(range(4), repeat=3):
        for u in product(range(2),repeat=3):
            sum_right = [0,0]
            for v in range(4):
                D = tuple(y ^ (c*v) for c,y in zip(u,Y))
                if v:
                    w = product4([v,v])
                    assert product4([v,w]) == 1
                    G = product4([product4([y,w]) for y in D])
                    wrong = G
                else:
                    G = product4(D)
                    wrong = 0
                target = int(all(u) and v != 0)
                sum_right[0] ^= target ^ G
                sum_right[1] ^= target ^ wrong
                cnt += 1
            assert not sum_right[0]
            miss += bool(sum_right[1])
    assert miss == 8*27
    print('F4 evaluations, wrong zero breaks degree on slices',cnt,miss)


if __name__ == '__main__':
    for D,m,h,zero,ok in [(3,3,2,0,False), (3,3,2,1,False),
                          (3,5,3,0,False), (3,5,3,1,False),
                          (4,2,1,0,True), (4,2,1,1,False),
                          (3,2,1,1,True), (3,4,2,1,True)]:
        r,t = ranks(D,m,h,zero)
        assert (t == r) == ok
    example()
