"""A joint decoder, a nonfunctional conditional query, and exact marginal counts."""
from collections import Counter
from fractions import Fraction
from random import Random
from pairs import Grid, answer, prepare, wire, xor

R = Grid(2, 2)
U = 3 * R.P
V = len(R.names)


def polynomial():
    # Record masks for c0,c1,c2,c3 on four binary unit columns in parallel.
    c0,c1,c2,c3 = 1,3,5,15
    out = {}
    h0,h1 = (1,0),(1,1)
    for v, h, key in [(c0,(),()), (c1,(h0,),()), (c1,(),(1,)),
                      (c2,(h1,),()), (c3,(h0,h1),()), (c3,(h1,),(1,))]:
        # Untagged constant terms have zero two-end sum.
        if key:
            out[h,key] = v
        out[h,(0,)+key] = v
    for v, h, key in [(c2,(),(0,1)), (c3,(h0,),(0,1)), (c3,(),(2,))]:
        out[h,key] = out.get((h,key),0) ^ v
    return out


def base(x, seed, leak):
    a = int(seed & 3 == 0)
    b = a if x & 1 == 0 else int(seed & 12 == 0)
    z = seed >> 4
    if leak and x == 3 and (seed & 15) == 5:
        b = 1
    q,r,h = (a << 1) ^ (z << 2), 1 ^ (b << 1) ^ ((z ^ (a*b)) << 2), x ^ a ^ (b << 1)
    return q,r,h


def before(q,h):
    return xor(v for (word,key),v in polynomial().items()
               if all((q >> i) & 1 for i in key) and all((h >> i) & 1 for k,i in word))


def delta_tv(a,b):
    return Fraction(sum(abs(a[i]-b[i]) for i in a.keys() | b.keys()),64)


def contract(table,h):
    return xor(v for j,v in table.items() if R.H(h,j))


def pack(q):
    return sum(((q >> j) & 1) << (j*R.P) for j in range(3))


def test(leak, errors):
    rng = Random(123)
    prog = prepare(R,polynomial())
    hist = [[Counter() for _ in range(4)] for _ in range(2)]
    count = 0
    wrong = [0]*4
    for x in range(4):
        edges = set()
        for seed in range(32):
            q,r,h = base(x,seed,leak)
            if errors and seed == 0:
                h ^= 1
            edges.add((q,r))
            for i,val in enumerate((q,r)):
                hist[i][x][val] += 1
            old = before(q,h) ^ before(r,h)
            assert old == 1 << (x ^ int(errors and seed == 0))
            wrong[x] += old != (1 << x)
            for _ in range(3):
                L = (rng.getrandbits(U) & ~pack(7)) | pack(q)
                M = R.delta(h, q ^ r)
                T = L ^ M
                assert M.bit_length() <= U
                assert T & pack(7) == pack(r)
                assert T ^ M == L
                vl = contract(answer(prog,wire(L,U)),h)
                vr = contract(answer(prog,wire(T,U)),h)
                assert vl ^ vr == old
                count += 4
        if (x & 1) and not leak:
            assert len(edges) > len({l for l,r in edges})
    tv = tuple(max(delta_tv(a,b) for a in side for b in side) for side in hist)
    assert tv == (0,Fraction(int(leak),16))
    assert wrong == [int(errors)]*4
    print('unit column checks', count, 'TV L,R', *tv, 'max error', Fraction(max(wrong),32))


if __name__ == '__main__':
    assert (U,V) == (363,6)
    print('per site U,V', U,V, 'GF(8) words', 2*(U//3+V), 'bits', 2*(U+3*V))
    test(False,False)
    test(True,False)
    test(False,True)
    print('PASS')
