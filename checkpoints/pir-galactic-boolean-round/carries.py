"""Cyclic-window tests, using just Python 3 and the adjacent singer.py."""
from itertools import combinations
import singer

def rot(i, w, l):
    return sum(1 << ((i+j) % w) for j in range(l))

def load(S, w):
    return tuple(sum((e >> i) & 1 for e in S) for i in range(w))

def pval(d, h):
    w = len(d)
    M = (1 << w)-1
    p = []
    for i in range(w):
        j = (i+1) % w
        v = sum((d[(j+k) % w]+((h >> ((j+k) % w)) & 1)) << k
                for k in range(w))
        assert v % M == 0 and 1 <= v//M <= w+1
        p.append(v//M)
    for i in range(w):
        assert 2*p[i] == p[i-1]+d[i]+((h >> i) & 1)
    return p

def passes(d, a, l):
    return not sum(d[(a+i) % len(d)] << i for i in range(l)) % (1 << l)

def zeta(tab):
    b = 1
    while b < len(tab):
        for j in range(len(tab)):
            if j & b:
                tab[j] ^= tab[j ^ b]
        b *= 2

def windows(w, k, E, tests):
    M = (1 << w)-1
    sums, vectors = [], []
    for mask in range(1 << len(E)):
        S = [e for i,e in enumerate(E) if mask >> i & 1]
        sums.append(sum(S))
        vectors.append(load(S, w))
    for starts, l in tests:
        v = [int(all(passes(d, a, l) for a in starts)) for d in vectors]
        zeta(v)
        assert v[0] == 1
        cap = len(starts)*((k-1)*((1 << l)-1)+l)
        peak = max((1+(a-1) % M).bit_count()
                   for a,f in zip(sums, v) if f and a)
        assert peak <= cap
        print("ANF", w, k, len(E), starts, l, "terms", sum(v),
              "positive weight", peak, "cap", cap)
    if k != 2:
        return
    L = (w+1).bit_length()
    for mask in range(1, 1 << len(E)):
        s, d = sums[mask], vectors[mask]
        h = -s % M
        p = pval(d, h)
        v = 0
        for j,e in enumerate(E):
            if mask >> j & 1:
                v |= e
        # Worst uncovered run for a positive-weight or all-ones residue.
        for a in range(w):
            s0 = h.bit_count() + L
            assert v & rot(a, w, min(w, s0))
            for l in (1,2,3):
                if h & rot(a, w, l) or not passes(d, a, l):
                    continue
                assert p[a-1] >= 1 << l
                assert max(d[(a-b) % w] for b in range(1,L+1)) > (1 << l)-2
    print("carry profiles", (1 << len(E))-1)

def boolean(w=5):
    # An actual w=5 identity from SINGER section 3. Project each endpoint.
    rows = [((1 << ((j+1) % w))+(1 << ((j+2) % w)),
             (1 << ((j+3) % w))+(1 << ((j+4) % w))) for j in range(w)]
    assert all((e | f | (1 << j)) == (1 << w)-1
               for j,(e,f) in enumerate(rows))
    E = set(e for row in rows for e in row)
    for e in E:
        assert sum(e in row for row in rows) == 2
    support = set(tuple(sorted(row)) for row in rows)
    for I in combinations(range(w), 2):
        J = {e for e in E if e & sum(1 << j for j in I)}
        v = {()}
        for S in support:
            t = tuple(e for e in S if e in J)
            assert t
            v ^= {t}
        assert len(v) >= 1 << (w-3)
        for b in range(w-3):
            for T in combinations(J,b):
                assert sum(set(T) <= set(S) for S in v) % 2 == 0
    print("Boolean projections", len(list(combinations(range(w), 2))))

def certificate():
    w, r, E, H = 9, 2, {3,9,17}, {1,3,5,9,17}
    sol = singer.solve(w,E,H,4,3)
    R = singer.verify(w,E,H,4,sol)[0][1]
    tests = 0
    profiles = []
    for S in R:
        d = load(S,w)
        h = -sum(S) % 511
        p = pval(d,h)
        profiles.append(d)
    for l in (1,2):
        for t in range(1, (w-r-1)//((1 << l)-1+l)+1):
            for starts in combinations(range(w),t):
                assert sum(all(passes(d,a,l) for a in starts)
                           for d in profiles) % 2 == 1
                tests += 1
    print("odd counts on nine-bit certificate", tests)

def bounds(w, r):
    L = (w+1).bit_length()
    candidates = []
    for l in range(1, w.bit_length()):
        B = 1 << l
        t = min((w-r-1)//(B-1+l), w//max(l,L))
        candidates.append((2*(t-r)*(B-2)-3*t*t,B,t))
    value,B,t = max(candidates)
    assert r < t and t*(B-1+B.bit_length()-1) < w-r
    assert value > w-r-r-1
    print("w r",w,r,"B t",B,t,"degree",value,"ratio %.6f"%(value/w),
          "log2(terms+1) at least",w-2*r-1,"or",w-2*r-2*L)

if __name__ == "__main__":
    boolean()
    windows(5,2,[e for e in range(1,31) if e.bit_count() <= 2],
            [((4,),2),((0,3),1)])
    windows(12,2,[1,2,3,5,9,17,33,65,129,257,513,1025,2049,2048,2050],
            [((11,),2),((11,0),2),((0,6),2),((10,),3)])
    windows(15,3,[7,11,19,35,67,131,259,515,1027,2051,4099,8195,16387,1],
            [((14,),2),((0,),2)])
    certificate()
    for m in (16,20,24,32,48,64):
        bounds(1 << m, m)
