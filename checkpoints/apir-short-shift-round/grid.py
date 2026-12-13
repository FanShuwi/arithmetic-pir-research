"""Check rectangular identities over F2 from scratch. Run with Python >=3.10, no -O."""
from collections import defaultdict
from itertools import product
from pathlib import Path
from functools import lru_cache
from math import comb

def rotate(x, p, q, a, b):
    return sum(1 << (((i+a) % p)*q + (j+b) % q)
               for i in range(p) for j in range(q) if x >> (i*q+j) & 1)

def orbit(x, p, q, step, stride):
    return {rotate(x, p, q, i, j) for i in range(0,p,step) for j in range(0,q,stride)}

def exponents(x, p, q):
    a = b = 0
    while x:
        i, j = divmod((x & -x).bit_length()-1, q)
        a -= 1 << i
        b -= 1 << j
        x &= x-1
    return a % ((1<<p)-1), b % ((1<<q)-1)

def subsets(x):
    y = x
    while y:
        yield y
        y = (y-1) & x
    yield 0

def load():
    groups = defaultdict(set)
    for ln in Path(__file__).with_name('grid.txt').read_text().splitlines():
        if not ln or ln.startswith('#'):
            continue
        p,q,s,r,step,stride,*hs = ln.split()
        key = tuple(map(int, (p,q,s,r,step,stride)))
        assert hs
        for h in hs:
            x = int(h,16)
            assert x not in groups[key]
            groups[key].add(x)
    return groups

def check(key, reps):
    p,q,s,r,step,stride = key
    assert 0 < step <= p and p%step == 0 and 0 < stride <= q and q%stride == 0
    assert 0 <= s < p and 0 <= r < q
    c = set()
    for x in reps:
        assert 0 < x < 1 << (p*q)
        part = orbit(x,p,q,step,stride)
        assert x == min(part) and c.isdisjoint(part)
        c |= part
    d = {0}
    for x in c:
        d.symmetric_difference_update(subsets(x))
    z = left = right = 0
    for x in c | d:
        a,b = (j.bit_count() for j in exponents(x,p,q))
        if x in c:
            assert a <= s and (a or b <= r)
            right += not a
        if x in d:
            assert b <= r and (b or a <= s)
            left += not b
        if a == b == 0:
            assert x in c and x in d
            z += 1
    print('rect',p,q,s,r,'reps',len(reps),'c,d',len(c),len(d),
          'degree',max(map(int.bit_count,c|d)),'axes',right,left,z)
    return c,d

def strict_four_three():
    # In the stronger test no alpha=0 in c and no beta=0 in d.
    # Use all 4096 masks independently, no symmetry assumption.
    ab = [tuple(z.bit_count() for z in exponents(x,4,3)) for x in range(4096)]
    pivots = {}
    columns = 0
    for x,(a,b) in enumerate(ab):
        if a != 1:
            continue
        columns += 1
        row = sum(1 << y for y in subsets(x) if ab[y][1] != 1)
        while row:
            j = row.bit_length()-1
            if j not in pivots:
                pivots[j] = row
                break
            row ^= pivots[j]
    assert 0 not in pivots
    print('strict 4 3 1 1, all masks, columns',columns,'rank',len(pivots),'augmented',len(pivots)+1)

def direct(c,d):
    # F4096 = F2[T]/(T^12+T^6+T^4+T+1). g=T generates all nonzero elements.
    log = {}
    x = 1
    for i in range(4095):
        assert x not in log and x != 0
        log[x] = i
        x <<= 1
        if x >> 12:
            x ^= 0x1053
    assert x == 1
    exp = list(log)
    def pack(m,w):
        y = 0
        for i in range(w):
            if m >> i & 1:
                y ^= exp[(4095//((1<<w)-1))*i]
        return y
    assert len(set(pack(i,4) for i in range(16))) == 16
    assert len(set(pack(i,3) for i in range(8))) == 8
    def cell(i,j,k):
        a,b = divmod(k,3)
        return exp[(273*a*(1<<i)+585*b*(1<<j))%4095]
    basis = [[cell(i,j,k) for k in range(12)] for i in range(4) for j in range(3)]
    def linear(y,w):
        a = 0
        for i in range(12):
            if y>>i & 1:
                a ^= w[i]
        return a
    @lru_cache(None)
    def values(y):
        z = [linear(y,w) for w in basis]
        out = {}
        for mask in c|d:
            a = 0
            t = mask
            while t:
                w = z[(t & -t).bit_length()-1]
                if not w:
                    break
                a += log[w]
                t &= t-1
            else:
                out[mask] = a
        return out
    def degree_ok(vals):
        return all(v == vals[0] ^ xor(vals[1<<i] ^ vals[0] for i in range(m.bit_length()) if m>>i & 1)
                   for m,v in enumerate(vals))
    def xor(it):
        x = 0
        for t in it:
            x ^= t
        return x
    trials = 0
    addresses = {}
    for u,v in product(range(16),range(8)):
        a,b = pack(u,4),pack(v,3)
        def scale(polynomial):
            out = []
            for h in polynomial:
                i,j = exponents(h,4,3)
                if (i and not a) or (j and not b):
                    continue
                out.append((h,i*log.get(a,0)+j*log.get(b,0)))
            return out
        def fun(y,terms):
            table = values(y)
            return xor(exp[(f+table[t])%4095] for t,f in terms if t in table)
        off = sum(1 << (3*i+j) for i in range(4) for j in range(3)
                  if (u>>i)&(v>>j)&1)
        addresses[u,v] = (off,scale(d if u else c),scale(c if v else d))
    for y in range(4096):
        f,g = {},{}
        for (u,v),(off,L,R) in addresses.items():
            f[u,v] = fun(y,L)
            g[u,v] = fun(y,R)
            assert f[u,v] ^ fun(y^off,R) == int(bool(u and v))
            trials += 1
        assert all(degree_ok([f[u,v] for v in range(8)]) for u in range(16))
        assert all(degree_ok([g[u,v] for u in range(16)]) for v in range(8))
    print('direct F4096, all 4 x 3 masks, affine tests on both sides, triples',trials)

def protocol(rectangles,n,k):
    for p in range(n+1):
        q = n-p
        assert min(p,q) <= k or (max(p,q),min(p,q),k,k) in rectangles
    V = sum(comb(n,j) for j in range(k+1))
    for e in (1,3):
        print('n,k,e',n,k,e,'each up bits',n*n,'each down words',V,
              'bits',2*n*n+2*e*V,'whole words',2*((n*n+e-1)//e+V))

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    rectangles = {}
    for key,block in sorted(load().items()):
        rectangles[key[:4]] = check(key,block)
    strict_four_three()
    direct(*rectangles[4,3,1,1])
    protocol(rectangles,9,1)
    protocol(rectangles,12,2)
    protocol(rectangles,13,2)
