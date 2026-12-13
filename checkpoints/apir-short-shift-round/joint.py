"""Cyclic tests for a common two-row invariant, then all-mask lowering and a PIR."""
from functools import cache
from itertools import product
from hashlib import sha256
from random import Random


@cache
def proper(i):
    t = (i-1)&i
    result = []
    while t:
        result.append(t)
        t = (t-1)&i
    return tuple(result)


def solve(m,l):
    M = (1<<m)-1
    def high(y):
        return ((l-y)%M).bit_count()>m//2
    basis = {}
    def red(v,tag):
        while v:
            p = v.bit_length()
            if p not in basis:
                return p,v,tag
            w,t = basis[p]
            v ^= w
            tag ^= t
        return 0,v,tag
    def project(A,B):
        return sum(1<<(x+(y<<m)) for x in A for y in B if high(x+y))
    powers = [1<<i for i in range(m)]
    residue = project(powers,powers)
    tag = 0
    options = list(product(range(3,M+1,2),repeat=2))
    options.sort(key=lambda z:sum(u.bit_count() for u in z))
    for j,(a,b) in enumerate(options):
        if not residue:
            break
        row = project(proper(a),proper(b))
        p,v,code = red(row,1<<j)
        if p:
            basis[p] = (v,code)
            if p>=residue.bit_length():
                _,residue,tag = red(residue,tag)
    if residue:
        print('impossible m l rank rank_aug',m,l,len(basis),len(basis)+1)
        return None
    terms = [t for j,t in enumerate(options) if tag>>j&1]
    # Full ordinary coefficient expansion and independent formal shift checks.
    poly = set()
    for a,b in terms:
        poly.symmetric_difference_update(product(proper(a),proper(b)))
    assert not {x for x in poly ^ set(product(powers,powers)) if high(sum(x))}
    for i in range(2):
        diff = set()
        for a,b in poly:
            if i:
                diff.symmetric_difference_update((a,t) for t in (0,)+proper(b))
            else:
                diff.symmetric_difference_update((t,b) for t in (0,)+proper(a))
        assert not diff
    degree = max([a.bit_count()+b.bit_count() for a,b in poly] or [0])
    print('solved m l summands monomials degree',m,l,len(terms),len(poly),degree)
    return terms,degree


def reps(m):
    M = (1<<m)-1
    return [j for j in range(M) if j==min(j*2**i % M for i in range(m))]


def anf(a):
    a = list(a)
    for j in range(len(a).bit_length()-1):
        for i in range(len(a)):
            if i>>j&1:
                a[i] ^= a[i^(1<<j)]
    return a


def field():
    # z^7+z+1. All nonzero elements occur as powers of z.
    powers = [1]
    for _ in range(126):
        z = powers[-1]<<1
        powers.append(z if z<128 else z^131)
    assert set(powers)==set(range(1,128))
    logs = {a:i for i,a in enumerate(powers)}
    K = range(128)
    mul = [[powers[(logs[i]+logs[j])%127] if i*j else 0 for j in K] for i in K]
    def power(x,n):
        return powers[(logs[x]*n)%127] if x else int(not n)
    traces = []
    for i in K:
        v = 0
        for j in range(7):
            v ^= power(i,1<<j)
        assert v == i&1
        traces.append(v)
    return K,mul,power,traces


def tables():
    K,mul,power,traces = field()
    V = range(64)
    # Each orbit l>0 has 7 terms. Trace the complete sum, including the term l=0.
    weight = {}
    b = {i:[power(x*2+1,i)^power(x*2,i)^1 for x in V] for i in range(3,128,2)}
    for l in reps(7):
        terms,B = solve(7,l)
        assert B<=6
        # Evaluate the invariant at even representatives of its 2x2 orbits.
        z = [0]*4096
        for i,j in terms:
            bj = b[j]
            for x,c in enumerate(b[i]):
                if not c:
                    continue
                prod = mul[c]
                pos = x*64
                for y,v in enumerate(bj):
                    z[pos+y] ^= prod[v]
        weight[l] = z
    # Binary affine slice t=1+sum(1+lambda_i) z^i, i=1..6.
    # On row (y, y_j) use Y=y+sum(y+y_j) z^j.
    # Point 1 has all six lambda_i equal to one.
    vals = [bytearray(64) for i in range(1<<14)]
    for p in V:
        t = 1+2*(63^p)
        table = [0]*4096
        for l,z in weight.items():
            tr = [traces[v] for v in mul[power(t,l)]]
            for i,v in enumerate(z):
                table[i] ^= tr[v]
        div = [v>>1 for v in mul[power(t,-1)]]
        for x,i in enumerate(div):
            for y,j in enumerate(div):
                vals[(x<<7)+y][p] = table[64*i+j]^int(p==63 and x&y&1)
    masks = []
    for key,data in enumerate(vals):
        cf = anf(data)
        assert max([k.bit_count() for k,v in enumerate(cf) if v] or [0])<=3
        masks.append(sum(v<<j for j,v in enumerate(cf)))
        for p,v in enumerate(data):
            t = 1+2*(p^63)
            need = int(p==63 and key&1)
            assert vals[key^(t<<7)][p]^v == need
            need = int(p==63 and ((key>>7)&1))
            assert vals[key^t][p]^v == need
    print('independent shifts',2*64*len(masks),'ANF digest',
          sha256(b''.join(v.to_bytes(8,'little') for v in masks)).hexdigest())
    return masks


def protocol(table):
    V = range(256)
    pivots = (5,6,7)
    def bits(a):
        return [i for i in range(8) if a>>i&1]
    keys = [a for a in V if a.bit_count()<=1 or (a.bit_count()==2 and a>>5)]
    words = [a for a in V if a.bit_count()<=3 and (a>>5).bit_count()<=1]
    assert len(keys)==27 and len(words)==74
    rng = Random(20261214)
    db = [rng.randrange(8) for _ in V]
    def send(v,db):
        def col(z):
            def read(key):
                # lambda_j = x_j + 1 + z_j
                r = 0
                for sub in keys:
                    if sub&key==sub and not (z&(key^sub)):
                        r ^= v[sub]
                return r
            ans = set()
            for p in pivots:
                adj = list(range(5))+[p]
                def row(i):
                    q = read(1<<i)
                    return q+sum((q^read((1<<i)+(1<<j)))<<(k+1) for k,j in enumerate(adj))
                i,j = [x for x in pivots if x!=p]
                mon = table[(row(i)<<7)+row(j)]
                for k in range(64):
                    if mon>>k&1:
                        Z = sum(1<<adj[b] for b in bits(k))
                        for S in words:
                            if S&Z==S and not (z&(S^Z)):
                                ans.symmetric_difference_update([S])
            return ans
        val = {s:0 for s in words}
        for z,entry in enumerate(db):
            if entry:
                for s in col(z):
                    val[s] ^= entry
        return val
    def value(v,x):
        z = 0
        for s,b in v.items():
            if x&s==s:
                z ^= b
        return z
    # Independent random test points on the full dense database.
    for j in range(8):
        x = rng.randrange(256)
        L = {s:rng.randrange(2) for s in keys}
        R = {s:L[s]^int(s&x==s) for s in keys}
        l,r = value(send(L,db),x),value(send(R,db),x)
        assert l^r==db[x]
        if j==0:
            print('dense address L R value',x,l,r,db[x])
    # All targets and all 256 unit columns at one complete left seed.
    L = {s:rng.randrange(2) for s in keys}
    count = 0
    for z in V:
        unit = [int(j==z) for j in V]
        front = send(L,unit)
        for x in V:
            R = {s:L[s]^int(s&x==s) for s in keys}
            assert value(front,x)^value(send(R,unit),x)==(x==z)
            count += 1
    print('unit tests',count,'dense tests',8)
    for e in (1,3):
        U,W = len(keys),len(words)
        print('width U V raw padded-words',e,U,W,2*U+2*e*W,2*((U+e-1)//e+W))


if __name__=='__main__':
    for m in (3,5):
        assert solve(m,1) is None
    protocol(tables())
