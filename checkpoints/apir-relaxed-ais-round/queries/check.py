"""Exact native-query and modular-fiber calibrations, using the Python standard library."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, factorial, lcm


class Field:
    """Binary polynomial extension, or prime field with degree one."""
    def __init__(self, p, deg, modulus=0):
        assert deg == 1 or p == 2
        self.p = p
        self.e = deg
        self.size = p**deg
        self.modulus = modulus

    def add(self, x, y):
        return (x+y) % self.p if self.e == 1 else x ^ y

    def sub(self, x, y):
        return (x-y) % self.p if self.e == 1 else x ^ y

    def mul(self, x, y):
        if self.e == 1:
            return x*y % self.p
        v = 0
        while y:
            if y & 1:
                v ^= x
            x <<= 1
            y >>= 1
            if x & self.size:
                x ^= self.modulus
        return v

    def power(self, x, exponent):
        v = 1
        while exponent:
            if exponent & 1:
                v = self.mul(v, x)
            x = self.mul(x, x)
            exponent >>= 1
        return v


def period(f, x, bound):
    t = x
    for d in range(1, bound+1):
        t = f.power(t, f.p)
        if t == x:
            return d
    return None


def dot(f, xs, ys):
    v = 0
    for x, y in zip(xs, ys):
        v = f.add(v, f.mul(x,y))
    return v


def unpack(f, g, y, n):
    row = [f.power(g,j) for j in range(n)] + [y]
    mat = []
    for _ in range(n):
        mat.append(row)
        row = [f.power(x,f.p) for x in row]
    for i in range(n):
        j = next(j for j in range(i,n) if mat[j][i])
        mat[i], mat[j] = mat[j], mat[i]
        inv = f.power(mat[i][i], f.size-2)
        mat[i] = [f.mul(inv,v) for v in mat[i]]
        for j in range(n):
            if i != j:
                c = mat[j][i]
                mat[j] = [f.sub(x,f.mul(c,v)) for x,v in zip(mat[j],mat[i])]
    return tuple(row[-1] for row in mat)


def native_case(f, n=3):
    # Choose an actual input of full field degree to exercise failure.
    z = next(x for x in range(1,f.size) if period(f,x,f.e)==f.e)
    db = [z, 1, f.power(z,2)]
    ok_fallback = lcm(*(period(f,x,f.e) for x in db)) <= n
    # With n fixed the short protocol in this test is the elementary bit-mask PIR.
    seeds = list(product(range(2), repeat=n))
    marg = Counter()
    pairs = fails = bad_g = 0
    for g in range(f.size):
        small = period(f,g,n-1) is not None
        bad_g += small
        def query(r):
            if small:
                return (0,*r)
            y = dot(f, r, [f.power(g,k) for k in range(n)])
            return (1,g,y,0)
        def answer(q):
            if q[0]:
                bits = unpack(f,q[1],q[2],n)
                assert all(b in (0,1) for b in bits)
                return dot(f,bits,db)
            return dot(f,q[1:],db) if ok_fallback else 0
        vals = {mask:(query(mask),answer(query(mask))) for mask in seeds}
        for mask in seeds:
            marg[vals[mask][0]] += 1
        for i in range(n):
            right = Counter()
            for mask in seeds:
                other = tuple(v^(j==i) for j,v in enumerate(mask))
                left, ans1 = vals[mask]
                right_name, ans2 = vals[other]
                right[right_name] += 1
                output = f.sub(ans1,ans2) if mask[i] else f.sub(ans2,ans1)
                pairs += 1
                fails += (output != db[i])
                assert (output == db[i]) == (not small or ok_fallback)
            assert right == Counter(q for q,val in vals.values())
    assert sum(marg.values()) == f.size*2**n
    if f.e > n:
        assert bad_g * bad_g * f.p**f.e <= n**2 * f.size**2
    print(f'GF({f.size}), N={n}: {bad_g}/{f.size} low-degree g, {fails}/{pairs} failures, all full marginals match')


def all_kinds(d):
    return [(a,b,c) for a in range(d+1) for b in range(d-a+1) for c in range(d-a-b+1)]


def slices():
    m, b = 8, 15
    # Build signed masses on k=r and r+8. Common mean deliberately equals 1.
    # Low-degree moments need not equal the uniform-cube moments.
    weights = []
    for r in range(m):
        hi = Fraction(1-r, m)
        weights.append(((r,1-hi),(r+m,hi)))
    def moment(k, size, j):
        return Fraction(comb(k,j),comb(size,j))
    def lifted(r,a,c,d):
        total = 0
        for s in range(m):
            t = (r-s) % m
            for k, pk in weights[s]:
                for l, pl in weights[t]:
                    h = (k+l-r)//m
                    total += pk*pl*moment(k,b,a)*moment(l,b,c)*moment(h,2*b,d)/m
        return total
    def fd(seq):
        return [v-u for u,v in zip(seq,seq[1:])]
    quals = 0
    p = 101
    for kinds in all_kinds(3):
        row = [lifted(r,*kinds) for r in range(m)]
        drow = row
        for _ in range(1+sum(kinds)):
            drow = fd(drow)
        assert all(v==0 for v in drow)
        for e in range(3):
            D = 6
            c0 = 2*b - (2*b)*m
            vals = [row[r]*(c0-2*r)**e for r in range(D+1)]
            for _ in range(D):
                vals = fd(vals)
            assert vals == [0]
            for x in row:
                assert x.denominator % p
            vmod = [int(row[r].numerator * pow(row[r].denominator,-1,p))*(c0-2*r)**e % p for r in range(D+1)]
            assert sum((-1)**(D-r)*comb(D,r)*vmod[r] for r in range(D+1)) % p == 0
            quals += 1
    D=6
    c0=2*b-(2*b)*m
    normalization = sum((-1)**(D-r)*comb(D,r)*(c0-2*r)**D for r in range(D+1))
    assert normalization == (-2)**D*factorial(D) and normalization % p
    print(f'Global finite differences: {quals} symmetric monomial/exponent tests over Q and F_{p}; D=6 normalization exact')


if __name__ == '__main__':
    for f in [Field(5,1),Field(2,2,7),Field(2,3,11),Field(2,4,19)]:
        native_case(f)
    slices()
