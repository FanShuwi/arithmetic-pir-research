"""Power-list PIR on a multiplicative subgroup with additive queries."""
from itertools import combinations


def pascal(h):
    col = 1
    while h:
        col |= col << (h & -h)
        h ^= h & -h
    return col


class Test:
    def __init__(self, m):
        self.m = m
        d = 1
        while pow(2,d,m) != 1:
            d += 1
        n = 1 << d
        self.d, self.n = d,n
        self.z = [pascal(h) for h in range(n)]
        self.fibers = [[h for h in range(n) if h % m == u] for u in range(m)]
        self.allowed = [sum(1 << h for h in group) for group in self.fibers]

    def lift(self,L,R,t):
        # Solve P(Z)+Q(Z+1)=1 with the prescribed residue tests.
        m = self.m
        free = 0
        for u in L:
            free |= self.allowed[(t-u)%m]
        if free & 1:
            return 1,0
        piv = {}
        for u in R:
            for h in self.fibers[(t-u)%m]:
                v,z = self.z[h] & ~free, 1 << h
                while v:
                    i = v.bit_length()-1
                    if not i:
                        p = 1
                        for j in range(self.n):
                            if z>>j&1:
                                p ^= self.z[j]
                        assert not (p & ~free)
                        return p,z
                    if i not in piv:
                        piv[i] = v,z
                        break
                    v0,z0 = piv[i]
                    v,z = v^v0,z^z0
        return None

    def all(self,L,R):
        return all(self.lift(L,R,t) for t in range(self.m) if t not in L and t not in R)

    def minimal(self,table):
        m = self.m
        def first(A):
            return not any(tuple(sorted(((u-a)<<i)%m for u in A)) < A
                           for a in A for i in range(self.d))
        assert self.all(table,table)
        total = 2*len(table)-1
        for j in range(1,total//2+1):
            tested = 0
            for a in combinations(range(1,m),j-1):
                L = (0,) + a
                if not first(L):
                    continue
                for R in combinations(range(m),total-j):
                    tested += 1
                    assert not self.all(L,R)
            print('excluded lengths', j,total-j,'representative tests',tested)
        print('minimum total',total+1,'achieved by',table,'on both sides')

    def example(self,table,mod):
        n,m = self.n,self.m
        def mul(a,b):
            c = 0
            while b:
                if b & 1:
                    c ^= a
                b >>= 1
                a <<= 1
                if a & n:
                    a ^= mod
            return c
        def power(a,j):
            c = 1
            for _ in range(j):
                c = mul(c,a)
            return c
        assert all(power(i,n-1)==1 for i in range(1,n))
        g = next(i for i in range(1,n) if power(i,m)==1 and
                 len({power(i,j) for j in range(m)})==m)
        X = [power(g,i) for i in range(m)]
        db = [(13*i*i+43*i+7)%n for i in range(m)]
        def xor(vec):
            v = 0
            for x in vec:
                v ^= x
            return v
        spec = [xor(mul(db[i],power(x,(-t)%m)) for i,x in enumerate(X))
                for t in range(m)]
        plans = [[],[]]
        for t in range(m):
            p,q = self.lift(table,table,t)
            print(t, 'P,Q exponent bitsets',hex(p),hex(q))
            for b,v in enumerate((p,q)):
                for h in range(n):
                    if v>>h & 1:
                        u = (t-h)%m
                        assert u in table
                        plans[b].append((u,h,spec[t]))
        def serve(b,y):
            out = dict.fromkeys(table,0)
            for u,h,c in plans[b]:
                out[u] ^= mul(c,power(y,h))
            return tuple(out.values())
        def decode(ans,x):
            return xor(mul(a,power(x,u)) for a,u in zip(ans,table))
        L,R = [[serve(b,y) for y in range(n)] for b in (0,1)]
        for i,x in enumerate(X):
            for y in range(n):
                a,b = L[y],R[y^x]
                assert decode(a,x)^decode(b,x) == db[i]
        print('field modulus',hex(mod),'generator',g,'targets*masks',m*n)
        print('last queries',y,y^x,'answers',a,b,'contractions',decode(a,x),decode(b,x),'record',db[i])
        words = 2+2*len(table)
        print('word width',self.d,'words',words,'bits',self.d*words)


if __name__ == '__main__':
    for m,table,mod in [(17,(0,1,3),0x11b),(21,(0,1,3,15),0x43)]:
        test = Test(m)
        print('m,d',m,test.d)
        test.minimal(table)
        test.example(table,mod)
