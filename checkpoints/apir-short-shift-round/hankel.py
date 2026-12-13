"""Check the homogeneous rank-one argument in HANKEL.md. No dependencies."""
from itertools import combinations, product
from collections import Counter
from random import Random
from math import comb, log2
from fractions import Fraction


class Field:
    """GF(16) at p=2, GF(p) otherwise."""
    def __init__(self, p):
        self.p = p
        self.q = 16 if p==2 else p
        def mul(u,v):
            if p!=2:
                return u*v%p
            r = 0
            while v:
                if v&1:
                    r ^= u
                v >>= 1
                u <<= 1
                if u>=16:
                    u ^= 19
            return r
        self.mul = [[mul(u,v) for v in range(self.q)] for u in range(self.q)]
        self.inv = [0]+[row.index(1) for row in self.mul[1:]]
        self.add = [[(u^v if p==2 else (u+v)%p) for v in range(self.q)] for u in range(self.q)]
        self.neg = [row.index(0) for row in self.add]

    def pw(self,z,d):
        r = 1
        for _ in range(d):
            r = self.mul[r][z]
        return r

    def rank(self,rows,determinant=False):
        base = {}
        sign = 0
        val = 1
        for row in rows:
            r = list(row)
            for i in range(len(r)):
                a = r[i]
                if not a:
                    continue
                if i not in base:
                    sign ^= sum(k>i for k in base)&1
                    val = self.mul[val][a]
                    base[i] = [self.mul[self.inv[a]][t] for t in r]
                    break
                r = [self.add[t][self.mul[self.neg[a]][v]] for t,v in zip(r,base[i])]
        if not determinant:
            return len(base)
        return 0 if len(rows)!=len(base) else (self.neg[val] if sign else val)

    def det(self,rows):
        return self.rank(rows,True)


def test_moments(p,h,b):
    K = Field(p)
    assert h<K.q
    rng = Random(120207+p)
    subs = list(combinations(range(h),b))
    def H(t):
        return [[K.pw(t,1+i+j) for j in range(b)] for i in range(h)]
    def plus(A,B):
        return [[K.add[x][y] for x,y in zip(a,c)] for a,c in zip(A,B)]
    def minors(A):
        return [K.det([A[i] for i in s]) for s in subs]
    val = 0
    for _ in range(6):
        A = [[rng.randrange(K.q) for j in range(b)] for i in range(h)]
        minus = [[K.neg[y] for y in a] for a in A]
        for z in range(K.q):
            Kz = H(z)
            lhs = minors(plus(minus,Kz))
            base = minors(A)
            # Literal single-column changes, including the sign in (6).
            rhs = [K.neg[x] if b%2 else x for x in base]
            for j in range(b):
                tmp = [x[:] for x in A]
                for i in range(h):
                    tmp[i][j] = Kz[i][j]
                c = minors(tmp)
                rhs = [K.add[x][a if b%2 else K.neg[a]] for x,a in zip(rhs,c)]
            assert lhs==rhs
            val += len(lhs)
    rows = []
    for T in combinations(range(1,h+1),b):
        work = [[rng.randrange(K.q) for j in range(b)] for i in range(h)]
        s = [0]*len(subs)
        for mask in range(1<<b):
            V = work
            for j,z in enumerate(T):
                if mask>>j&1:
                    V = plus(V,H(z))
            neg = (b-mask.bit_count())&1
            s = [K.add[x][K.neg[y] if neg else y] for x,y in zip(s,minors(V))]
        vdet = K.det([[K.pw(z,i) for z in T] for i in range(b)])
        expected = [K.mul[vdet][K.det([[K.pw(z,i+1) for z in T] for i in S])] for S in subs]
        assert s==expected
        rows.append(s)
    assert K.rank(rows)==comb(h,b)
    print("field",K.q,"h,b",h,b,"one-step minors",val,"repeated",len(rows)**2,"rank",len(rows))


def binrank(rows):
    b = {}
    for r in rows:
        while r:
            j = r.bit_length()
            if j not in b:
                b[j] = r
                break
            r ^= b[j]
    return len(b)


def exhaustive_prune():
    """Seven labels. Preserve multiplicities by allowing TWO rows on a label."""
    L=2
    tested=0
    drops=0
    match=0
    nongreedy=0
    # Independent reps giving disjoint label bases, verified by brute force.
    for choices in product((1,2,3),repeat=7):
        data = [set([x]) for x in choices]
        # Alternate between a single edge and extra edges sharing a label.
        for extra in (False,True):
            A = [s.copy() for s in data]
            if extra:
                for i in (0,3,6):
                    A[i].add(1+(choices[(i+1)%7]%3))
            masks = list(range(1<<7))
            ranks = [binrank(v for i,g in enumerate(A) if S>>i&1 for v in g) for S in masks]
            live=127
            loss=0
            stage=[]
            while True:
                d = ranks[live]
                bad = next((S for S in reversed(masks) if S&live==S and
                           (S^live).bit_count()<L*(d-ranks[S])),None)
                if bad is None:
                    break
                loss+=(live^bad).bit_count()
                stage.append((d,ranks[bad]))
                live=bad
                drops+=1
            assert loss<=L*ranks[127]
            goodrows = [i for i in range(7) if live>>i&1]
            d = ranks[live]
            subsets = []
            for items in combinations(goodrows,d):
                if any(binrank(v)==d for v in product(*(A[i] for i in items))):
                    subsets.append(sum(1<<i for i in items))
            good = [(a,b) for a in subsets for b in subsets if not a&b]
            assert good
            if not any(a==subsets[0] for a,b in good):
                nongreedy+=1
            if d>0:
                # Install a Vandermonde specialization on the two bases in GF(2).
                a,b = good[0]
                sep = [x | (x<<2 if b>>i&1 else 0) for i in goodrows for x in A[i]]
                assert binrank(sep)==2*d
                match+=1
            tested+=1
    print("prune instances",tested,"drops",drops,"nonempty",match,"greedy first basis fails",nongreedy)


def dimension(V,b):
    D=comb(V+b-1,b)
    return D,D+comb(V+b-2,b-1)+1


def interactive():
    # Left gets Y, returns X[0] and <Y,X>. Right gets the adaptively
    # changed query and evaluates one dot product.
    def dot(x,y):
        return (x&y).bit_count()&1
    def shear(x,t,y):
        return y^((1-(x&1))*(t&1)*dot(x,y))
    counts = 0
    adaptive = 0
    for n in (3,4):
        for x,t in product(range(1<<n),range(n)):
            images=[]
            for y in range(1<<n):
                w=shear(x,t,y)
                a=w^(1<<t)
                assert shear(x,t,a^(1<<t))==y
                assert (dot(x,y)^dot(x,a)) == (x>>t&1)
                assert (y^((1-(x&1))*(t&1)*dot(x,y)))^a == 1<<t
                images.append(a)
                adaptive+=w!=y
                counts+=1
            assert sorted(images)==list(range(1<<n))
    print("small interactive full grid",counts,"changes",adaptive,"TV 0 0 error 0")
    rng = Random(1138)
    N=120
    h,b=6,3
    Ds = [dimension(v,b) for v in (2,1)]
    cutoff = (h+b)*sum(a for _,a in Ds)
    assert cutoff<N
    assert all((1<<N)*d>=comb(h,b) for d,a in Ds)
    sampled=0
    for _ in range(24):
        x = rng.getrandbits(N)
        for t in range(N):
            for y in [0]+[1<<i for i in range(N)]+[rng.getrandbits(N) for _ in range(3)]:
                w = shear(x,t,y)
                a = w^(1<<t)
                assert (dot(x,y)^dot(x,a)) == (x>>t&1)
                assert shear(x,t,a^(1<<t))==y
                sampled+=1
    print("N",N,"samples",sampled,"D,A",Ds,"threshold",cutoff,
          "required",comb(h,b),"wire L",N,2,"R",N,1,"total",2*N+3)


def private_coins():
    # First server sends mask y and a masked digit, client adaptively contacts R.
    # Two private fair masks and two visible histories. Check the rectangle
    # property with unused random bits and elementary posterior resampling.
    N = 3
    events = {}
    checks=0
    for x in range(1<<N):
        for t in range(N):
            for l,r,c in product(range(1<<(N+1)),range(4),range(4)):
                y = l>>1
                p = (x&y).bit_count()&1
                j = y^(1<<t)
                # Include a control bit from the client and a server coin on R.
                z = (j&x).bit_count()&1
                a = (y,p)
                b = (j,p^(c&1),r&1,z)
                # The control here is blinded independently of Y.
                assert p^z==x>>t&1
                events.setdefault((x,t,a,b),[]).append((l,r,c))
                checks+=1
    for tups in events.values():
        selected = [set(v) for v in zip(*tups)]
        assert set(tups)==set(product(*selected))
    cond = [{},{}]
    for (x,t,a,b),tapes in events.items():
        for i,v in enumerate((a,b)):
            key=(x,v)
            law=Counter(tr[i] for tr in tapes)
            law={j:Fraction(vv,len(tapes)) for j,vv in law.items()}
            assert cond[i].setdefault(key,law)==law
    for x in range(1<<N):
        for i in (0,1):
            arr=[]
            for t in range(N):
                cnt=Counter()
                for (xx,tt,a,b),rows in events.items():
                    if (xx,tt)!=(x,t):
                        continue
                    for row in rows:
                        cnt[((a,b)[i],row[i])]+=1
                arr.append(cnt)
            assert all(z==arr[0] for z in arr)
    print("private tapes executions",checks,"rectangles",len(events),
          "local conditional laws",len(cond[0]),len(cond[1]),"TV 0 0")


def bounds():
    # Integer checks in the few-measurement range of (1).
    count=0
    for n in range(12,401):
        for V in range(1,n//11+1):
            # gamma=1/2 so alpha=1/1024.
            y=1<<(n//V)
            b=V*y//1024
            h=(1<<V)*b
            D,_=dimension(V,b)
            assert b>=2*V
            assert 12*(h+b)*D<=1<<n
            assert log2(D)<=.58*V*b
            count+=1
    print("integer choices verified",count)


if __name__=="__main__":
    for p in (2,11):
        for h,b in ((4,1),(5,2),(6,3),(7,4)):
            test_moments(p,h,b)
    exhaustive_prune()
    interactive()
    private_coins()
    bounds()
