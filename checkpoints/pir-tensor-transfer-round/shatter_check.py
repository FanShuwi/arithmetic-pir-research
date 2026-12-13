"""Check product-vs-actual weights, projections, likelihoods and private uncertainty."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product

def parity(x): return x.bit_count() & 1

def rank(rows):
    span = {0}
    for row in rows:
        span |= {r ^ row for r in span}
    return len(span).bit_length()-1

def answer(rows, x):
    return sum(parity(r & x) << j for j, r in enumerate(rows))

def hide(a):
    # Shared label varied by the database. Its nonzero linear combinations have weight >= 2.
    return a,3,12

def sign(x,y):
    # Completion used on the two orientations is identical.
    if x//2 == y//2:
        return 1-2*((x^y)&1)
    return 1-2*((x+2*y+x*y+x//2)%3==0)

def law(A,B,X):
    table = Counter((answer(A,x),answer(B,x)) for x in X)
    p = Counter(answer(A,x) for x in X)
    q = Counter(answer(B,x) for x in X)
    return table,p,q

def check():
    N = 4
    words = range(1 << N)
    for record in ((),(3,),(3,12)):
        groups = defaultdict(list)
        for x in words:
            groups[answer(record,x)].append(x)
        hist = Counter()
        private = Counter()
        for i in range(N):
            assert sorted(a^(1<<i) for a in words)==list(words)
            for a,X in product(words,groups.values()):
                b = a ^ (1<<i)
                A,B = hide(a),hide(b)
                for x in X:
                    assert sign(answer(A,x),answer(B,x)) == 1-2*((x>>i)&1)
                RA,RB,RAB = (rank(record+rows)-rank(record) for rows in (A,B,A+B))
                t = RA+RB-RAB
                T,p,q = law(A,B,X)
                for (u,v),m in T.items():
                    L=F(m*len(X),p[u]*q[v])
                    pred=F(p[u]*q[v],m*m)
                    assert L==2**t
                    assert pred==2**(RA+RB-2*t)
                    assert pred*L*L==F(len(X)**2,p[u]*q[v])
                    hist[L]+=m
                    private[pred]+=m
                assert sum(F(m*m,p[u]*q[v]) for (u,v),m in T.items())<=min(len(p),len(q))
        assert set(hist)=={1 << (2-len(record))}
        print('linear record',record,'joint/product',dict(hist),'prediction ratio',dict(sorted(private.items())))

def projections():
    # Same simultaneous sampler. Every site has the tests against 4 partners.
    X = range(16)
    P = [law(hide(a),hide(a),X)[1] for a in X]
    def onesite(a,role,d):
        def distance(x,y):
            def atom(u,v):
                return sign(v,u) if role else sign(u,v)
            return sum(F(m,64) for i in range(4)
                for v,m in P[a^(1<<i)].items() if atom(x,v)!=atom(y,v))
        centers=[]
        pi={}
        for x in sorted(P[a]):
            if all(distance(c,x)>d for c in centers):
                centers.append(x)
            pi[x]=next(c for c in centers if distance(c,x)<=d)
        return pi
    def proj(A,cl):
        return {x:{u:F(m,sum(A[z] for z in A if cl[z]==cl[x]))
            for u,m in A.items() if cl[u]==cl[x]} for x in A}
    for j in range(5):
        d=F(1,2**j)
        pi=[[onesite(a,k,d) for a in X] for k in range(2)]
        projmat=[[proj(P[a],pi[k][a]) for a in X] for k in range(2)]
        joint,prod,discard=F(0),F(0),F(0)
        rows=[F(0),F(0)]
        for a,i in product(X,range(4)):
            b=a^(1<<i)
            T,p,q=law(hide(a),hide(b),X)
            A,B=projmat[0][a],projmat[1][b]
            for x,y in product(p,q):
                def left(u,v): return sum(w*sign(r,v) for r,w in A[u].items())
                def right(u,v): return sum(w*sign(u,r) for r,w in B[v].items())
                approx=sum(w*left(x,v) for v,w in B[y].items())
                assert approx==sum(w*right(u,y) for u,w in A[x].items())
                d1=F(T[x,y],16*64)
                d2=F(p[x]*q[y],256*64)
                err=abs(sign(x,y)-approx)
                prod+=err*d2
                joint+=err*d1
                for k,fn in enumerate((left,right)):
                    rows[k]+=(sign(x,y)-fn(x,y))**2*d2
                if d1>2*d2: discard+=d1
        assert max(rows)<=4*d and prod<=8*d and joint<=2*prod+2*discard
        assert joint<=4*prod # unconditional likelihood=4
        costs=tuple(sum(len(set(s.values())) for s in row) for row in pi)
        print('radius',d,'sum sites clusters',costs,'projected squared errors',*rows,
              'mean absolute product/real',prod,joint)

if __name__=='__main__':
    check()
    projections()
