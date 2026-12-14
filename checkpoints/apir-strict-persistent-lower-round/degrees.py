"""Finite tests of the three degree notions and the policy bound."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import product
from math import log2,prod
from random import Random
from guards import rank


def spaces():
    ntests=0
    for p,n in ((2,3),(2,4),(3,2),(3,3),(5,2)):
        points=list(product(range(p),repeat=n))
        for d in range(6):
            exps=[e for e in product(range(d+1),repeat=n) if sum(e)<=d]
            reduced={tuple((j-1)%(p-1)+1 if j else 0 for j in e) for e in exps}
            rows=[[prod(pow(x,j,p) for x,j in zip(a,e))%p for a in points] for e in exps]
            assert rank(rows,p)==len(reduced)==sum(sum(e)<=d for e in points)
            ntests+=1
    print("fixed-field function dimensions",ntests)


def cubic():
    rng=Random(34589)
    ntests=0
    for p in (2,3,5,7):
        m=3
        for _ in range(8):
            X={a:rng.randrange(p) for a in product(range(m),repeat=3)}
            mask=[[rng.randrange(p) for _ in range(m)] for j in range(3)]
            for target in X:
                def local(q):
                    grads=[[sum(x*prod(q[j][a[j]] for j in range(3) if j!=k)
                                for a,x in X.items() if a[k]==h)%p
                            for h in range(m)] for k in range(3)]
                    f=sum(x*y for x,y in zip(q[0],grads[0]))%p
                    assert f==sum(x*prod(q[j][a[j]] for j in range(3)) for a,x in X.items())%p
                    return f,sum(grads[k][target[k]] for k in range(3))
                def shift(t):
                    return [[(x+t*(j==target[k]))%p for j,x in enumerate(m0)] for k,m0 in enumerate(mask)]
                a,b=local(shift(0))
                c,d=local(shift(1))
                assert (b+d-2*(c-a))%p==X[target]
                ntests+=1
    print("trilinear checks without an answer containing f",ntests)


def wrapper():
    m,s=2,3
    K=2**s
    def bitvec(n): return list(product(range(2),repeat=n))
    total=forced=0
    # Top block responses are c times (Aq + sum a_j Z_j).
    # The right can set its auxiliary blocks arbitrarily, uniquely once
    # the top-block coefficients have been chosen.
    for col,row in product(range(m),repeat=2):
        union=set()
        counts=Counter()
        for q,r in product(bitvec(m),bitvec(s)):
            a=[prod(x if j else 1-x for x,j in zip(r,z)) for z in bitvec(s)]
            assert sum(a)==1
            choice=[]
            for c,d in product(bitvec(m),repeat=2):
                if all((c[i]*q[j]+d[i]*(q[j]^(j==col)))%2==int((i,j)==(row,col))
                       for i,j in product(range(m),repeat=2)):
                    aux={(l,i) for l in range(K) for i in range(m) if a[l]*c[i]}
                    choice.append(aux)
            assert choice
            for pair in set.union(*choice):
                counts[pair]+=1
            if all(choice):
                union.add((q,r))
            total+=len(choice)
        assert len(union)==K*(2**m-1)
        assert max(counts.values())<=2**m
        forced+=len(union)
    print("all decompositions, edges with a forced auxiliary component",total,forced)
    for p in (2,3,5):
        for r in product(range(p),repeat=s):
            assert sum(prod(x if j else 1-x for x,j in zip(r,z)) for z in bitvec(s))%p==1
    print("formal partition of unity tested in three fields")


def entropy(hist):
    t=sum(hist.values())
    return sum(v/t*log2(t/v) for v in hist.values())


def experiment():
    # Right first sends h = x3 + Bernoulli(1/4). The returned value changes
    # the next query. Left policy contains only the first three coordinates.
    def dot(x,y):return sum(a*b for a,b in zip(x,y))%2
    views={}
    predict={}
    for i in range(4):
        cond=defaultdict(Counter)
        byX=defaultdict(Counter)
        for x in product(range(2),repeat=4):
            M=x[:3]
            for r,w,z in product(product(range(2),repeat=3),range(2),range(4)):
                h=x[3]^(z==0)
                left,b0,b1=dot(M,r),M[0],M[1]
                y=tuple(t^(j==(i%3))^((h if j==0 else 0))^(w if j==1 else 0)
                        for j,t in enumerate(r))
                val=dot(M,y)
                out=h if i==3 else val^left^(h*b0)^(w*b1)
                T=h,y,val
                byX[x][T,z]+=1
                cond[x,T][r,w,out]+=1
        if i==0:
            views=byX
        else:
            assert views==byX
        prior={}
        for (x,T),hist in cond.items():
            norm={r:Q(z,sum(hist.values())) for r,z in hist.items()}
            assert norm==prior.setdefault((x[:3],T),norm)
        predict[i]=prior
    mt=Counter()
    mtx=Counter()
    wrong=0
    for x,hist in views.items():
        for (T,z),count in hist.items():
            k=(x[:3],T)
            mt[k]+=count
            mtx[k,x]+=count
            for i in range(4):
                wrong+=count*sum(pr for (r,w,out),pr in predict[i][k].items() if out!=x[i])
    e=wrong/(4*sum(mt.values()))
    assert e==Q(1,16)
    info=1+entropy(mt)-entropy(mtx)
    assert abs(info-(1-entropy(Counter({0:3,1:1}))))<1e-8 and info<=2
    print("feedback, prediction error, conditional information, right download",e,round(info,6),2)


if __name__=="__main__":
    spaces()
    cubic()
    wrapper()
    experiment()
