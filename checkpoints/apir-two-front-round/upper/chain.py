"""Small complete logical chains with one actual elimination and one terminal pass.
q=2 over F27 and q=3 over F4. The early pass uses d=0 with hand-sized R and
exhaustive marginal equations. This is a correctness check, not a parameter claim.
"""
from itertools import product
from collections import Counter
from functools import lru_cache
from math import prod
from check import K
from resolvent import Series
from words import words


def run(q):
    if q==2:
        n=3; p=3; alphabet=(0,1,2); root=(1,2)
        f=K(3,[1,2,0]); weights=words(2,3,0)
        # Only prime coefficients in the early pass.
        def mul(x,y):return x*y%3
        def add(*x):return sum(x)%3
        def coords(x):return (x,)
    else:
        n=2; p=2; alphabet=range(4); root=(1,2,3)
        f=K(2,[1,1]); weights={(1,1):1}
        mul=f.mul; add=f.add
        def coords(x):return f.digits(x)
    f.verify()
    def times(x):
        r=1
        for a in x:r=mul(r,a)
        return r
    def char(T,u):return root[sum(a*b for a,b in zip(T,u))%q]
    def support(T):return tuple(j for j,k in enumerate(T) if k)
    def probe(T):
        if q==2:return ((1,0,0),(0,1,0))
        return ((T[0],-T[1]%3),)
    def labels(j,c):return 1+q*j+c
    def new(W,g,b):
        return n*q+1+(G.index(W)*n*q+g)*2+b
    def expand_mask(W,g):
        return [(new(W,g,b),x) for b,x in enumerate((1,2))]
    G=list(product(range(q),repeat=n))
    X={v:(i*i+f.p+3*i+1)%f.size for i,v in enumerate(G)}
    assert any(c>=p for c in X.values())
    @lru_cache(None)
    def read(T,h):
        # Apply projection *before* multiplying by opaque database values.
        unit=pow(len(G),-1,p)
        return f.add(*(f.mul(X[z],unit*coords(mul(h,root[-sum(a*b for a,b in zip(T,z))%q]))[0]%p)
                       for z in G))
    m=n-1
    assignments=[tuple(product(range(q),repeat=h)) for h in range(m+1)]
    nodes=[tuple(f.pack(((j>>b)&1 for b in range(h))) if q==2
                 else j for j in range(len(assignments[h]))) for h in range(m+1)]
    series=[Series(f,z) for z in nodes]
    @lru_cache(None)
    def table(T,h,E):
        S=support(E)
        return tuple(read(T,mul(h,root[sum(E[b]*v for b,v in zip(S,c))%q]))
                     for c in assignments[len(S)])
    # Recipes are fixed BEFORE any seed. Sum identical formal terms.
    recipes={}; first=[]
    for T in G:
        A=support(T)
        for c in product(range(q),repeat=len(A)):
            old=tuple(labels(j,v) for j,v in zip(A,c))
            h=root[sum(T[j]*v for j,v in zip(A,c))%q]
            if len(A)<n:
                recipes[T,T,old]=h
                continue
            W=probe(T)
            for word,coef in weights.items():
                names=[(W[b-1],g) for b,g in zip(word,old)]
                first.append((T,mul(h,coef%p),names))
                for Q in product(*([((0,)*n,g,1),*((W0,k,b) for k,b in expand_mask(W0,g))]
                                     for W0,g in names)):
                    E=tuple((T[j]+sum(v[j] for v,_,_ in Q))%q for j in range(n))
                    if E==T:continue
                    assert len(support(E))<=m
                    names2=tuple(k for _,k,_ in Q)
                    C=times([h,(-coef)%p]+[b for _,_,b in Q])
                    key=T,E,names2
                    recipes[key]=add(recipes.get(key,0),C)
    recipe=[(support(E),w,table(T,h,E)) for (T,E,w),h in recipes.items() if h]
    SS=sorted(set(S for S,_,_ in recipe))
    keys=sorted(set((S,g) for S,w,_ in recipe for g in w))
    keys0=sorted(set(ij for _,_,term in first for ij in term))
    assert any(len(w)==n for S,w,_ in recipe)
    def raw_answer(bits,beta):
        # The right sees raw bits and pads, no u.
        r={S:[0]*n for S in SS}
        for S,w,F in recipe:
            if not w:continue
            y=series[len(S)].right([bits[g] for g in w],[beta[S,g] for g in w],F)
            for j,v in enumerate(y):r[S][j]=f.add(r[S][j],v)
        return r
    def prefix_answer(u,y,Y):
        # The left sees public word, translated early letters and translated
        # tables. No bits of the right raw history are passed here.
        z=0
        for T,c,term in first:
            coeff=times([c,char(T,u)]+[mul(char(W,u),y[W,g]) for W,g in term])
            z=f.add(z,read(T,coeff))
        for S,w,F in recipe:
            j=assignments[len(S)].index(tuple(u[b] for b in S))
            val=series[len(S)].left(j,[Y[S,g] for g in w],F) if w else F[j]
            z=f.add(z,val)
        return z
    count=0; nz=0
    for trial,alpha in enumerate(G):
        bits={labels(j,c):int(x==c) for j,x in enumerate(alpha) for c in range(q)}
        pad={(W,g):alphabet[(l*l+5*l+trial+l//3)%len(alphabet)]
             for l,(W,g) in enumerate(keys0)}
        for (W,g),h in pad.items():
            for name,b in expand_mask(W,g):bits[name]=int(h>>int(b==2)&1)
        beta={(S,g):tuple((trial+a+l*l+3*a*l+l//7)%p for a in range(q**len(S)))
              for l,(S,g) in enumerate(keys)}
        R=raw_answer(bits,beta)
        nz+=sum(any(v) for v in R.values())
        for target in G:
            u=tuple((t-x)%q for t,x in zip(target,alpha))
            def j(S):return assignments[len(S)].index(tuple(u[b] for b in S))
            y={(W,g):add(v,mul(char(W,tuple(-x for x in u)),bits[g]))
               for (W,g),v in pad.items()}
            Y={(S,g):tuple((b+int(k==j(S))*bits[g])%p for k,b in enumerate(row))
               for (S,g),row in beta.items()}
            L=prefix_answer(u,y,Y)
            right=f.add(*(series[len(S)].eval(r,nodes[len(S)][j(S)]) for S,r in R.items()))
            assert f.add(L,f.neg(right))==X[target]
            count+=1
    print("q, native size, database size, early terms, terminal terms, sets, nonzero lists, true pairs",
          q,f.size,len(G),len(first),len(recipe),len(SS),nz,count)
    assert nz


if __name__=='__main__':
    assert __debug__
    run(2)
    run(3)
