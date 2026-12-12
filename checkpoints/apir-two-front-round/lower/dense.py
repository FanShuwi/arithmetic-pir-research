"""A dense but punctured-plane-incomplete shift sampler, DENSE.md."""
from itertools import combinations,product
from math import comb
from collections import Counter
import sympy as sp

m=12
idx=list(combinations(range(m),2))
N=len(idx)
data=[I for I in idx if min(I)>=5][:10]
powers=[(j,u,v) for j,(U,V) in enumerate(((2,1),(0,3)))
        for u in range(U+1) for v in range(V+1)]
assert len(powers)==len(data)==10
coefs={(0,2,0):-3,(0,2,1):-2,(1,0,0):1,(1,0,2):-3,(1,0,3):-2}
pivot=(1,0,0)


def translate(y):
    # expansion of auxiliary polynomials at y-(s,t) as rows on record variables
    return {k:[(-1)**(u+v)*comb(h,u)*comb(l,v)*y[0]**(h-u)*y[1]**(l-v)
               if a==j and h>=u and l>=v else 0
               for (a,h,l) in powers] for k in powers for j,u,v in [k]}


def aux(y):
    A=translate(y)
    return {k:[v-coefs.get(k,0)*w for v,w in zip(z,A[pivot])] for k,z in A.items()}


def ranks():
    y=[[1]*(m),list(range(1,m+1))]
    q=(2,7)
    def embed(row):return [row[data.index(I)] if I in data else 0 for I in idx]
    V=[]
    U=[]
    for j,x in enumerate(y):
        f=[x[a]*x[b] for a,b in idx]
        V.append(f)
        V.extend([[x[a]*(h==b)+x[b]*(h==a) for a,b in idx] for h in range(m)])
        U.append([a+b for a,b in zip(f,embed(translate(q)[j,0,0]))])
    V.extend([embed(v) for k,v in aux(q).items() if k!=pivot])
    r=tuple(sp.Matrix(L).rank() for L in (U,V,U+V,V+[U[0]],V+[U[1]]))
    assert r==(2,2*m+8,2*m+9,2*m+8,2*m+9)
    print('N, ranks U V U+V V+u1 V+u2 at common pair',N,r)
    E=[int(I==(0,1)) for I in idx]
    L=embed(translate(q)[pivot])
    sizes=[]
    for t in (-1,1):
        A=[t*t*x+(1-3*t**2-2*t**3)*z for x,z in zip(E,L)]
        sizes.append((sp.Matrix(V+[A]).rank(),sp.Matrix(V+[A,E]).rank()))
    assert sizes==[(33,33),(33,34)]
    print('fixed generic-rank right point, ranks at s=0, t=-1 (honest), t=1 (missed)',sizes)


def check():
    s,w=sp.symbols('s w')
    t=s*w-1
    assert sp.expand(s**2*w**2*(1-2*t)+t**2*(3+2*t))==1
    assert sp.expand(w**2*(1-2*t)*(-s**2*(3+2*t))+(3+2*t)*(1-3*t**2-2*t**3))==0
    for p in (2,3,5):
        slopes=Counter((s,(s*w-1)%p) for s,w in product(range(p),repeat=2))
        assert set(slopes)==set(product(range(1,p),range(p)))|{(0,p-1)}
        # Exact checks on the two suffix coordinates and all auxiliary data.
        # x_i f part below uses only the queried pair of coordinates.
        n=0
        for y in product(range(p),repeat=2):
            R=aux(y)
            for s,w in product(range(p),repeat=2):
                t=(s*w-1)%p
                x=(y[0]-s,y[1]-t)
                values=[]
                for j in range(2):
                    L=[x[0]**h*x[1]**l if a==j else 0 for a,h,l in powers]
                    values.append([u-sum(s**h*t**l*R[a,h,l][i] for a,h,l in powers if a==j)
                                   for i,u in enumerate(L)])
                assert all((w**2*(1-2*t)*u+(3+2*t)*v)%p==0 for u,v in zip(*values))
                n+=len(powers)
        for a,b,ia,ib,c in product(range(p),range(p),range(2),range(2),range(p)):
            assert ((a-c*ia)*(b-c*ib)-a*b+c*(ia*b+ib*a)-c*c*ia*ib)%p==0
        # Project the complete mask onto all four translated incidence
        # coordinates and both suffixes. Other entries copy unchanged.
        # Test the bijection by base-p ordinal inversion, no random spot checks.
        counts=Counter()
        for s,t in slopes:
            step=(s,s,t,t,s,t)
            for x in product(range(p),repeat=6):
                y=tuple((xi+d)%p for xi,d in zip(x,step))
                assert x==tuple((yi-d)%p for yi,d in zip(y,step))
                counts[y]+=slopes[s,t]
        assert set(counts.values())=={p**2} and len(counts)==p**6
        print('p, slopes hit, nonzero missed, aux coefficient checks, active right names',
              p,len(slopes),p-1,n,len(counts))
    assert (0,0) not in slopes and (0,1) not in slopes  # p=5


if __name__=='__main__':
    assert __debug__
    ranks()
    check()
