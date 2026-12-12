"""Additional calibration of TIGHT, UNIT and FINITE. SymPy 1.14."""
from collections import Counter
from itertools import combinations,product
from math import prod
import sympy as s


def selectors():
    # Six records, with distinct coprime factors, including 2 and 3.
    m=4; idx=list(combinations(range(m),2)); N=len(idx)
    U=s.Symbol('U')
    def S(length): return s.Poly.from_list([1]*length,gens=U,domain=s.ZZ)
    primes=list(s.primerange(1,14))
    g=[S(l) for l in primes]
    G=prod(g)
    phi=[prod(S(l*pow(l,-1,k)) for l in primes if l!=k) for k in primes]
    eta=[sum(phi[i] for i,I in enumerate(idx) if j in I) for j in range(m)]
    quot=[[(-f+int(j in idx[i])).exquo(g[i]) for j,f in enumerate(eta)]
          for i in range(N)]
    excl=[G.exquo(f) for f in g]
    print('selector integer polynomial degree, exact monic divisions',
          max(f.degree() for f in eta),N*m+N)
    for p in [2,3,5]:
        def evaluate(f,u,z):
            # Both the constant and divided difference via Horner over Fp.
            h=q=0
            for c in f.all_coeffs(): q,h=(z*q+h)%p,(u*h+int(c))%p
            return h,q
        data=[[evaluate(f,u,z) for f in eta] for u,z in product(range(p),repeat=2)]
        all_left=[]; all_right=[]; edges=0;roots=0
        for i in range(N):
            left=Counter(); right=Counter()
            for u,w in product(range(p),repeat=2):
                z=(u+w*int(G.eval(u)))%p
                r=int(g[i].eval(u))%p
                du=data[u*p+z]
                t=[(c+(z-u)*q)%p for c,q in du]
                # At a root of g_i this cannot be computed by division.
                delta=[(int(Q.eval(u))-w*int(excl[i].eval(u))*du[j][1])%p
                       for j,Q in enumerate(quot[i])]
                assert [(r*d+c)%p for d,c in zip(delta,t)]==[int(j in idx[i]) for j in range(m)]
                for x in product(range(p),repeat=m):
                    y=tuple((j+k)%p for j,k in zip(x,delta))
                    left[x]+=1;right[y,z]+=1
                    for h,(j,k) in enumerate(idx):
                        # Apply the response and decoder to the h-th unit column.
                        A=x[j]*x[k]-y[j]*y[k]+delta[j]*y[k]+delta[k]*y[j]
                        B=t[j]*t[k]+r*(delta[j]*t[k]+delta[k]*t[j])+r*r*A
                        assert B%p==int(h==i)
                    edges+=1;roots+=int(r==0)
            all_left.append(left); all_right.append(right)
        assert all(v==all_left[0] for v in all_left)
        assert all(v==all_right[0] for v in all_right)
        print('p, all edges, zero-slope edges, distinct joint right names',
              p,edges,roots,len(all_right[0]))


def puncture():
    for p,m in ((2,3),(3,3),(5,2)):
        out=set()
        for v in product(range(p),repeat=3*m-3):
            b=v[:m-1]; c=v[m-1:2*m-2]; d=v[2*m-2:]
            x=(1+sum(j*k for j,k in zip(b,c)))%p
            t=[(j+x*k)%p for j,k in zip(b,d)]
            out.add((x,*t))
            assert (x-sum(z*(j-x*k) for z,j,k in zip(c,t,d)))%p==1
        assert out==set(product(range(p),repeat=m))-{(0,)*m}
        print('punctured coefficient image p,m,size',p,m,len(out))


def finite():
    x,y=s.symbols('x y')
    B=4
    points=[(j,1+j*k) for j,k in product(range(1,B+1),repeat=2)]
    multi=[(a,b) for a in range(B) for b in range(B-a)]
    V=s.Matrix([[u**a*v**b for a,b in multi] for u,v in points])
    assert V.rank()==len(multi)
    pol=[x**18+y**14,x**18+x**9*y**8+1,y**7+x**4,x**5*y**6+3]
    G=s.Matrix([[f.subs({x:7+u,y:11+v}) for f in pol] for u,v in points])
    assert G.rank()==B
    h=prod(y-x-j for j in range(1,B))
    M=s.Matrix([[h.expand().coeff(x,i).coeff(y,j) for i in range(B)] for j in range(B)])
    assert M.rank()==B and all(h.subs(y,x+j)==0 for j in range(1,B)) and h.subs(y,x)!=0
    print('determining degree/rank, translated high-degree rank, sharp separated rank',
          B-1,V.rank(),G.rank(),M.rank())


if __name__=='__main__':
    assert __debug__
    selectors()
    puncture()
    finite()
