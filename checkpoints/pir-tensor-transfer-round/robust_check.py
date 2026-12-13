"""Tiny exact checks for ROBUST, including the sparse-prior and ordered-moment steps."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from voltage_check import mul, alpha, D
from sympy import Matrix, zeros, Rational, eye, trace

def correction():
    # 8 bits. Include every projection extension in dimension three.
    cnt=0
    for high in D:
        beta=lambda d: (d&3)^(high if d&4 else 0)
        for x in range(256):
            X=lambda d:(x>>d)&1
            w,=[y for y in D if all((mul(beta(d),y)&1)==X(d) for d in (1,2))]
            Y={d:X(d)^(mul(beta(d),w)&1) for d in range(8)}
            assert Y[1]==Y[2]==0
            for c,d,z,g in product(range(8),range(8),D,(1,2,3)):
                b=c^d
                t=z^mul(beta(b),g)
                U=mul(z^mul(beta(c),g),w)^(x&3)
                V=mul(t,w)^(x&3)
                assert (mul(mul(g,g),U^V)&1)^Y[d]==X(d)
                cnt+=1
    print('corrections (8 bits, all nonzero multipliers and projections)',cnt)

def test_hash():
    # Toy collision check in F4, not the asymptotic parameters.
    def val(x,r):
        acc=0
        for j in range(3,-1,-1):
            acc=mul(r,acc)^((x>>j)&1)
        return acc
    roots=[]
    for x in range(1,16):
        zero=sum(val(x,r)==0 for r in D)
        assert zero<=3
        assert sum(mul(s,val(x,r))==0 for r,s in product(D,D))==4+3*zero
        roots.append(zero)
    print('toy collision roots',dict(sorted(Counter(roots).items())))

def gram():
    # p=1, q=4, N=4 with nonuniform target masses, V=1, M_B=2.
    # Tables of site matrices are selected before any coefficients.
    p=[Rational(1,6),Rational(1,3),0,Rational(1,2)]
    lam=max(p)
    R=[eye(2),Matrix([[0,1],[1,0]]),zeros(2),Matrix([[1,0],[0,0]])]
    n=32
    B=[]
    Psum=zeros(n)
    valid=0
    for c in D:
        Pi=zeros(n)
        for d in D:
            b=c^d
            Pi[8*b:8*b+8,8*b:8*b+8]=p[d]*eye(8)
        Psum+=Pi
        group=[]
        for w in D:
            A=zeros(8,n)
            for d,z in product(D,D):
                b=c^d
                j=8*b+2*(z^mul(b,alpha(w)))
                A[2*z:2*z+2,j:j+2]=p[d]*R[d]
            W=A.T*A
            assert (Pi-W).is_positive_semidefinite
            assert (lam*Pi-W**2).is_positive_semidefinite
            group.append(W)
        bar=sum(group,zeros(n))/4
        B.append([W-bar for W in group])
        for H in B[-1]:
            assert (4*lam*Pi-H**2).is_positive_semidefinite
            valid+=1
    assert Psum==eye(n)
    def moment(code,order):
        v=0
        for values in code:
            H=sum((B[c][values[c]] for c in D),zeros(n))
            assert H==H.T
            v+=trace(H**order)
        return v/len(code)
    independent=list(product(D,repeat=4))
    pairwise=[tuple(x^mul(y,c) for c in D) for x,y in product(D,D)]
    assert len(set(pairwise))==16
    for a,b in product(D,D):
        if a!=b: assert len({(row[a],row[b]) for row in pairwise})==16
    print('sparse target, PSD checks',valid,'sum Pi=I dimension',n)
    for order in (2,4):
        m=moment(independent,order)
        t=moment(pairwise,order)
        if order==2: assert m==t
        if order==4: assert m!=t
        print('trace power',order,'independent',m,'pairwise',t)

if __name__=='__main__':
    correction()
    test_hash()
    gram()
