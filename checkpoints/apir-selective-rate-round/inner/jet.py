"""Exact nonconstant jets, carries, virtual evaluation and a second pass."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod, lcm


def signs(x,s):
    return [(-1)**((x>>j)&1) for j in range(s)]


def verify_carry():
    # A toy of Section 2. Two length-3 blocks, R=5, d0=0, k=2, s=12.
    # Local subset sums of weights 1,2,4 on each block.
    R,D,b=5,4,3
    B0=2*b
    sizes=[sum(x%R==r for x in range(8)) for r in range(R)]
    modulus=1+(1<<100)*factorial(12)*prod(sizes)
    weights=[]
    for x,y in product(range(8),repeat=2):
        r=(x+y)%R
        h=(x+y-r)//R
        num=(-1)**(D-r)*comb(D,r)
        den=(-2)**D*factorial(D)*R*sizes[x%R]*sizes[y%R]*comb(B0,h)
        wt=num*pow(den,-1,modulus)%modulus
        for z in range(1<<B0):
            if z.bit_count()==h:
                a=x+(y<<3)+(z<<6)
                phase=sum(i*j for i,j in zip(signs(a,12),[1,2,4]*2+[-R]*B0))
                assert phase==14-6*R-2*r
                weights.append((a,phase,wt))
    assert sum(z**D*w for a,z,w in weights)%modulus==1
    for test in [0]+[1<<j for j in range(12)]:
        for e in range(3):
            assert sum((-1)**((a&test).bit_count())*z**e*w
                       for a,z,w in weights)%modulus==0
    print("carry mass: normalization and 39 moments on",len(weights),"weighted cube points")


def solve(rows,rhs):
    a=[list(map(F,r+[v])) for r,v in zip(rows,rhs)]
    C=len(rows[0])
    piv=[]
    for j in range(C):
        p=len(piv)
        at=next((k for k in range(p,len(a)) if a[k][j]),None)
        if at is None:
            continue
        a[at],a[p]=a[p],a[at]
        a[p]=[v/a[p][j] for v in a[p]]
        for k in range(len(a)):
            if k!=p and a[k][j]:
                a[k]=[v-a[k][j]*x for x,v in zip(a[p],a[k])]
        piv.append(j)
    w=[F(0)]*C
    for j,k in enumerate(piv):
        w[k]=a[j][-1]
    assert all(sum(v*x for v,x in zip(r,w))==b for r,b in zip(rows,rhs))
    return w


def moment(s,l,D=4):
    z=[(1<<s)-1-2*x for x in range(1<<s)]
    rows=[[c**D for c in z]]
    for e in range(D-l):
        for test in range(1<<s):
            if test.bit_count()<=l:
                rows.append([c**e*(-1)**((x&test).bit_count()) for x,c in enumerate(z)])
    return z,solve(rows,[1]+[0]*(len(rows)-1))


def lift_setup(s,h,kind):
    P=s*h
    w=(2*P).bit_length()
    M=1<<w
    beta=[(a*a+5*a+kind)%M for a in range(P)]
    beta[0],beta[1]=M-1,0
    ban=set(beta)|{(a+1)%M for a in beta}
    cut=next(i for i in range(2*P+1) if i not in ban)
    return w,M,beta,cut


def raw_bits(p):
    w,M,beta,c=p
    return [b for x in beta for b in [*((x>>i)&1 for i in range(w)),int(x<c)]]


def mkpad(p,s,X,eta):
    w,M,beta,c=p
    h=len(X)
    assert len(beta)==s*h
    return [(b+signs(eta,s)[i//h]*X[i%h])%M for i,b in enumerate(beta)]


def form(s,h,xs,tau):
    return [sum(z*(1<<j)*xs[j*h+k] for j,z in enumerate(signs(tau,s)))
            for k in range(h)]


def fwht(xs,mod):
    xs=xs[:]
    m=1
    while m<len(xs):
        for a in range(0,len(xs),2*m):
            for k in range(a,a+m):
                x,y=xs[k],xs[k+m]
                xs[k],xs[k+m]=(x+y)%mod,(x-y)%mod
        m*=2
    return [x*pow(len(xs),-1,mod)%mod for x in xs]


def flat(z,y):
    x,t=y
    return 3*z*(x*x*t+x*t*t)-2*(x**3*t+x*t**3)-z*z*x*t


def stage():
    # Smaller moment systems for the two actual passes. The moment identities
    # are checked over Q. New modulus is odd and inverts all denominators.
    z,ws=moment(5,1)
    z2,_=moment(3,0)
    ws2=[moment(3,0,D)[1] for D in range(5)]
    mod=1+(1<<82)*factorial(5)*lcm(*(v.denominator for v in ws+sum(ws2,[])))
    def reduce(v):
        return v.numerator*pow(v.denominator,-1,mod)%mod
    mu=[(k,reduce(w)) for k,w in enumerate(ws) if w]
    mu2=[(k,tuple(reduce(mass[k]) for mass in ws2)) for k in range(8)
         if any(mass[k] for mass in ws2)]
    # Dual functionals extracting degree f from H(theta X) at theta=0,...,4.
    scale=[[k**i for k in range(5)] for i in range(5)]
    coeff=[[reduce(x) for x in solve(scale,[int(i==f) for i in range(5)])]
           for f in range(5)]
    p=lift_setup(5,2,7)
    w,M,beta,cut=p
    def translated(ep,ys,c):
        Y=[a+M*(a<c) for a in ys]
        return (-1)**ep.bit_count()*sum(weight*flat(z[g],form(5,2,Y,ep^g))
                                        for g,weight in mu)%mod
    def H(C):
        # This has degree at MOST four, mixing degrees in the old and fresh
        # formal labels. Its inputs can also be NON-BOOLEAN.
        zs=C[2:]
        pad=[sum(zs[j*(w+1)+i]*(1<<i) for i in range(w+1))
             for j in range(len(beta))]
        V=[form(5,2,pad,tau) for tau in range(32)]
        vals=[]
        for xi in range(32):
            val=0
            for g,weight in mu:
                y=[(z[g]*C[j]+V[xi^g][j])%mod for j in range(2)]
                val+=weight*flat(z[g],y)
            vals.append((-1)**xi.bit_count()*val%mod)
        return fwht(vals,mod)
    checked=0
    wrong=0
    virtual_bad=0
    paths=0
    for x in product(range(2),repeat=2):
        C=list(x)+raw_bits(p)
        h=H(C)
        assert h[31]==prod(x)
        assert not any(h[j] for j in range(31) if j.bit_count()==4)
        for ep in range(32):
            ys=mkpad(p,5,x,ep)
            true=(-1)**ep.bit_count()*prod(x)
            tail=sum(h[j]*(-1)**((j&ep).bit_count()) for j in range(31))
            assert (translated(ep,ys,cut)-tail-true)%mod==0
            wrong+=(translated(ep,ys,0)-tail-true)%mod!=0
            checked+=1
        if x!=(1,1):
            continue
        label=len(C)
        p2=lift_setup(3,label,91)
        w2,M2,raw2,cut2=p2
        raw2=[a+M2*(a<cut2) for a in raw2]
        for ep in range(8):
            public=mkpad(p2,3,C,ep)
            public=[a+M2*(a<cut2) for a in public]
            for g,_ in mu2:
                actual=form(3,label,public,g^ep)
                virtual=[z2[g]*b+c for b,c in zip(C,form(3,label,raw2,g^ep))]
                assert actual==virtual
                paths+=1
        # Evaluate all children H_J of degree at most four on the virtual substitutions.
        # Check correlations on the top second-stage coefficient and compare
        # to an incorrect implementation that Booleanizes a virtual input.
        final=[0]*32
        wrong_final=[0]*32
        all_degree_four=[0]*32
        for ep in range(8):
            public=mkpad(p2,3,C,ep)
            public=[a+M2*(a<cut2) for a in public]
            for g,weight in mu2:
                actual=form(3,label,public,g^ep)
                def scaled(vec):
                    return [H([t*u for u in vec]) for t in range(5)]
                good=scaled(actual)
                bad=scaled([u&1 for u in actual])
                for j in range(32):
                    for k in range(5):
                        multiplier=sum(weight[f]*coeff[f][k] for f in range(5))
                        final[j]+=multiplier*good[k][j]
                        wrong_final[j]+=multiplier*bad[k][j]
                    all_degree_four[j]+=weight[4]*good[1][j]
        survivors=[j for j in range(32) if j.bit_count()==3]
        assert any(h[j] for j in survivors)
        for j in survivors:
            assert (final[j]-8*h[j])%mod==0
            virtual_bad+=(wrong_final[j]-8*h[j])%mod!=0
    degree_bad=sum((all_degree_four[j]-8*h[j])%mod!=0 for j in survivors)
    assert wrong and virtual_bad and degree_bad
    print("two signed tables, supports",len(mu),len(mu2),"modulus bits",mod.bit_length())
    print("first pass identities",checked,"wrong cut fails",wrong)
    print("second pass virtual substitutions",paths,"three-bit children",len(survivors),
          "virtual low-bit substitution fails",virtual_bad,
          "treating all terms as degree 4 fails",degree_bad)


if __name__=="__main__":
    verify_carry()
    stage()
