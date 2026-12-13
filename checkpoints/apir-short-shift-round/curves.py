"""Exact checks of inverse decoding, coordinate separation and safe exponents."""
from itertools import product,combinations_with_replacement
from collections import Counter
from fractions import Fraction
from functools import reduce
from operator import xor
from random import Random


def field(n,mod):
    q = 1<<n
    def mul(x,y):
        a=0
        while y:
            if y&1:
                a ^= x
            x <<= 1
            if x>=q:
                x ^= mod
            y >>= 1
        return a
    def power(x,k):
        y=1
        while k:
            if k&1:
                y=mul(x,y)
            x=mul(x,x)
            k>>=1
        return y
    # Rabin irreducibility test by successive gcd, N <= 2^64 in these checks.
    def rem(x,y):
        while x and x.bit_length()>=y.bit_length():
            x ^= y << (x.bit_length()-y.bit_length())
        return x
    z=2
    for i in range(1,n+1):
        z = mul(z,z)
        if 2*i<=n:
            a,b = mod,z^2
            while b:
                a,b=b,rem(a,b)
            assert a==1
    assert z==2
    return mul,power


def dense_case():
    # Three-bit words in GF8. Both scalar answers use a nonlinear common offset.
    n=3
    N=1<<n
    mul,pw=field(n,11)
    def p(i,z):
        v=pw(z,1<<i)
        return mul(v,v)^v^1
    def reply(i,Y,X):
        return reduce(xor,(mul(p(i,z),X[z]) for z in range(N) if Y>>z&1),mul(X[0],X[1]))
    C=1<<N
    samples=0
    for i in range(n):
        w=[p(i,x) for x in range(N)]
        assert all(w)
        for X in [[x>>k&1 for k in range(N)] for x in range(C)] + [[7,6,1,5,0,4,2,3]]:
            table = [reply(i,Y,X) for Y in range(C)]
            for t in range(N):
                inv=pw(w[t],N-2)
                for Y in range(C):
                    a,b=table[Y],table[Y^(1<<t)]
                    assert mul(inv,a)^mul(inv,b)==X[t]
                    samples+=1
                    if i==1 and Y==157 and t==3 and X[0]==7:
                        print("GF8",X,"target",t,"exponent",1<<i,"masks",Y,Y^(1<<t),
                              "answers",a,b,"inv",inv,"parts",mul(inv,a),mul(inv,b))
    print("nonlinear tests",samples,"nominal TV=0,0 error=0 raw",2*(N+2)+2*n,
          "native",2*((N+2+n-1)//n)+2)
    # Faulty version. Extra four-bit field reveals t on rare disjoint events.
    marg = [[Counter() for _ in range(N)] for i in range(2)]
    bad = [0]*N
    for t,i,Y,c in product(range(N),range(n),range(C),range(32)):
        marg[0][t][(i,Y,t+1 if c in (1,2) else 0)] += 1
        marg[1][t][(i,Y^(1<<t),t+1 if c==3 else 0)] += 1
        bad[t]+=int(c==0)
    den = n*C*32
    tvs = []
    for side in marg:
        tvs.append(max(Fraction(sum((a-b).values()),den) for a in side for b in side))
    assert tvs==[Fraction(1,16),Fraction(1,32)]
    assert all(Fraction(x,den)==Fraction(1,32) for x in bad)
    print("fault TV",*tvs,"error",Fraction(bad[0],den),
          "raw",2*(N+2+4)+2*n,"native",2*((N+2+4+n-1)//n)+2)


def rank(rows,mul,pw,q):
    piv={}
    for a in rows:
        for i in range(len(a)):
            v=a[i]
            if not v:
                continue
            if i in piv:
                a=[u^mul(v,w) for u,w in zip(a,piv[i])]
                continue
            z=pw(v,q-2)
            piv[i]=[mul(z,x) for x in a]
            break
    return len(piv)


def separated():
    n=12
    mul,pw = field(n,(1<<n)^0x53)
    q=1<<n
    h=5
    def d(x):
        return [pw(x,8<<j) for j in range(h)]
    def poly(U):
        # P_U(t) = d(U) + c/(1+t)
        return [(v^(j+1),v) for j,v in enumerate(d(U))]
    checks=0
    def ev(P,t):
        inv=pw(1^t,q-2)
        return [mul(a^mul(t,b),inv) for a,b in P]
    for t in range(q):
        if t==1:
            continue
        for U in (0,1,3,12,21,29,431):
            assert [a^b for a,b in zip(ev(poly(U),t),ev(poly(U^t),t))]==d(t)
            checks+=1
    def prod(A,B):
        R={}
        for (i,j),c in A.items():
            for (k,l),v in B.items():
                p=i+k,j+l
                R[p]=R.get(p,0)^mul(c,v)
        return {t:v for t,v in R.items() if v}
    cases=0
    terms=0
    for U in (0,21,431):
        A=poly(U)
        polynomials=[]
        for j,(a,b) in enumerate(A):
            polynomials.append({(0,0):a,(1,0):b,(0,8<<j):1,(1,8<<j):1})
        polynomials.append({(0,0):1,(1,0):1})
        for seq in combinations_with_replacement(range(h+1),h):
            v={(0,0):1}
            for i in seq:
                v=prod(v,polynomials[i])
            assert len({i+j for i,j in v})==len(v)
            assert all(i<=h and not i&j and i+j<q/5 for i,j in v)
            terms+=len(v)
            cases+=1
    # At T=0 the restrictions of the 32 multilinear monomials have full rank.
    # Use more than enough independent evaluation points.
    rows=[]
    for U in range(1<<h):
        values=[1]
        for v in ev(poly(U),0):
            values += [mul(z,v) for z in values]
        rows.append(values)
    r=rank(rows,mul,pw,q)
    assert r==1<<h
    assert 8*h*(1<<(h-1))+h<((q-1)/4)
    print("curve GF4096 checks",checks,"one pole error 1/4096",
          "cleared monomials",cases,"terms",terms,"cube rank",r)


def safe_projection():
    # Verify a smaller cancellation example directly over the field.
    n=64
    mul,pw=field(n,(1<<n)^0x1b)
    I={6,7,8,9,33,34,35,36}
    unsafe=[i for i in range(n) if i+5>60 or any(i<=j<i+5 for j in I)]
    # The polynomial basis theta^j, j=0,...,63. Use trace-dual bits.
    theta=2
    conjug=[pw(theta,1<<i) for i in range(n)]
    C=[1]
    for i in unsafe:
        C=[a^b for a,b in zip([mul(v,conjug[i]) for v in C]+[0],[0]+C)]
    assert len(C)+2<=32
    def evaluate(A,t):
        v=0
        for c in reversed(A):
            v=mul(v,t)^c
        return v
    vals=[evaluate(C,v) for v in conjug]
    assert [i for i,v in enumerate(vals) if not v]==unsafe
    rng=Random(7623)
    checks=0
    for _ in range(10):
        T=rng.getrandbits(n)
        conjT=[pw(T,1<<i) for i in range(n)]
        bits=[]
        for j in range(64):
            v=reduce(xor,(mul(pw(z,j),x) for x,z in zip(conjT,conjug)),0)
            assert v in (0,1)
            bits.append(v)
        for j in (0,1,2,32,33,34):
            u=reduce(xor,(a for k,a in enumerate(C) if bits[j+k]),0)
            v=reduce(xor,(mul(mul(pw(z,j),y),x) for x,z,y in zip(conjT,conjug,vals) if y),0)
            assert u==v
            checks+=1
    print("trace combinations GF(2^64)",checks,"unsafe",unsafe,"safe",n-len(unsafe))
    # Evaluate (8)-(9) literally for two large blocks.
    n=512
    u=n*n//4
    m=k=1
    r=0
    B=u*k
    b_P=(m*u*B).bit_length()
    b_d=(u*2).bit_length()
    b_0=(4*(n+1)**2-1).bit_length()+1
    F=2*m*(b_P+b_d)+b_0+b_d
    h=(n//2-F-1)**2
    assert n>(2*m+1)*(b_P+b_0+1)
    assert n//2>F+1
    lower=h-r-((h*B+1).bit_length()-1)
    assert lower>12000
    print("512-bit label u",u,"widths",b_P,b_d,b_0,"F",F,"h",h,"M_i at least",lower)


if __name__=="__main__":
    dense_case()
    separated()
    safe_projection()
