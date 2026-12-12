"""Bit-level check of UPPER.md, including compression on BOTH directions.
Toy instances test the small algebra. The schedule uses only integer bounds.
"""
from collections import Counter
from itertools import product
from math import isqrt
from fractions import Fraction


def submasks(base):
    i=base
    while i:
        yield i
        i=(i-1)&base
    yield 0


def dot(row,x):
    return (row&x).bit_count()&1


def packed_table(N,w,terms):
    # List of pairs (answer set, tuple of query sets) for an actual design.
    # For every seed and every column, compute the ANF sent by each server.
    n=(N-1).bit_length()
    free=(1<<n)-1
    keys=sorted(set(u for _,S in terms for u in S))
    A=sorted(set(a for a,_ in terms))
    D=sorted({s for u in keys for s in submasks(u&free)})
    J=max(a.bit_count() for a in A)
    B=[s for s in range(1<<n) if s.bit_count()<=J]
    U,V=len(D),len(B)
    M=1<<U
    shifts=[sum((i&s==s)<<r for r,s in enumerate(D)) for i in range(N)]
    # Rows E_{u,z} of the public query conversion, tagged by actual record.
    def coefs(a,z):
        return [s for s in submasks(a&free) if ((a&free)^s)&z==0]
    left={}
    for z in range(N):
        for u in keys:
            left[z,u]=sum(1<<D.index(s) for s in coefs(u,z))
            for i in range(N):
                assert dot(left[z,u],shifts[i])==int(u&(i^z)==0)
    # Each message is a vector of N-bit linear forms -> all databases.
    columns=[]
    for query in range(M):
        out=[0]*V
        for z in range(N):
            for a,rows in terms:
                if all(dot(left[z,u],query) for u in rows):
                    for s in coefs(a,z):
                        out[B.index(s)]^=1<<z
        columns.append(out)
    for i in range(N):
        assert Counter(q ^ shifts[i] for q in range(M))==Counter(range(M))
        for q in range(M):
            ans=0
            for j,s in enumerate(B):
                if s&i==s:
                    ans ^= columns[q][j]^columns[q^shifts[i]][j]
            assert ans==1<<i
    rawU=sum(1<<k.bit_count() for k in keys)
    rawV=sum(1<<k.bit_count() for k in A)
    print(f'interface N={N}, w={w}, terms={len(terms)}, raw={(rawU,rawV)} '
          f'packed={(U,V)}, view TVs 0,0. Unit rows on {N*M} target/seed pairs')


def rotate(k,w,s):
    return (k<<s | k>>(w-s)) & ((1<<w)-1)


def lift(w,F):
    n=2*w+1
    terms=[]
    for p in range(n):
        for (a,Y),(b,Z) in product(F,repeat=2):
            r=(p+1)%n
            s=(r+w)%n
            C=(1<<p) | rotate(a,n,r) | rotate(b,n,s)
            rows=tuple(rotate(y,n,r) for y in Y)+tuple(rotate(z,n,s) for z in Z)
            terms.append((C,rows))
    return n,terms


def multiply(a,b,irr):
    mod=1<<(irr.bit_length()-1)
    c=0
    while b:
        if b&1:
            c ^= a
        b>>=1
        a<<=1
        if a&mod:
            a^=irr
    return c


def unit_pass(r,d,irr):
    # Interpolate on d+1 consecutive binary representatives in GF(2^r).
    # For every pattern of the d B-bits and the d extension words, check
    # the top coefficient. Check invariance on generators separately.
    size=1<<r
    assert d<size
    mul=[[multiply(a,b,irr) for b in range(size)] for a in range(size)]
    weights=[]
    for x in range(d+1):
        denom=1
        for z in range(d+1):
            if z!=x:
                denom=mul[denom][x^z]
        weights.append(mul[denom].index(1))
    values=0
    for x in range(size):
        for y in range(size):
            for a in (0,1):
                assert (y^mul[x][a]) == ((y^x)^mul[x][a^1])
    for bits in range(1<<d):
        for z in product(range(size),repeat=d):
            val=0
            for x,w in enumerate(weights):
                for j,t in enumerate(z):
                    w=mul[w][t^mul[x][bits>>j&1]]
                val^=w
            assert val==int(bits==(1<<d)-1)
            values+=1
    print(f'unit r={r}, d={d}: {values} coefficient checks, every row toggle')


def ceil(x):
    return -(-x.numerator//x.denominator)


def schedule(J):
    assert J>=64
    M=4*J**2+20*J+80
    A=Fraction(10,3)+Fraction(12,J)
    T=0
    D=1
    middle=0
    for j in range(1,J+1):
        T,D=2*T+1,2*D
        if j==5:
            assert (T,D)==(31,32)
            while T>5:
                assert D<1<<T
                T-=1
        while T>J**3:
            h=ceil((T-M)/A)
            assert T>=A*h+(j+4)*(J+2)+4*J+20
            D+=3*h
            T-=h
            middle+=1
        if j>=5:
            assert Fraction(D,1<<j)<=1+3*(Fraction(6,32)-Fraction(T+1,1<<j))<2
    s=isqrt(J-1)+1
    r=1+Fraction(4,s)
    M=ceil(r*(J+4))+9*s+40
    tail=0
    while T>M:
        h=ceil(Fraction(T-M,4*s+5))
        assert T>=(4*s+5)*h+r*(J+1)+4*s+20
        T-=h
        D+=3*h
        tail+=1
    assert D<1<<(J+1)
    t=T
    while T>J:
        assert D<1<<T
        T-=1
    print(f'schedule J={J}: middle {middle}, terminal {tail}, '
          f'final unit drops {t-T}, cap {T}, D<2^(J+1)')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    assert 10**35>7**35*2**18
    w,f=lift(1,[(0,(1,))])
    packed_table(8,w,f)
    w,f=lift(w,f)
    packed_table(64,w,f)
    # Lift with overlapping projections of degree 2.
    w,f=lift(2,[(0,(3,))])
    packed_table(17,w,f)
    unit_pass(2,3,0b111)
    unit_pass(3,4,0b1011)
    for J in (64,65,513,4096):
        schedule(J)
