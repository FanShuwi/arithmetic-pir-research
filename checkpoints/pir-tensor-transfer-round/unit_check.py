"""Binary translation tests, permutation commutators and exact projection checks."""
from collections import Counter
from itertools import combinations,product
from math import comb,prod
from functools import reduce
from operator import xor


def bits(x):
    while x:
        k=x&-x
        yield k.bit_length()-1
        x^=k


def xs(x):
    return reduce(xor,x,0)


def scale(c,V):
    return xs(V[i] for i in bits(c))


def basis(v):
    D={}
    for x in v:
        while x:
            i=x.bit_length()-1
            if i not in D:
                D[i]=x
                break
            x^=D[i]
    return list(D.values())


def columns(A,n):
    return [sum((x>>i&1)<<j for j,x in enumerate(A)) for i in range(n)]


def bank(B,n):
    return [x for A in B for x in columns(A,n)]


def rnd_small():
    # Test the exact subspace inclusion (1), not only its dimension.
    # Fast coverage of the low-rank regime by all scalar functions and all
    # quadratic perturbations on individual output columns.
    rng=range(8)
    U=[255]+columns(rng,3)
    samples=Counter()
    tiny=10
    for f,g in product(range(256),range(16)):
        H=[(int(f>>i&1)*0x4f)^(int(g>>(i%4)&1)*0xbe) for i in rng]
        B=[[1<<i ^ H[i^r] for i in rng] for r in rng]
        diff=[[x^y for x,y in zip(B[0],A)] for A in B]
        C=basis([255]+bank(diff,8))
        before=U+columns(B[0],8)+C
        K=basis(before+[x&y for x,y in product(C,repeat=2)])
        tiny=min(tiny,len(basis(before)))
        assert len(K)==8
        samples[len(C),len(basis(B[0]))]+=1
    print("F2 inclusion checks/min before products",sum(samples.values()),tiny)
    # At four labels choose H so that each B0-column is affine but the star square is needed.
    vec=[i for i in range(4)]
    H=[(1<<i)^((3,12,3,12)[i]) for i in vec]
    B=[[1<<i^H[i^r] for i in vec] for r in vec]
    C=basis([15]+bank([[x^y for x,y in zip(B[0],row)] for row in B],4))
    K0=columns(vec,2)+columns(B[0],4)+C
    assert len(basis(K0))==3 and len(basis(K0+[x&y for x,y in product(C,repeat=2)]))==4
    print("star square necessary: ranks",len(basis(K0)),4)


def units():
    # Products truncated by y_j^L. Variables are independent.
    def mult(S,parity,k,L):
        out={(0,)*k}
        for x in range(1<<k):
            if x&S != x or (x.bit_count()&1)!=parity:
                continue
            old=out.copy()
            for v,j in product(old,bits(x)):
                if v[j]+1<L:
                    out.symmetric_difference_update([v[:j]+(v[j]+1,)+v[j+1:]])
        return out
    for k,L in [(2,2),(3,2),(4,2),(3,4),(4,4),(5,4),(4,8)]:
        diff=mult(2**k-1,0,k,L)^mult(2**k-1,1,k,L)
        assert all(sum(t)==1<<(k-1) for t in diff)
        if (1<<(k-1))>k*(L-1):
            assert not diff
        if L==2 and k>=3:
            assert not diff
        print("unit differences k L terms",k,L,len(diff))


def mm(A,B):
    return [scale(x,B) for x in A]


def comm(A,B):
    return [x^y for x,y in zip(mm(A,B),mm(B,A))]


def crossings():
    for t in range(1,6):
        # Product of t commuting pairs, derivative and multiply,
        # on the square-zero algebra. All commutators are full matrices.
        d=1<<t
        I=[1<<i for i in range(d)]
        A=[[0 if i>>j&1 else 1<<(i^(1<<j)) for i in range(d)] for j in range(t)]
        B=[columns(X,d) for X in A]
        for i,j in product(range(t),repeat=2):
            assert comm(A[i],B[j])==(I if i==j else [0]*d)
        W=[I]
        for b in B:
            W+= [mm(b,x) for x in W]
        assert len(basis(sum(y<<(d*i) for i,y in enumerate(x)) for x in W))==d
    print("unprojected derivative products t=1..5 checked")
    # Three-layer embedding of a real binary two-answer PIR on n records.
    # Use the full mask PIR r, r+e_i; pi_i is a permutation on d=2^n masks.
    n=3
    d=1<<n
    R=range(d)
    # Rows of operators on input, Z+, Z-, output.
    A=[]; B=[]
    for i in range(n):
        P=[0]*(4*d)
        Q=P.copy()
        for v in R:
            u=v^(1<<i)
            P[3*d+u]=1<<(d+v)
            P[2*d+u]=1<<v
            Q[d+v]=int(v>>i&1)<<v
            Q[3*d+u]=int(u>>i&1)<<(2*d+u)
        A.append(P); B.append(Q)
    for i,j in product(range(n),repeat=2):
        C=comm(A[i],B[j])
        block=C[3*d:]
        assert not any(C[:3*d])
        assert block==([1<<(u^(1<<i)) for u in R] if i==j else [0]*d)
        assert len(basis(C))<4*d
    for i,x,v in product(range(n),R,R):
        u=v^(1<<i)
        assert ((u&x).bit_count()^(v&x).bit_count())&1==x>>i&1
    print("projected commutators n/d/dimension/transcript checks",n,d,4*d,n*d*d)
    for d in range(1,5):
        choices=[x for x in range(d*d) if x//d!=x%d]
        for z in range(1<<len(choices)):
            A=[1<<i for i in range(d)]
            for i in bits(z):
                u,v=divmod(choices[i],d)
                A[u]|=1<<v
            assert len(basis(A))*sum(x.bit_count() for x in A)>=d*d
    print("support-rank test all unit diagonals to d=4")


def slope():
    # Equality for the big single graph and unrestricted two-graph example.
    for n in (1,2,3):
        M=1<<n
        C=lambda y:[(y>>j&1)*j for j in range(M)]
        for x,y in product(range(M),range(1<<M)):
            yr=y^(1<<x)
            assert [a^b for a,b in zip(C(y),C(yr))]==[x*((y^yr)>>j&1) for j in range(M)]
            assert (y!=yr) and yr^(1<<x)==y
        assert all(sorted(t^i for t in range(M))==list(range(M)) for i in range(M))
        print("single graph and free-fiber comparison labels/entropies",M,M,n+1)
    # Test exact entropy-supermodularity and collisions for a nonuniform law.
    # H in multiplicative form via products of class sizes.
    sample=[(2,0),(1,3),(4,1),(2,4),(3,2),(1,6),(5,4),(5,4)]
    def dval(U):
        freq=Counter(tuple(min(x^u for u in U) for x in v) for v in sample)
        return prod(n**n for n in freq.values())
    def subspace(v):
        return frozenset(scale(j,v) for j in range(1<<len(v)))
    lattice={subspace(v) for v in product(range(8),repeat=3)}
    for U,V in product(lattice,repeat=2):
        assert dval(U)*dval(V)<=dval(U&V)*dval({x^y for x,y in product(U,V)})
    for A,B in product(sample,repeat=2):
        if A==B or [(x&1) for x in A]!=[(x&1) for x in B]: continue
        D=[(x^y)>>1 for x,y in zip(A,B)]
        for h in range(4):
            count=sum(all(not ((x&u).bit_count()&1) for x,u in product(D,L))
                      for L in product(range(4),repeat=h))
            assert count==2**((2-len(basis(D)))*h)
    print("exact supermodular comparisons",len(lattice)**2,"and collision powers")


if __name__=='__main__':
    rnd_small()
    units()
    crossings()
    slope()
