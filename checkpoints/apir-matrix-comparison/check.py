"""Exact small tests on the actual matrix-query graph. Standard library."""
from collections import Counter
from functools import cache
from itertools import combinations, product


def dot(a,b):
    return (a & b).bit_count() & 1


def rank2(rows):
    pivots = {}
    for v in rows:
        while v:
            j = v.bit_length()-1
            if j not in pivots:
                pivots[j] = v
                break
            v ^= pivots[j]
    return len(pivots)


def outer(a,b,n):
    return sum(b << (n*i) for i in range(n) if a>>i & 1)


def vertices(n):
    return 1 << (n+n*n)


def edges(n,x):
    mask = (1<<n)-1
    delta = [outer(a, a^x, n) for a in range(1<<n)]
    for g in range(vertices(n)):
        a, B = g & mask, g>>n
        yield g, ((B ^ delta[a])<<n) + (a^x)


def connected(n, excluded):
    size = vertices(n)
    parent = list(range(2*size))
    def find(v):
        while parent[v]!=v:
            parent[v]=parent[parent[v]]
            v=parent[v]
        return v
    for x in range(1<<n):
        if x not in excluded:
            for r,l in edges(n,x):
                a,b=find(r),find(size+l)
                if a!=b:
                    parent[b]=a
    return len({find(i) for i in range(2*size)})


def hyperplanes(n):
    monomials=[1<<i for i in range(n)]+[(1<<i)|(1<<j) for i,j in combinations(range(n),2)]
    values=[sum(1<<k for k,m in enumerate(monomials) if m & x == m) for x in range(1<<n)]
    return min(sum(dot(c,v)^b for v in values) for c in range(1,1<<len(monomials)) for b in (0,1))


def spectrum(n):
    order=1<<n
    for M in range(1<<(n*n)):
        rows=[(M>>(n*i))&(order-1) for i in range(n)]
        r=rank2(rows)
        matrix=[[(-1)**dot(M,outer(a,u,n)) for u in range(order)] for a in range(order)]
        gram=[[sum(c*d for c,d in zip(x,y)) for y in matrix] for x in matrix]
        # The rows split into 2^r equal orthogonal classes.
        assert len({tuple(x) for x in matrix})==1<<r
        assert all(set(row)<={0,order} and row.count(order)==order>>r for row in gram)
    print(f"n={n}: all {1<<(n*n)} central Walsh blocks verified by integer Gram matrices")


def basis(rows,p):
    basis={}
    for row in rows:
        v=list(row)
        for j in range(len(v)):
            c=v[j]%p
            if not c: continue
            if j in basis:
                v=[(x-c*y)%p for x,y in zip(v,basis[j])]
            else:
                inv=pow(c,-1,p)
                basis[j]=[(x*inv)%p for x in v]
                break
    return basis


def pauli(n):
    size=1<<n
    @cache
    def bank(a,C):
        rows=[[0]*size for _ in range(4)]
        for z in range(size):
            s=z
            t=((z<<1)&(size-1))|(z>>(n-1))
            shift=dot(t,a)
            for j in range(2):
                rows[2*(j^shift)+j][z]=(-1)**(dot(C,outer(s,t,n))^(j*dot(s,a)))
        return tuple(map(tuple,rows))
    def display_matrix(B):
        return [(B>>(n*i))&(size-1) for i in range(n)]
    for p in (3,5):
        stats=Counter()
        witness=None
        for x in range(size):
            for right,left in edges(n,x):
                a,B=right&(size-1),right>>n
                u,Y=left&(size-1),left>>n
                rows=bank(a,B^outer(a,a,n))+bank(u,Y)
                rk=basis(rows,p)
                hit=[int(j==x) for j in range(size)]
                ok=len(basis((*rk.values(),hit),p))==len(rk)
                stats[ok]+=1
                if not ok and witness is None and a and u and x and B!=Y:
                    if rank2(display_matrix(B))==rank2(display_matrix(Y))==n:
                        for diff in product(range(p),repeat=size):
                            if diff[x]==1 and all(sum(c*d for c,d in zip(row,diff))%p==0 for row in rows):
                                witness=(x,a,u,display_matrix(B),display_matrix(Y),diff)
                                break
                        assert witness is not None
        assert witness and sum(stats.values())==1<<(n*n+2*n)
        print(f"Pauli n={n} F_{p}: recoverable {stats[True]}/{sum(stats.values())}; "
              f"invisible database on invertible B,Y (x,alpha,u,B,Y,diff)={witness}")


def rank_one():
    n=3
    N=1<<n
    @cache
    def local(a,C,z):
        # ANF coefficients of delta_0 + delta_z on the binary cube.
        vals=[int(i==0)^int(i==z) for i in range(N)]
        for i in range(n):
            for m in range(N):
                if m>>i&1: vals[m]^=vals[m^(1<<i)]
        assert vals[-1]==0
        out=0
        for i in range(n):
            out^=vals[1<<i]*((a>>i)&1)
            for j in range(i):
                phi=((C>>(n*i+j))^(C>>(n*j+i))^((a>>i)&(a>>j)))&1
                out^=vals[(1<<i)|(1<<j)]*phi
        return out
    count=0
    for x in range(N):
        for right,left in edges(n,x):
            a,B=right&(N-1),right>>n
            u,Y=left&(N-1),left>>n
            for z in range(N):
                sign_r=(-1)**local(a,B^outer(a,a,n),z)
                # The constant term in the phase is applied on one endpoint only.
                sign_l=(-1)**(local(u,Y,z)^(int(z!=0)))
                coeff=sign_r-(-1)**int(x==0)*sign_l
                assert coeff==(2*sign_r if x==z else 0)
                count+=1
    print(f"Rank-one signed banks: {count} integer coefficient equalities, eight records, every honest edge")


if __name__=="__main__":
    for n in (2,3):
        assert hyperplanes(n)==1<<(n-2)
        for z in range(1<<n):
            comp=connected(n,{z})
            assert (comp==1)==(n>=3)
        excluded={x for x in range(1<<n) if x&3==3}
        assert connected(n,excluded)>1
        spectrum(n)
        print(f"n={n}: tested deleting each individual color and the sharp quarter cube")
    pauli(3)
    rank_one()
