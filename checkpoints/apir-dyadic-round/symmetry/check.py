"""Verify the covariant cyclic bank with integer rows on all address classes it uses."""
from itertools import product

def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))

def minus(a,b):
    return tuple(x-y for x,y in zip(a,b))

def zero(n):
    return (0,)*n

def vecsum(rows,n):
    out=zero(n)
    for row in rows:out=plus(out,row)
    return out

def binary_rank(rows):
    pivots={}
    for v in rows:
        x=sum((int(b)&1)<<k for k,b in enumerate(v))
        while x:
            bit=x.bit_length()-1
            if bit not in pivots:
                pivots[bit]=x
                break
            x^=pivots[bit]
    return len(pivots)

def submasks(mask):
    a=mask
    while True:
        yield a
        if a==0:break
        a=(a-1)&mask

def check(k):
    d=2**k
    N=d*d
    mask=d-1
    e=[tuple(int(a==b) for a in range(N)) for b in range(N)]
    def unit(u,j):return e[u*d+(j%d)]
    def banks(x):
        anchors=[unit(u,x[u]) for u in range(d)]
        common=[vecsum([unit(u,j+x[u]) for u in range(d)],N) for j in range(d-1)]
        assert common[0]==vecsum(anchors,N)
        return anchors+common[1:], common
    def cell_from_mom(mom,u):
        return sum((-1)**p.bit_count()*mom[u|p] for p in submasks(mask^u))
    total=0
    for x in product(range(d), repeat=d):
        mom=[sum(x[u] for u in range(d) if u&A==A) for A in range(d)]
        assert all(cell_from_mom(mom,u)==x[u] for u in range(d))
        L,_=banks(x)
        assert binary_rank(L)==2*d-2
        for u in range(d):
            plus_mom=[mom[A]+int(A&u==A) for A in range(d)]
            xp=tuple(cell_from_mom(plus_mom,p)%d for p in range(d))
            assert xp==tuple((a+(v==u))%d for v,a in enumerate(x))
            R=banks(xp)[1]
            assert binary_rank(R)==d-1
            for v in range(d):
                out=L[u]
                for j in range((v-x[u])%d):
                    lf=vecsum(L[:d],N) if j==0 else L[d+j-1]
                    out=plus(out,minus(R[j],lf))
                assert out==unit(u,v)
                total+=1
    c=d
    total_width=3*d-3
    assert N<=c*(total_width-c+1)<=((total_width+1)**2)//4
    print(f'k={k}, N={N}, address classes={d**d}, verified integer identities={total}, widths=({2*d-2},{d-1}), c={c}, bound={c*(total_width-c+1)}')
if __name__=='__main__':
    check(1)
    check(2)
