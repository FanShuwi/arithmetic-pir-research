"""Exact tests of the new database readout using det/adjugate transport, including singular masks."""
from itertools import product
def dot(x,y): return (x&y).bit_count()&1
def s(x):return -1 if x&1 else 1
def rank(a):
    b={}
    for r in a:
        while r:
            j=r.bit_length()-1
            if j not in b:
                b[j]=r;break
            r^=b[j]
    return len(b)
def mv(a,x):
    return sum(dot(row,x)<<j for j,row in enumerate(a))
def tr(a):
    return tuple(sum(((r>>j)&1)<<k for k,r in enumerate(a)) for j in range(len(a)))
def adj(a):
    n=len(a)
    return tuple(sum(int(rank(tuple((r&~(1<<i)) for k,r in enumerate(a) if k!=j))==n-1)<<j for j in range(n)) for i in range(n))
def rankone(a,x,y):
    return tuple(r^(y if (x>>j)&1 else 0) for j,r in enumerate(a))
def test():
    stats={}
    for n in (2,3):
        full=1<<n
        def unpack(v):return tuple((v>>(n*j))%(1<<n) for j in range(n))
        mats={i:(unpack(i),adj(unpack(i)),int(rank(unpack(i))==n)) for i in range(1<<(n*n))}
        for ai,(A,J,d) in mats.items():
            for alpha,u in product(range(full),repeat=2):
                B=rankone(A,alpha,u)
                _,H,e=mats[sum(r<<(j*n) for j,r in enumerate(B))]
                aa=mv(J,alpha);uu=mv(tr(H),u)
                assert uu==mv(tr(J),u) and aa==mv(H,alpha)
                L=tuple((d*r) for r in H);R=tuple((e*r) for r in J)
                assert L==rankone(R,aa,uu)
                for freq in range(full):
                    g=dot(freq,mv(R,freq));y=dot(freq,mv(L,freq))
                    p=dot(freq,uu);q=dot(freq,aa)
                    assert s(g^p^q)==s(g^q)+(s(p)-1)*s(y)
                stats[n,d,e]=stats.get((n,d,e),0)+1
        print("n, honest determinant-pair and checked multiplicities",n,[stats[n,d,e] for d,e in product(range(2),repeat=2)])
    # LSB basis in F_{2^9} with x^9+x^4+1; check all nonzero elements multiplicative inverse.
    def mul(a,b):
        c=0
        while b:
            if b&1:c^=a
            b>>=1;a<<=1
            if a&(1<<9):a^=(1<<9)|(1<<4)|1
        return c
    def power(a,n):
        z=1
        while n:
            if n&1:z=mul(z,a)
            n>>=1;a=mul(a,a)
        return z
    # For n=9, choose E = F_2 (gcd(3,1)=1). A nontrivial 4-candidate family tested separately in F_{2^6}.
    for x in range(1,512):assert power(x,511)==1
    def mul6(a,b):
        c=0
        while b:
            if b&1:c^=a
            b>>=1;a<<=1
            if a&64:a^=67
        return c
    def pow6(a,n):
        z=1
        for _ in range(n):z=mul6(z,a)
        return z
    E={i for i in range(64) if pow6(i,4)==i}
    assert len(E)==4
    omit=1
    Ks=sorted(E-{omit})
    for l in Ks:
        cols=tuple(pow6(1<<j,8)^mul6(omit^l,1<<j) for j in range(6))
        A=tr(cols)
        assert rank(A)==3 and not any(adj(A))
        for alpha,u in product(range(64),repeat=2):
            assert rank(rankone(A,alpha,u))<=4
    print("F64 actual common cubic-Frobenius masks, F4 shifts, all rank-one updates degenerate:",Ks,len(Ks)*4096)
if __name__=='__main__':test()
