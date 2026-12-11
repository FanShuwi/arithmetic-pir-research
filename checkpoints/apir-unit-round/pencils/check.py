"""All integer operations. One full actual torus star and its two-adic boundary examples."""
from fractions import Fraction
from math import lcm, prod

def binomial(t,k):
    b=1
    for j in range(k):
        b=b*(t-j)//(j+1)
    return b

def pf(P,Q,e):
    return sum(binomial(P,2**j)*binomial(Q-1,2**j-1) for j in range(e+1))%2

def det(A):
    if not A: return 1
    # Sizes <= 16 in the range where this routine is used; fraction-free elimination.
    B=[r[:] for r in A]
    s=1; prev=1
    for j in range(len(B)-1):
        i=next((i for i in range(j,len(B)) if B[i][j]),None)
        if i is None:return 0
        if i!=j:B[i],B[j]=B[j],B[i];s*=-1
        p=B[j][j]
        for i in range(j+1,len(B)):
            for k in range(j+1,len(B)):
                x=B[i][k]*p-B[i][j]*B[j][k]
                assert x%prev==0
                B[i][k]=x//prev
            B[i][j]=0
        prev=p
    return s*B[-1][-1]

def gf2rank(rows):
    pivots={}
    for row in rows:
        w=sum((int(v)&1)<<i for i,v in enumerate(row))
        while w:
            k=w.bit_length()-1
            if k in pivots:w^=pivots[k]
            else:
                pivots[k]=w
                break
    return len(pivots)

def main():
    n=4;nn=1<<n
    delta=[A for A in range(nn) if A.bit_count()<=2]
    m=1<<len(delta).bit_length()
    # Mixed wraps even on the full target; diagonal base K makes the shifted center J.
    base={A:(m-1 if A.bit_count()==2 else 2+(A%2)) for A in delta}
    def address(i):return {A:(base[A]+int(A&i==A))%m for A in delta}
    J=[[int((b==a+1) and (a%2==0))-int((a==b+1) and (b%2==0)) for b in range(n)] for a in range(n)]
    def get(x,a,b):return x[(1<<a)|(1<<b)]
    K=[[J[a][b]-get(base,a,b) for b in range(n)] for a in range(n)]
    vals=[];dets=[];truediff=[]
    for i in range(nn):
        x=address(i)
        mat=[[K[a][b]+get(x,a,b) for b in range(n)] for a in range(n)]
        true=[[J[a][b]+((i>>a)&1)*((i>>b)&1) for b in range(n)] for a in range(n)]
        assert all((mat[a][b]-true[a][b])%m==0 for a in range(n) for b in range(n))
        d0,d1=det(mat),det(true); assert d0%2 and d1==1 and (d0-d1)%m==0
        # Entries of inverse, reduced in the native two-adic local ring by the odd determinant.
        row=[1]
        for a in range(n):
            for b in range(n):
                minor=[[v for col,v in enumerate(rs) if col!=b] for rr,rs in enumerate(mat) if rr!=a]
                cof=(-1)**(a+b)*det(minor)
                minor0=[[v for col,v in enumerate(rs) if col!=b] for rr,rs in enumerate(true) if rr!=a]
                cof0=(-1)**(a+b)*det(minor0)
                assert (cof0-cof)%m==0
                row.append(cof%2)
        vals.append(row); dets.append(d0)
        if d0!=d1:truediff.append(i)
    rank=gf2rank(vals); assert rank==len(delta)==11
    print(f'Actual four-bit complete quadratic moment dictionary: r={len(delta)}, m={m}, all {nn} neighbors of one mixed-wrap center, odd determinants everywhere; rational determinants differ from unwrapped determinants on {len(truediff)} targets.')
    print(f'Mod-2 rank across all inverse-entry columns and the constant is {rank}, attaining 1+n+binom(n,2).')
    # At the independent zero star a single reciprocated odd affine score has full rational rank.
    cauchy=[[1+2*i+2*z for z in range(nn)] for i in range(nn)]
    ci=[[prod(p for j,p in enumerate(row) if j!=k) for k in range(nn)] for row in cauchy]
    dd=det(ci); assert dd and gf2rank(ci)==1
    print('Odd-normalized Cauchy true zero star: rational rank 16 (nonzero determinant), F2 rank 1.')
    # Signed inputs; varying odd parts and denominators of exact specified and lower valuations.
    checks=0
    for e in (0,1,2,3):
        for q in range(-16,17):
            if not q:continue
            u=(abs(q)&-abs(q)).bit_length()-1
            if u>e:continue
            for v in range(-2,3):
                P=v*(1<<u)
                assert Fraction(P,q).denominator%2 and pf(P,q,e)==v%2
                checks+=1
    print(f'{checks} exact signed instances of the valuation-sensitive parity formula.')
    # The wrap statistic is a count of genuinely independent address coordinates.
    # Count all 4^3 possibilities in the t=2 singleton-only smaller toy algebra.
    from itertools import product
    sm=sum(2**sum(u==3 for u in addr) for addr in product(range(4),repeat=3))
    assert Fraction(sm,4**3)==Fraction(5,4)**3
    print('Independent wrap-cost boundary: exact E[2^s]=(5/4)^3 for a 3-coordinate, modulus-4 honest torus.')
    # Entire genuine zero star, with a single affine pencil per column. Taking a
    # least significant bit before transmission, if desired, gives exact units here.
    e=3; n1=2**e-1; scale=lcm(*range(1,n1+2))
    d1=sum(1 for msk in range(1<<n1) if msk.bit_count()<=2)
    m1=1<<d1.bit_length()
    star=[]; biggest=0
    for i in range(1<<n1):
        row=[]
        for z in range(1<<n1):
            q=1+n1-(i^z).bit_count()
            assert scale%q==0
            val=(q&-q).bit_length()-1
            biggest=max(biggest,val)
            bit=(scale//q)&1
            assert (bit==int(i==z) and bit==pf(scale,q,e))
            row.append(bit)
        star.append(row)
    assert sum(row[0] for row in star)%2==1  # Full 7-variable Möbius coefficient.
    assert gf2rank(star)==1<<n1 and biggest==e
    assert m1>3  # A root with every singleton address coordinate 2 misses this chart.
    print(f'Sharp even-divisor test: e={e}, n={n1}, L={scale}, m={m1}; all {(1<<n1)**2} genuine zero-star entries give the binary identity of rank {1<<n1}. Degree exactly {n1}; a different honest center misses the Boolean chart on every target.')


if __name__=='__main__':main()
