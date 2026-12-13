"""Subset separation on tiny exact weighted sums. Integer numerators, no doubles."""
from itertools import combinations, product
from fractions import Fraction


def dist(x,m):
    if m is None:return abs(x)
    return abs((x+m//2)%m-m//2)


def separation(a,h,m):
    vals=[sum(a[i] for i,b in zip(h,z) if b) for z in product((0,1),repeat=len(h))]
    return min(dist(s-t,m) for s,t in combinations(vals,2))


def test(a,k,m):
    n=len(a)
    D,H=max((separation(a,h,m),h) for h in combinations(range(n),k))
    b=[]
    for i in range(n):
        if separation(a,b+[i],m)>D:b.append(i)
    assert len(b)<k
    rows=[]
    for x in a:
        cand=[]
        for z in product((-1,0,1),repeat=len(b)):
            e=x-sum(a[j]*u for j,u in zip(b,z))
            if m is not None:e=(e+m//2)%m-m//2
            cand.append((abs(e),e,z))
        val,e,z=min(cand)
        assert val<=D
        rows.append(z+(0 if D==0 else round(Fraction(8*n*e,D)),))
    # Actual short common even modulus for the integer counts.
    assert all(abs(z)<=8*n for r in rows for z in r)
    P=1<<(32*n*n).bit_length()
    sums=[]
    for x in product((0,1),repeat=n):
        actual=sum(t*u for t,u in zip(a,x))
        sketch=[(sum(r[t]*u for r,u in zip(rows,x))+P//2)%P-P//2
                for t in range(len(b)+1)]
        approx=Fraction(sketch[-1]*D,8*n)+sum(z*a[j] for j,z in zip(b,sketch))
        if m is not None:
            actual%=m
            approx%=m
        assert dist(approx-actual,m)<=Fraction(D,16)
        sums.append((actual,approx))
    # Closed and half-open intervals with a threshold exactly at an atom.
    total=bad=0
    boundaries=sorted({v for pair in sums for v in pair})
    for l in boundaries:
        r=l+(m if m else 17)//3
        for incl in (False,True):
            def run(x):
                x=(x-l)%m if m else x-l
                return (x>=0 if incl else x>0) and x<r-l
            num=sum(run(x)!=run(y) for x,y in sums)
            total+=len(sums)
            bad+=num
            assert num*(1<<k)<=2*len(sums)
            num=sum((x==l)!=(y==l) for x,y in sums)
            total+=len(sums)
            bad+=num
            assert num*(1<<k)<=len(sums)
    return len(b),D,total,bad


if __name__=='__main__':
    M=10**150+19
    inputs=[([5,5,-5,-5,5,0],None,5),
            ([1,127,87,53,239,-72],None,2),
            ([17,23,11,9,102,81],126,3),
            ([2,2,-2,0,2,0],9,4),
            ([M//2,M//7,33,M//3,-17,1047],M,3),
            ([M**2+4,M**3,-M,2,-5,-M**4],None,2)]
    for a,m,k in inputs:
        size,d,total,bad=test(a,k,m)
        print("circle" if m else "line","k",k,"basis",size,
              "gap bits",d.bit_length(),"tests",total,"changes",bad)
