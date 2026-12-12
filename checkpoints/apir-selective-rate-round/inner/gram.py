"""A nonconstant degree-one local system with the actual Gram prescription."""
from fractions import Fraction as F
from math import prod, factorial, comb, gcd


def gram(rows):
    return [[sum(u*v for u,v in zip(x,y)) for y in rows] for x in rows]


def gram_first(G):
    # Dense elimination over Q. Return determinant and first inverse column.
    n=len(G)
    A=[[F(x) for x in row]+[F(i==0)] for i,row in enumerate(G)]
    det=F(1)
    for i in range(n):
        pivot=A[i][i]
        if not pivot:
            return 0,[]
        assert pivot>0
        det*=pivot
        A[i]=[u/pivot for u in A[i]]
        for j in range(n):
            if i!=j:
                A[j]=[u-A[j][i]*v for u,v in zip(A[j],A[i])]
    assert det.denominator==1
    return det.numerator,[row[-1] for row in A]


def local(W,R):
    sums=[sum(u for j,u in enumerate(W) if (x>>j)&1) for x in range(1<<len(W))]
    result=[]
    for r in range(R):
        xs=[x for x,s in enumerate(sums) if s%R==r]
        V=[[(-1)**((i&x).bit_count()) for x in xs]
           for i in [0]+[1<<j for j in range(len(W))]]
        D,w=gram_first(gram(V))
        sigma=[sum(a*b for a,b in zip(w,col)) for col in zip(*V)]
        if D:
            assert [sum(a*b for a,b in zip(sigma,row)) for row in V]==[1]+[0]*len(W)
        result.append((D,[(x,sums[x],q) for x,q in zip(xs,sigma)]))
    return result


def main():
    R=7
    short=local([1,2,4]*2,R)
    assert not short[0][0] and all(d for d,_ in short[1:])
    W=[1,2,4]*2+[1]
    good=local(W,R)
    dims=[d for d,_ in good]
    Delta=prod(dims)
    assert Delta
    M=1+(1<<200)*factorial(R)*Delta
    print("one bad residue with six bits, seven-bit Gram determinants",dims)
    print("Delta bits",Delta.bit_length(),"working modulus bits",M.bit_length())
    def red(q):
        assert gcd(q.denominator,M)==1
        return (q.numerator*pow(q.denominator,-1,M))%M
    B=len(W)
    for D in range(2,7):
        mu=[]
        for r in range(D+1):
            for x,total,mass in good[r][1]:
                h=(total-r)//R
                coef=red(mass*(-1)**(D-r)*comb(D,r)/((-2)**D*factorial(D)*comb(B,h)))
                for y in range(1<<B):
                    if y.bit_count()==h:
                        z=sum((-1)**(x>>i&1)*w for i,w in enumerate(W))-R*(B-2*h)
                        assert z==sum(W)-R*B-2*r
                        mu.append((x+(y<<B),z,coef))
        assert sum(z**D*c for x,z,c in mu)%M==1
        for i in [0]+[1<<j for j in range(2*B)]:
            for e in range(D-1):
                assert sum((-1)**((i&x).bit_count())*z**e*c for x,z,c in mu)%M==0
        print("D",D,"mass points",len(mu),"vanishings",15*(D-1),"and normalization OK")


if __name__=="__main__":
    main()
