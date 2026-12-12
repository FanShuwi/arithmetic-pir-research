"""Named packed/marker queries, a binary extension of prime degree.
Test the physical envelope on a short uniform mask, not the asymptotic word system.
"""
from collections import Counter
from check import K
from anchor import dyadic

def main():
    f=K(2,[1,0,1]+[0]*8)
    f.verify()
    N,V,U=5,2,2
    B=(N+V-1)//V
    assert 2**(U-1)*V<N<=2**U*V
    X=[0,7,13,2018,991]
    def tag(b):return b%2,b//2
    def block(b):return (X+[0])[b*V:b*V+V]
    F=2**N
    # Correct at e=11. This is a finite promised-degree check.
    # M_1=2, M_11=2^11-2 and s_11=M_1.
    S=f.size-2
    H=dyadic(2*S)
    c=-(-H//(2*S))*S
    u=2*c*F*2//S
    assert u*S==2*c*F*2 and (B-1)*u<=H
    per_i=[(Counter(),Counter()) for _ in range(N)]
    seen=0
    for g in range(f.size):
        if f.power(g,2)==g:
            assert g in (0,1)
            for i in range(N):
                b,t=divmod(i,V)
                for h,j,n in ((b,b,2*c-H),(b,0,H-c),(0,b,H-c)):
                    assert n>=0 and block(b)[t]==X[i] and b in (h,j)
                    per_i[i][0][tag(h)]+=n*2*F
                    per_i[i][1][tag(j)]+=n*2*F
            continue
        assert f.power(g,f.size)==g
        codes={}; value={}
        for r in range(F):
            v=d=0
            for j in range(N):
                if (r>>j)&1:
                    v^=f.power(g,j)
                    d^=X[j]
            codes[r]=(g,v)
            value[g,v]=d
        assert len(value)==F and all(t not in value for t in map(tag,range(B)))
        for i in range(N):
            b=i//V
            for raw in (0,1):
                for r in range(F):
                    l=codes[r^(1<<i)]
                    R=codes[r]
                    assert value[l]^value[R]==X[i]
                    per_i[i][raw^1][l]+=H
                    remain=H
                    if r==0:
                        assert value[l]==X[i]
                        for z in range(B):
                            if z!=b:
                                per_i[i][raw][tag(z)]+=u
                                remain-=u
                    per_i[i][raw][R]+=remain
                    seen+=1
    D=2*f.size*F*H
    for left,right in per_i:
        assert left.total()==D==right.total()
        assert left==per_i[0][0] and right==per_i[0][1]
    print('binary e,N,V,U,blocks,degree slots,exposure,correction',f.m,N,V,U,B,H,c,u)
    print('ordinary tuples checked, exact named marginal support, weighted seeds per target',
          seen,len(per_i[0][0]),D)
    print('merged dummy marker counts', [per_i[0][0][tag(j)] for j in range(B)])

if __name__=='__main__':
    assert __debug__
    main()
