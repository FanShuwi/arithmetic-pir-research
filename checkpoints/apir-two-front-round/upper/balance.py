"""Check raw-name marginals by orbit class, not by marginalizing the packed bits.
Standard library only. The test polynomials and slot ceilings are tiny calibrations.
"""
from collections import Counter
from fractions import Fraction
from math import prod
from itertools import product


def test(p,Q,E,N,valid=1,allcount=1):
    masks=1<<N
    assert Q>=N and 0<valid<=allcount and allcount&(allcount-1)==0
    F,A=allcount*masks,valid*masks
    M={}; R={}; s={}
    for j in range(1,2*E+1):
        M[j]=p**j-sum(v for d,v in M.items() if j%d==0)
        B=sum(v for d,v in M.items() if j%d==0 and d<Q)
        R[j]=F*B+(F-A)*(p**j-B)
        if j<=E:
            s[j]=(R[j] if j>=Q else 0)-sum(v for d,v in s.items() if j%d==0)
    G=prod(A*M[d] for d in range(Q,E+1))
    H=1<<((2*G-1).bit_length()); c=-(-H//(2*G))*G
    assert H//2<=c<=H
    failure=lambda i:[((0,i),(0,i),2*c-H),
                      ((0,i),(0,-1),H-c),((0,-1),(0,i),H-c)]
    def slots(i,d):
        u=0 if d>E else c*abs(s[d])//(A*M[d])
        if d<=E:assert u*A*M[d]==c*abs(s[d])
        L=[]
        if d<=E and s[d]<0:
            L.append(((0,i),(0,i),u))
        elif d<=E and s[d]>0:
            for j in range(N):
                if i==j:continue
                L.extend([((0,j),(1,i),u),((1,i),(0,j),u),
                          ((1,j),(1,j),(N-1)*u)])
        L.append(((1,-1),(1,-1),H-sum(v for _,_,v in L)))
        assert min(z[2] for z in L)>=0
        return L
    # Labels (g, packed value) for a fixed good g are injectively named
    # by the unpadded bit strings, as verified by the separate Moore test.
    # Thus it is enough to keep each good g fixed, then use multiplicities
    # M[d] when accumulating actual explicit names.
    masks_to_rows={x:tuple((x>>j)&1 for j in range(N)) for x in range(masks)}
    def verify(i,left,right,r):
        if left[0] and right[0]:
            l=masks_to_rows[r]; m=masks_to_rows[r^(1<<i)]
            assert [(m[i]-l[i])*(v-u) for u,v in zip(l,m)]==[int(j==i) for j in range(N)]
        else:
            assert i in (left[1],right[1])
    packed_cases=0
    def experiment(i,e):
        nonlocal packed_cases
        out=[Counter(),Counter()]
        for d in range(1,e+1):
            if e%d:continue
            failed=F if d<Q else F-A
            for l,r,mul in failure(i):
                verify(i,l,r,None)
                for side,u in enumerate((l,r)):
                    out[side][('explicit',u[1])]+=failed*mul*M[d]
            if d<Q:continue
            for l,r,mul in slots(i,d):
                for x in range(masks):
                    verify(i,l,r,x)
                    packed_cases+=1
                    for side,u in enumerate((l,r)):
                        if u[0]:
                            key=('packed',d,x^(side<<i),u[1])
                        else:
                            key=('explicit',u[1])
                        out[side][key]+=mul*valid*M[d]
        return out
    tail=[]
    for e in range(1,2*E+1):
        results=[experiment(i,e) for i in range(N)]
        expected=abs(c*(R[e]-sum(s[d] for d in s if e%d==0)))
        for side in range(2):
            u=results[0][side]
            assert u.total()==p**e*H*F
            for i in range(1,N):
                v=results[i][side]
                assert all(u[k]==v[k] for k in u.keys()|v.keys() if k[0]=='packed')
                assert (u-v).total()==(v-u).total()==expected
                if Q<=e<=E:
                    assert not expected and u==v
        if e>E:tail.append(Fraction(expected,p**e*H*F))
    u=max(tail)
    assert u<=Fraction(1,2**N)
    gap=(u.denominator//u.numerator).bit_length()-1 if u else 'infinity'
    print('p,Q,E,N,valid ratio',p,Q,E,N,Fraction(valid,allcount),
          'slot bits',H.bit_length()-1,'negative degrees',[d for d,x in s.items() if x<0],
          'weighted cases',packed_cases,'tail TV <= 2^(-k) with k',gap)
    if (p,Q,E,N,valid,allcount)==(3,3,12,2,1,1):
        assert s[12]==-9*F
        print('d=12 explicit before correction',R[12]//F,
              'overlap excess without negative term',-s[12]//F)


if __name__=='__main__':
    assert __debug__
    test(3,3,12,2)
    test(2,5,24,2)
    test(3,5,24,3,(1<<56)-1,1<<56)
    # A size with the actual numeric Q >= 16n and permitted rejection.
    test(2,32,64,3,(1<<56)-1,1<<56)
