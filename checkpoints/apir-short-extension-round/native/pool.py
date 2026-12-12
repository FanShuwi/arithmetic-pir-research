"""Exact counts for the tuple sampler and signed union slots.
Subset enumeration below is solely for independent small-instance verification.
All exponentiation here is public-integer arithmetic, distinct from black-box gates.
"""
from collections import Counter
from fractions import Fraction
from math import prod
from itertools import combinations,product
from functools import lru_cache
from merge import Binary,degree,primitive


def divisors(n):
    return [j for j in range(1,n+1) if n%j==0]


def exact(p,limit):
    M={}
    for i in range(1,limit+1):
        M[i]=p**i-sum(v for j,v in M.items() if not i%j)
    return M


def build(p,D,R,K,N):
    t=len(R)
    T=K-t-1
    L=1<<(N-1).bit_length()
    A=exact(p**K,D-1)
    M=exact(p,max(R))
    common=prod(M[h] for h in A)*prod(M[r] for r in R)*p**(max(R)*T)
    H=1<<((2*common-1).bit_length())
    c=common*((H+2*common-1)//(2*common))
    assert H//2<=c<=H and T>0
    S={}
    for h in A:
        for w in range(1,t+1):
            for J in combinations(R,w):
                r=J[0]
                C=M[h]*prod(M[j] for j in J)*p**(r*T)
                assert common%C==0
                u=2*L*c*A[h]//C
                assert (N-1)*u<=H and u*C==2*L*c*A[h]
                S[h,J]=C,u,(-1)**(w+1)
    return M,A,L,S,H,c


def counts_test():
    for p,D,R in [(2,3,(3,4,5)),(2,4,(4,5,6)),(3,3,(3,5)),(2,9,(9,11,17,19)),(5,2,(2,3,11))]:
        N=5; K=N+2*((N-1).bit_length())+6+max(R)*(len(R)+1)
        M,A,L,S,H,c=build(p,D,R,K,N)
        joint=exact(p**K,160)
        one=exact(p,160)
        rescued=both=0
        for e in range(D,161):
            bad=sum(A[h] for h in A if e%h==0)
            assert bad==sum(joint[h] for h in divisors(e) if h<D)
            per_draw=sum(one[h] for h in divisors(e) if h<D)
            rescued+=int(bad<per_draw**K)
            I=sum(e%r==0 for r in R)
            both+=int(I>=2)
            terms=[v for (h,J),v in S.items() if e%h==0 and all(e%r==0 for r in J)]
            assert sum(z*u*sign for z,u,sign in terms)==2*L*c*bad*int(I>0)
            assert sum(z for z,_,_ in terms)<=p**(e*K)-bad
            assert bad*(1<<N)<=p**(e*K)
        print('p,D,R / degrees tested / joint rescues / two or more divisors',
              p,D,R,161-D,rescued,both)


def graph_test():
    p,D,R,K,N=2,2,(2,3),8,3
    M,A,L,S,H,c=build(p,D,R,K,N)
    small=Binary(2,3)
    cnt=Counter()
    for X in product(range(4),repeat=K):
        g,_=primitive(small,X,D)
        if g is None:cnt['bad']+=1
        elif X[0]<2 and X[1]>=2 and X[2]==0:cnt['positive',g]+=1
        else:cnt['other',g]+=1
    assert cnt['bad']==A[1] and 2*cnt['positive',2]==S[1,(2,)][0]
    assert sum(cnt.values())==4**K
    print('all GF4 tuples classified',4**K,dict(cnt))
    # Actual joint messages for each extension. Use a 3-record binary mask
    # protocol with arbitrary native inputs. Verify all native basis columns.
    # Type, role and tag are present in the actual four-coordinate interface.
    for e,poly in [(2,3),(3,3),(5,5),(6,3)]:
        F=Binary(e,poly)
        def pack(g,z):
            return tuple([g]+[(z>>j&1)^F.mul(g,z>>(j+1)&1) for j in (0,2,4)])
        def marker(i):
            # The unused answer shares a physical code with record zero.
            j=max(0,i)
            return 0,j&1,j>>1,0
        @lru_cache(None)
        def answer(Q):
            g=Q[0]
            unit=lambda j:tuple(int(j==s) for s in range(N))
            if g==0:return unit(Q[1]+2*Q[2]),unit(-1)
            w=F.mul(g,g)^g
            assert w
            a=0
            for j,v in enumerate(Q[1:]):
                b=F.mul(F.mul(v,v)^v,F.power(w,F.size-2))
                a0=v^F.mul(g,b)
                assert a0 in (0,1) and b in (0,1)
                a|=(a0+2*b)<<(2*j)
            assert pack(g,a)==Q
            return tuple(a>>l&1 for l in range(3)),unit((a>>3)&3) if not a>>5 else unit(-1)
        def test(i,naive=False):
            laws=[Counter(),Counter()]
            one=exact(2,e)
            good=[g for g in range(F.size) if g>=2]
            # At D=2 the merge step chooses the first non-prime element.
            total_each=sum(2**k*F.size**(K-1-k) for k in range(K))
            plan={g:[] for g in good}
            for (h,J),(C,u,sign) in S.items():
                if any(e%r for r in J) or naive and len(J)>1:continue
                for g in good:
                    if degree(F,g,e)==J[0]:
                        assert C%one[J[0]]==0
                        plan[g].append((C//one[J[0]],u,sign))
            unit=tuple(int(i==j) for j in range(N))
            copies=A[1]*(1<<N)*L*2
            for a,b,t in [(i,i,2*c-H),(i,-1,H-c),(-1,i,H-c)]:
                assert answer(marker(a if a==i else b))[0]==unit
                laws[0][marker(a)]+=copies*t
                laws[1][marker(b)]+=copies*t
            for g in good:
                rest=total_each-sum(ct for ct,_,_ in plan[g])
                assert rest>=0
                for ct,u,sign in plan[g]+[(rest,0,0)]:
                    for raw,j in product(range(1<<N),range(L)):
                        left=pack(g,raw+(j<<3))
                        right=pack(g,(raw^(1<<i))+(1<<5))
                        ls,extra=answer(left)
                        assert tuple(x^y for x,y in zip(ls,answer(right)[0]))==unit
                        replacements=[]
                        if j==i and u:
                            replacements=[k for k in range(N) if k!=i] if sign==1 else [i]
                            assert extra==unit
                        assert len(replacements)*u<=H
                        # Both orientations of the two logical roles.
                        for a in [0,1]:
                            laws[a][left]+=ct*H
                            laws[1-a][right]+=ct*(H-len(replacements)*u)
                            for k in replacements:laws[1-a][marker(k)]+=ct*u
            mass=F.size**K*(1<<N)*L*H*2
            assert all(x.total()==mass for x in laws)
            return laws,mass
        for naive in ([True,False] if e==6 else [False]):
            laws=[test(i,naive) for i in range(N)]
            tv=[]
            for side in [0,1]:
                assert len({mass for _,mass in laws})==1
                tv.append(max(Fraction((a[side]-b[side]).total(),mass)
                              for a,mass in laws for b,_ in laws))
            covered=any(e%r==0 for r in R)
            expected=0 if covered and not naive else Fraction(c*A[1],H*F.size**K)
            assert tv==[expected,expected]
            print('degree / omitted overlap / named support / TV',e,naive,len(+laws[0][0][0]),*tv)


if __name__=='__main__':
    graph_test()
    counts_test()
