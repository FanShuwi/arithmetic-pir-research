"""Check formal whole-column errors, local projections in odd characteristic, and sizes."""
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb, prod

def subsets(v):
    j=v
    while True:
        yield j
        if j==0:return
        j=(j-1)&v

def poly(d,t):
    s=2*t+1
    def maj(i,b,j):
        v=((1<<(2*j+1))-1)<<(i*s+b)
        c=Counter()
        for u in subsets(v):
            a=u.bit_count()
            if a>=j+1:c[u]=(-1)**(a-j-1)*comb(a-1,j)
        return c
    @cache
    def rec(i,b,l):
        if i==d:return {0:1}
        o=Counter()
        for j in range(l+1):
            m=maj(i,b,j)
            if j:m.subtract(maj(i,b,j-1))
            for z,c in rec(i+1,b+2*j,l-j).items():
                for y,e in m.items():
                    assert y&z==0
                    o[y|z]+=c*e
        return {z:a for z,a in o.items() if a}
    P=rec(0,0,t)
    deg=max(v.bit_count() for v in P)
    assert deg<=d+2*t
    # Expand formally over Z. y_i^l becomes one copy of that bit if l>0.
    S=Counter()
    for v,a in P.items():
        for u in subsets(v):
            y=sum((1<<j) for j in range(d) if ((v^u)>>(j*s))&((1<<s)-1))
            S[u,y]+=a
    S={k:c for k,c in S.items() if c}
    assert {y:v for (u,y),v in S.items() if not u}=={(1<<d)-1:1}
    for (u,y),c in S.items():
        hits=sum(any((u>>(j*s+i))&1 for j in range(d)) for i in range(s))
        assert not u or hits>=t+1
        assert u.bit_count()+y.bit_count()<=d+2*t
    print('d t s',d,t,s,'terms',len(P),'degree',deg,'expanded',len(S))
    return P,S

def test_step(P,S,p):
    # d=2, s=3, r=6. Pick projections of (h0*h1),(h1*h1),(h0*h0).
    M=p+1
    slots=list(product(range(M+1),repeat=2))
    pairs=[(0,1),(1,1),(0,0)]
    pi=[(M,a+p*b) for a,b in pairs]
    def mul(x,y):
        d=Counter()
        for (i,j),a in x.items():
            for (g,f),b in y.items():
                if i+g<=M and j+f<=M:d[i+g,j+f]+=a*b
        return {k:a%p for k,a in d.items() if a%p}
    def combine(x,y,c=1):
        return {k:(x.get(k,0)+c*y.get(k,0))%p for k in set(x)|set(y)}
    one={(0,0):1}
    count=0
    for h in product(range(p),repeat=2):
        L={(0,0):1,(1,0):-h[0],(1,1):-h[1]}
        Q={(i,j):comb(i,j)*h[0]**(i-j)*h[1]**j%p for i in range(M+1)
           for j in range(i+1)}
        assert mul(L,Q)==one
        for key,(i,j) in zip(pi,pairs):assert Q[key]==h[i]*h[j]%p
        for y in product(range(2),repeat=2):
            left=[{k:((3*a+b*b+1+j*a*b+j+b)%p if k!=(0,0) else y[j])
                   for k in slots for a,b in [k]} for j in range(2)]
            z=(1-y[0],1-y[1])
            right=[combine(A,Q,c) for A,c in zip(left,[z[i]-y[i] for i in range(2)])]
            def calc(arr,bits):
                for j,a in enumerate(arr):
                    assert a[0,0]==bits[j]
                    for v in a.values():
                        assert sum((1<<k)*((v>>k)&1) for k in range((p-1).bit_length()))%p==v
                Is=[combine({(0,0):b},mul(L,A),-1) for b,A in zip(bits,arr)]
                prodI=[one,Is[0],Is[1],mul(*Is)]
                mask=[one,arr[0],arr[1],mul(*arr)]
                full=[[mul(Q,v).get(k,0) for k in pi] for v in prodI]
                # Independently expand a touched slot into H_00, H_10 and H_11.
                parts=[[0]*3 for i in range(4)]
                parts[0]=[Q[k] for k in pi]
                for i in (1,2):parts[i]=[-mask[i].get(k,0) for k in pi]
                for j,(v,w) in enumerate(pi):
                    parts[3][j]=(mask[3].get((v,w),0)-h[0]*mask[3].get((v-1,w),0)
                                 -h[1]*mask[3].get((v-1,w-1),0))
                def value(table,sel):
                    return prod(table[((sel>>i)&1)+2*((sel>>(3+i))&1)][i] for i in range(3))
                inv=sum(c*value(full,u) for u,c in P.items())%p
                new=-sum(c*value(parts,u)*prod(bits[i] for i in range(2) if v>>i&1)
                         for (u,v),c in S.items() if u)%p
                old=prod(bits)*prod(h[i]*h[j] for i,j in pairs)%p
                assert new==(old-inv)%p
                return old,new,inv
            a,b,c=calc(left,y)
            d,e,f=calc(right,z)
            assert c==f and (a-d-b+e)%p==0
            count+=1
    print('prime',p,'one-step comparisons',count,'slots',len(slots),'mask-degree bound',4)

def size(p,e,u,m,r,D):
    K=1;bits=(p-1).bit_length();a,b=r,D;j=0
    while r>1:
        t=(r//2-1)//2;B=1
        while B<=(m-1)*K:B*=p
        M=(B+1)*K
        P=(M+1)*((m-1)*M+1)
        r-=t+1;D+=2*t;K=max(K,D-1)
        u*=1+bits*(P-1);j+=1
    assert D<=b+2*(a-1)
    V=K+1+(m-1)*K*(K+1)//2
    width=(p**e-1).bit_length()
    print('p e steps',p,e,j,'D K',D,K,'per-site upload bits',u,'reply words',V,
          'width',width,'reply-as-words raw total bits',2*u+2*V*width)

if __name__=='__main__':
    for d,t in [(1,0),(3,1),(4,2),(3,3),(8,2)]:poly(d,t)
    P,S=poly(2,1)
    for p in (3,5):test_step(P,S,p)
    size(3,2,2,2,6,2)
    size(7,1,66,6,2,7)
