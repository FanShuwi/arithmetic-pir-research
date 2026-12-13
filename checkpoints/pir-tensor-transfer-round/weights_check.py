"""Exact checks of WEIGHTS `3-6 (small scales outside the theorem's constants)."""
from fractions import Fraction as Q
from itertools import product
from math import comb,prod
from collections import Counter


def cube(n):
    return range(1<<n)


def independent_signs(k):
    # Three possible common trials and all allowed sign lists.
    z=list(product((-1,1),repeat=k-1))
    allsigns=[a+(prod(a),) for a in z]
    checks=0
    for t in product(range(3),repeat=k):
        score=sum(prod(s[t[j]][j] for j in range(k))
                  for s in product(allsigns,repeat=3))
        checks+=len(allsigns)**3
        assert score==(len(allsigns)**3 if len(set(t))==1 else 0)
    print('k',k,'sign products checked',checks)


def brief(x):
    # Avoid printing huge denominators. The check itself is exact.
    return '['+str((x*10**6)//1)+', '+str((x*10**6)//1+1)+')e-6'


def trials(k):
    # For each role an active site has density 1 or 2^k. The other density
    # is the density of an event on k independent uniform signs.
    # Correlate these events across roles and condition on two fixed signs.
    assert k in (2,3)
    L,gamma=32,Q(1,1<<15)
    b=1<<k
    root=1<<(6//k)
    n=k+3
    assert root**k==2*L
    scale=[1,b]
    count=[2*L*h for h in scale]
    # Smaller scales can never qualify at role zero. We keep all smaller
    # and intermediate dyadic scales for the other roles in the second test.
    # For dyadic lambda with 2L lambda not a k-th power, the general real
    # formula can be tested by discarding globally unused first-role scales (first check)
    # or slightly increasing multiplicities to the next k-th power (second).
    for variant in range(2):
        if variant==0:
            pairs=list(zip(map(Q,scale),count))
        else:
            pairs=[]
            for j in range(-6,k+1):
                h=Q(2)**j
                c=1
                while c**k<2*L*h:c+=1
                pairs.append((h,c**k))
        bases={}
        for h,c in pairs:
            u=1
            while u**k<c:u+=1
            assert u**k==c
            bases[h]=u
        # Common x lives in positions 0 and 1. Test a flat site, a site
        # exposed by both positions, one fully hidden and two others.
        modes=[0,(1<<k)-1,((1<<k)-1)<<2,((1<<k)-1)<<1,
               1+(((1<<(k-1))-1)<<2)]
        def nu(v,y):return 1 if v==0 else b*int(v&y==0)
        for v in modes:
            assert sum(nu(v,y) for y in cube(n))==1<<n
        def sign(y):
            # Both signs occur even when conditioned on any surviving tuple.
            return (-1)**int((y>>(n-1)&1) and (y>>(n-2)&1))
        align=after=bad_total=nonzero=discard=negative=before=0
        for x in cube(2):
            Y=[y for y in cube(n) if y%4==x]
            hs={v:Q(sum(nu(v,y) for y in Y),len(Y)) for v in modes}
            # Precompute conditional trial probabilities.
            probs={}
            for j,h,v,y in product(range(k),bases,modes,Y):
                m=nu(v,y)
                ok=(m==h) if j==0 else (h/L<=m<=2*L*h)
                probs[j,h,v,y]=Q((1 if m==1 else 2),bases[h])*gamma if ok and hs[v]<=2 else Q(0)
            for V in product(modes,repeat=k):
                if any(hs[v]>2 for v in V):
                    discard+=1
                    continue
                no={}
                joint={}
                for h,c in pairs:
                    # Same trial across roles, separate marking coins.
                    rates=[[probs[j,h,v,y] for j,v in enumerate(V)] for y in Y]
                    no[h]=sum(prod(1-p for p in r) for r in rates)/len(Y)
                    joint[h]=sum(sign(y)*prod(r) for y,r in zip(Y,rates))/len(Y)
                    assert 0<no[h]<=1
                desired=Q(0)
                for y in Y:
                    vals=[nu(v,y) for v in V]
                    if all(vals):
                        v0=prod(1 if m==1 else 2 for m in vals)
                        desired+=Q(sign(y)*v0,len(Y))
                        if sign(y)<0:negative+=1
                raw=sum(joint[h]*c for h,c in pairs)
                assert raw==desired*gamma**k
                active=prod(no[h]**c for h,c in pairs)
                actual=sum(joint[h]*c*active/no[h] for h,c in pairs)
                # Direct weighted union estimate, using true expectations.
                block=sum(c*(1-no[h]) for h,c in pairs)
                abs_mass=sum(prod(probs[j,h,v,y] for j,v in enumerate(V))*c
                             for h,c in pairs for y in Y)/len(Y)
                assert abs(actual-raw)<=abs_mass*block
                assert block<=k*16*gamma*L**2
                if actual!=raw:bad_total+=1
                nonzero+=int(raw!=0)
                before+=desired
                align+=raw
                after+=actual
        assert align==before*gamma**k and negative>0 and bad_total>0 and discard>0
        print('k',k,'trial groups',len(pairs),'filtered tuples',discard,
              'nonzero alignments',nonzero,'with collision change',bad_total,
              'negative terms',negative,'scaled signed sum',before,
              'after deletion',brief(after/gamma**k))


def pad(k):
    # Deliberately different target-dependent active masses.
    M=5
    T=1<<12
    rho=[Q(j+1,15) for j in range(M)]
    def cap(q):return -((-T*q)//2)
    c=[cap(q) for q in rho]
    c[0]+=T-sum(c)
    prev=None
    counts=[]
    for i in range(9):
        active=[]
        for a in product(range(M),repeat=k):
            P=prod(rho[x] for x in a)*Q((sum((j+1)*x for j,x in enumerate(a))+i)%17,17)
            active.extend([a]*int(P*T/2))
        counts.append(len(active))
        fils=[]
        for j in range(k):
            freq=Counter(a[j] for a in active)
            assert all(c[b]>=freq[b] for b in range(M))
            fils.append([b for b in range(M) for _ in range(c[b]-freq[b])])
        A=active+list(zip(*fils))
        assert len(A)==T
        hist=[Counter(a[j] for a in A) for j in range(k)]
        assert prev is None or hist==prev
        prev=hist
    assert len(set(counts))>1
    print('k',k,'slots per label',T,'active range',min(counts),max(counts),
          'marginal counts',[prev[0][j] for j in range(M)])


def diagonal(N):
    # All M=2^N diagonal sites, no zero rows in any T_i. Regular norm
    # embedding is isometric; flat maximizing sign inputs are much weaker.
    expect=Q(sum(comb(N,j)*abs(2*j-N) for j in range(N+1)),(1<<N)*N)
    assert expect**2<=Q(1,N)
    print('diagonal N',N,'operator score',1,'uniform flat score',expect)


if __name__=='__main__':
    for k in (2,3):
        independent_signs(k)
        trials(k)
        pad(k)
    diagonal(12)
    diagonal(40)
