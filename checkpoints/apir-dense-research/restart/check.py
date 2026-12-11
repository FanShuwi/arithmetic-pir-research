"""Exact tests of unary private charts and two-sided anchored row transfer."""
from itertools import product, combinations
from math import comb
from random import Random

def bit(v,j):
    return v>>j&1
def sign(x):
    return 1-2*(x%2)
def sub(s):
    t=s
    while True:
        yield t
        if t==0:
            return
        t=(t-1)&s
def cut(xs,M):
    avoid=set(xs)|{(x+1)%M for x in xs}
    return next(c for c in range(M) if c not in avoid)
def rank3(rows):
    basis={}
    for row in rows:
        v=[i%3 for i in row]
        for k in sorted(basis):
            if v[k]:
                c=v[k]; v=[(i-c*j)%3 for i,j in zip(v,basis[k])]
        k=next((i for i,t in enumerate(v) if t),None)
        if k is not None: basis[k]=[a*pow(v[k],-1,3)%3 for a in v]
    return len(basis)

def make(seed,u,n,M,flags):
    alpha=seed[0]; b0,b1,b2=seed[1:]
    left=[]; desc=[]
    c0=cut(b0,M); c1=cut(b1,M)
    rootvals=[bit(alpha,j) for j in range(n)]
    y0=[]
    for j,b in enumerate(b0):
        y0.append((b+rootvals[j]*sign(bit(u,(j+1)%n)))%M)
    left+=y0
    flagvals=[int(b<c0) for b in b0] if flags else []
    rootvals+=flagvals
    parents1=[('r',j) for j in range(n)]+[('f',j) for j in range(n)] if flags else [('r',j) for j in range(n)]
    y1=[]; roots1=[]
    for j,(typ,k) in enumerate(parents1):
        roots1.append(k+(n if typ=='f' else 0))
        X=bit(b0[k],1) if typ=='r' else flagvals[k]
        y1.append((b1[j]+X*sign(bit(u,j%n)))%M)
    left+=y1
    for j,b in enumerate(b2):
        left.append((b+bit(b1[j],2)*sign(bit(u,(j+2)%n)))%M)
    return left, rootvals, roots1

def charts(left,u,n,M,flags,sigma):
    # Each chart coordinate only uses its declared root bit, including flag roots.
    b0=[(left[j]-bit(sigma,j)*sign(bit(u,(j+1)%n)))%M for j in range(n)]
    m=n*(2 if flags else 1)
    b1=[]
    for j in range(m):
        x=bit(b0[j],1) if j<n else bit(sigma,j)
        b1.append((left[n+j]-x*sign(bit(u,j%n)))%M)
    b2=[(left[n+m+j]-bit(b1[j],2)*sign(bit(u,(j+2)%n)))%M for j in range(m)]
    return [sigma%(1<<n),b0,b1,b2]

def root_mask(seed,keep,n,roots1):
    a,*rows=seed
    roots=(list(range(n)),roots1,roots1)
    return [a&(keep% (1<<n))]+[[v if bit(keep,g) else 0 for v,g in zip(row,gs)]
                                                  for row,gs in zip(rows,roots)]

def column_fun(seed,t,n,M):
    a,b0,b1,b2=seed
    c0,c1,c2=(cut(s,M) for s in (b0,b1,b2))
    # Honest-seed column function using ALL raw stages and newly recomputed cuts;
    # this is a deliberately synthetic mixed check, not the asymptotic archived B.
    return (sum(b0)+c0+5)*(sum(b1[::2])+11+c1)*(c2+sum(b2[1::2])+t+1)+sign((a&t).bit_count())*(t+1)

def low(seed,t,n,M,roots1,family):
    return sum(sum(sign((S^T).bit_count())*column_fun(root_mask(seed,T,n,roots1),t,n,M)
                   for T in sub(S)) for S in family)

def local():
    rng=Random(3019); n=3; M=32
    stats=[0,0,0]
    for flags in (False,True):
        m=n*(2 if flags else 1); groups=m
        # K=31 can fail when more than M/2 masks total; ordinary test uses stagewise cuts.
        family=[s for s in range(1<<groups) if (s% (1<<n)).bit_count()<=1 and (s>>n).bit_count()<=1]
        for case in range(5):
            raw=[[rng.choice((0,1,5,13,28,30,31)) for j in range(w)] for w in (n,m,m)]
            seed=[rng.randrange(1<<n),*raw]
            for u in range(1<<n):
                L,rvec,roots=make(seed,u,n,M,flags); r=sum(v<<j for j,v in enumerate(rvec))
                assert charts(L,u,n,M,flags,r)==seed
                fake={j:charts(L,u,n,M,flags,j) for j in family}
                polys={}
                for t in range(1,1<<n):
                    F={j:low(fake[j],t,n,M,roots,family) for j in family}
                    # On the observed chart, the low interaction part is the
                    # downset-valued Boolean polynomial. Off-chart flag guesses are permitted.
                    FF=sum(sum(sign((S^T).bit_count())*F[T] for T in sub(S))
                           for S in family if S&r==S)
                    assert FF==low(seed,t,n,M,roots,family)
                    stats[0]+=1
                    # Seed-root-confined planted example uses arbitrary joint dependence
                    # on all actual raw numbers whose common lineage j is chosen by t.
                    j=t%groups; b=1<<j
                    def exp(sd):
                        z=root_mask(sd,b,n,roots)
                        return (sum(sum(i*i+j+1 for i in row) for row in z[1:])+z[0])%2
                    expected=sign(exp(seed)); estimated=sign(exp(fake[0])) if not r&b else sign(exp(fake[b]))
                    assert expected==estimated
                    polys[t]=expected;stats[1]+=1
                mat=[[sign((w&t).bit_count())*polys[t] for t in polys] for w in range(1<<n)]
                assert rank3(mat)==(1<<n)-1
                if not flags:
                    # Membership in any single global valid-cut class is a subcube,
                    # for every kept full first query including wraps.
                    allseeds={a:charts(L,u,n,M,False,a) for a in range(1<<n)}
                    for c in range(M):
                        good={a for a,s in allseeds.items() if all(c not in (b,(b+1)%M)
                                       for row in s[1:] for b in row)}
                        if good:
                            hull={a for a in allseeds if all(bit(a,j) in {bit(v,j) for v in good}
                                                             for j in range(n))}
                            assert hull==good
                            stats[2]+=1
    print("honest aggregate rows and hypothetical cut recomputations",stats[0],
          "planted high-mode rows",stats[1],"nonempty full-query cut subcubes",stats[2])
    # With no flags, per-target map is bijective, by exhaustive two-layer one-coordinate model.
    ncheck=0
    for i in range(2):
        outs=set()
        for a,p,b in product(range(2),range(8),range(8)):
            u=i^a; y=(p+a*sign(u))%8; yy=(b+bit(p,1)*sign(u))%8
            outs.add((u,y,yy)); ncheck+=1
        assert len(outs)==128
    print("two-stage flag-free exact query bijections",ncheck,"honest edges")
def calibration():
    n=8; origin=1; L=1; pbits=3; cell=12; masks=1<<n; g_m=4; gd=2
    gs=[s for s in range(1<<g_m) if s.bit_count()<=gd]
    tails=range(1<<g_m)
    vv=[v for v in range(masks) if v.bit_count()<=origin]
    all_coords=[]
    for g in gs:
        f=lambda z:sign((z&pbits).bit_count())*int(z&cell==cell)*sign(((z>>4)&g).bit_count())
        spec=[sum(f(z)*sign((z&t).bit_count()) for z in range(masks))%3 for t in range(masks)]
        assert all(v==0 or L<t.bit_count()<=6 for t,v in enumerate(spec))
        for z in tails:
            u=z<<4
            assert all(f(u^v)==0 for v in vv)
        all_coords.append([f(cell|(z<<4)) for z in tails])
    assert rank3(all_coords)==len(gs)==11
    print("archived genuine straight-parent exact F3 chart:",len(gs),"independent inputs;",
          len(tails)*len(vv)*len(gs),"vanishing left chart evaluations; projected right information rank",
          rank3(all_coords))
def cut_degree():
    n=4
    modulus=16
    checks=0
    for prescribed in product((-1,0,1), repeat=n):
        offsets=[{0:1,1:modulus-1,-1:7}[v] for v in prescribed]
        indicators=[]
        for target in range(1<<n):
            raw=[(y-bit(target,j))%modulus for j,y in enumerate(offsets)]
            # Both remaining offset signs and either possible hidden bit stay interior.
            raw += [7+delta for delta in (-1,0,1)]
            selected=all(x not in (0,modulus-1) for x in raw)
            assert selected==all(v==-1 or bit(target,j)==v for j,v in enumerate(prescribed))
            checks+=1
            indicators.append(int(selected))
        if all(v==0 for v in prescribed):
            assert all(sum(indicators[x]*sign((x&t).bit_count()) for x in range(1<<n))%3
                       for t in range(1<<n))
    print("honest zero-cut subcube tests",checks,"point-selector F3 Walsh support",1<<n)
if __name__=='__main__':
    local(); calibration(); cut_degree()
