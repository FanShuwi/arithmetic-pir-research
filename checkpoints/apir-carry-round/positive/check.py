"""True dyadic moment edges; solve the two selector systems independently over Q(omega)."""
from math import comb, gcd
from sympy import Matrix
def plus(x,y): return (x[0]+y[0],x[1]+y[1])
def times(x,y): return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]-x[1]*y[1])
def scale(c,x): return (c*x[0],c*x[1])
def sums(vals):
    t=(0,0)
    for v in vals: t=plus(t,v)
    return t
def power(x,n):
    out=(1,0)
    while n:
        if n%2: out=times(x,out)
        x=times(x,x); n//=2
    return out
def subs(s):
    a=s
    while True:
        yield a
        if not a: break
        a=(a-1)&s
def solve(p,t,l,r):
    omega=(-1,0) if p==2 else (0,1)
    delta=plus((1,0),scale(-1,omega))
    D=power(delta,t)
    M=[]; b=[]
    for v in range(t+1):
        c=[(comb(v,j),0) for j in range(l+1)]
        c+= [scale(comb(v,j),power(omega,v)) for j in range(r+1)]
        M.extend([[x for a,b0 in c for x in (a,-b0)],
                  [x for a,b0 in c for x in (b0,a-b0)]])
        b.extend(D if v==t else (0,0))
    out=Matrix(M).inv()*Matrix(b)
    assert all(v.q==1 for v in out)
    coeff=[(int(out[j]),int(out[j+1])) for j in range(0,len(out),2)]
    P,Q=coeff[:l+1],coeff[l+1:]
    assert P[-1]!=(0,0) and Q[-1]!=(0,0)
    def at(F,J): return sums(scale(comb(J,h),c) for h,c in enumerate(F))
    for J in range(t+1):
        value=plus(at(P,J),times(power(omega,J),at(Q,J)))
        assert value==(D if J==t else (0,0))
    return omega,D,P,Q
blocks=[(1<<j)|(1<<(5+(j%2))) for j in range(5)]
blocks[2]|=1<<6
t=len(blocks); n=7; N=2**n
U=[0]
for g in blocks: U +=[g|s for s in U]
coords=sorted(set(s for b in blocks for s in subs(b)))
m=1<<len(coords).bit_length()
assert U[-1]==N-1
def access(addr,c,z):
    rep={u:(v+c)%m for u,v in addr.items()}
    total=0
    for g in blocks:
        ones=z&g
        total+=sum(((-1)**w.bit_count())*rep[w|ones] for w in subs(g^ones))
    return total
def menu(F):
    out={}
    for s,u in enumerate(U):
        if s.bit_count()<len(F):
            out[u]=plus(out.get(u,(0,0)),F[s.bit_count()])
    return {u:c for u,c in out.items() if c!=(0,0)}
def evaluate(tbl,w):
    return sums(c for u,c in tbl.items() if not u&w)
def walsh(tbl):
    v=[evaluate(tbl,w) for w in range(N)]
    return [sums(scale((-1)**((w&freq).bit_count()),x) for w,x in enumerate(v)) for freq in range(N)]
def upper_frequency_certificate(F,tbl):
    d=len(F)-1
    forced=set()
    for idx,u in enumerate(U):
        if idx.bit_count()!=d: continue
        for freq in subs(u):
            if (freq&31)==idx:
                assert freq not in forced
                forced.add(freq)
    wt=walsh(tbl)
    assert all(wt[freq] == scale(2**(n-U[freq&31].bit_count()),F[-1]) for freq in forced)
    return len(forced),sum(x!=(0,0) for x in wt)
pools={}
for p in (2,3):
    omega,D,P,Q=solve(p,t,1,3)
    p0,p1=menu(P),menu(Q)
    pools[p]=(omega,D,p0,p1)
    print('prime',p,'role degrees',len(P)-1,len(Q)-1,
          'target scale coordinates',D,'gcd',gcd(*D))
    for F,rows in ((P,p0),(Q,p1)):
        print('  binomial coefficients',F,'full-key rows',sum(2**u.bit_count() for u in rows),
              '(forced Walsh, actual Walsh)',upper_frequency_certificate(F,rows))
# Eliminate the phase on w and w xor 1, independent of simulated addresses.
omega,D,l,r=pools[3]
bit=1
def matches(w): return sum(not(w&b) for b in blocks)
assert all(evaluate(f,w)!=(0,0) for f in (l,r) for w in range(1,N))
pair=[]
for w in range(N):
    v=w^bit
    phase=power(omega,(matches(w)-matches(v))%3)
    pair.append(plus(times(evaluate(l,w),evaluate(r,v)),
                     scale(-1,times(phase,times(evaluate(r,w),evaluate(l,v))))))
assert [w for w,z in enumerate(pair) if z!=(0,0)]==[0,bit]
spectrum=[sums(scale((-1)**((w&freq).bit_count()),z) for w,z in enumerate(pair)) for freq in range(N)]
assert sum(z!=(0,0) for z in spectrum)>=N//2
print('ternary translated two-point support', [0,bit], 'Walsh rank', sum(z!=(0,0) for z in spectrum))
# Inspect two different genuine moment addresses, the all-high example forces wrap.
addresses=[{u:m-1 for u in coords},{u:(7*u*u+11*u+3)%m for u in coords}]
checked=0; wraps=0; nonzero_cuts=0
for x in addresses:
    for i in range(N):
        y={u:(x[u]+int(not(u&~i)))%m for u in coords}
        c=next(s for s in range(len(coords)+1) if all((x[u]+s)%m!=m-1 for u in coords if not(u&~i)))
        wraps+=any(y[u]<x[u] for u in coords)
        nonzero_cuts+=int(c!=0)
        xi=access(x,c,i)
        for z in range(N):
            J=sum(not((i^z)&u) for u in blocks)
            accum=[]
            for p in (2,3):
                omega,D,l,r=pools[p]
                shift=c if p==3 else 0
                v=access(x,shift,z); vp=access(y,shift,z)
                assert (vp-v-J)%p==0
                out=plus(times(power(omega,v%p),evaluate(l,i^z)),
                         times(power(omega,vp%p),evaluate(r,i^z)))
                out=times(out,power(omega,(-access(x,shift,i))%p))
                assert out==(D if z==i else (0,0))
                if p==3:
                    inv_unit=power((0,-1),(6-(t//2)%6)%6) # unit -omega has order 6
                    out=times(inv_unit,out)
                accum.append(out[0])
            # Here 2^5=32 and 3^floor(5/2)=9.
            assert 2*accum[0]-7*accum[1]==int(i==z)
            checked+=1
print('database bits',n,'actual moment dimensions',len(coords),'m',m,'overlapping masks',blocks)
print('honest seed-target edges',len(addresses)*N,'wrapped',wraps,'nonzero cuts',nonzero_cuts,
      'two-prime integer unit column checks',checked)
