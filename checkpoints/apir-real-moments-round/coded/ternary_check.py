"""Exact Eisenstein arithmetic, kernel spectra, common cuts and dyadic marginals."""
from itertools import product, combinations
from math import comb

Z=(0,0)
ONE=(1,0)
ROOTS=(ONE,(0,1),(-1,-1))

def add(x,y): return (x[0]+y[0],x[1]+y[1])
def sub(x,y): return (x[0]-y[0],x[1]-y[1])
def scl(x,a): return (x[0]*a,x[1]*a)
def mul(x,y): return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]-x[1]*y[1])
def norm(x): return x[0]*x[0]-x[0]*x[1]+x[1]*x[1]
def isum(xs):
    total=Z
    for x in xs: total=add(total,x)
    return total

def iprod(xs):
    val=ONE
    for x in xs: val=mul(val,x)
    return val

def dot(x,y): return sum(a*b for a,b in zip(x,y))%3

def pmul(a,b):
    p=[Z]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): p[i+j]=add(p[i+j],mul(x,y))
    while len(p)>1 and p[-1]==Z: p.pop()
    return p

def delta(u,v):
    p=[sub(x,y) for x,y in zip(u,v)]
    while p[-1]==Z: p.pop()
    return p

def slot_test():
    vals=(0,0,1,2)
    for x,perm in enumerate(((0,1,2,3),(2,3,0,1))):
        assert sorted(vals[s] for s in perm)==sorted(vals)
        assert all((vals[j]!=vals[perm[j]])==bool(x) for j in range(4))
    for z in range(3):
        for y in range(3):
            fourier=isum(mul(ROOTS[t*y%3], ROOTS[-t*z%3]) for t in range(3))
            assert fourier==scl(ONE,3*(y==z))


def main():
    slot_test()
    k,s,d,D=2,6,1,3
    parent=(1,2,2,2,1,1)
    # Two ternary generators (a,b,a+b) have minimum distance two.
    base=((1,0,1),(0,1,1))
    masks=[tuple(parent[i]*a[i//2]*(1 if i%2==0 else -1)%3 for i in range(s)) for a in base]
    syn=list(product(range(3),repeat=k))
    counts={h:0 for h in syn}
    for u in product(range(3),repeat=s): counts[tuple(dot(a,u) for a in masks)]+=1
    assert set(counts.values())=={3**(s-k)}
    for h in syn[1:]:
        shifted=[(parent[i]+sum(h[j]*masks[j][i] for j in range(k)))%3 for i in range(s)]
        assert shifted.count(0)>d
    ids=(syn[0],syn[1],syn[3],syn[5]); zpolys=[[ROOTS[h[a]] for a in range(k)] for h in ids]
    V=[ONE]
    for i,j in combinations(range(D+1),2): V=pmul(V,delta(zpolys[j],zpolys[i]))
    assert norm(V[-1])==3**comb(D+1,2)
    # Independently sample the full local public flat-product formula at T=7.
    z={h:add(ROOTS[h[0]],scl(ROOTS[h[1]],7)) for h in syn}
    weights={h:scl(iprod(sub(z[ids[j]],z[ids[i]]) for i,j in combinations(range(D+1),2) if r not in (i,j)),(-1)**(D-r)) for r,h in enumerate(ids)}
    vt=iprod(sub(z[ids[j]],z[ids[i]]) for i,j in combinations(range(D+1),2))
    def flat(zz,y): return mul(mul(y,y),sub(scl(zz,3),scl(y,2)))
    def wrap(n): return n%16
    def lift(n,c): return n if n>=c else n+16
    fixtures=([(0,15),(15,0)],[(15,15),(0,0)],[(4,8),(13,11)])
    for pads in fixtures:
        cut=next(t for t in range(9) if all(t not in (v,(v+1)%16) for b in pads for v in b))
        for bit in (0,1):
            g={}
            for h in syn:
                words=[]
                for i in range(k):
                    word=tuple(lift(wrap(v+bit*r),cut) for v,r in zip(pads[i],ROOTS[h[i]]))
                    expected=add(tuple(lift(v,cut) for v in pads[i]),scl(ROOTS[h[i]],bit))
                    assert word==expected
                    words.append(word)
                val=Z
                for sig in syn:
                    q=tuple((x+y)%3 for x,y in zip(h,sig))
                    if q not in weights: continue
                    local=add(mul(ROOTS[sig[0]],words[0]),scl(mul(ROOTS[sig[1]],words[1]),7))
                    val=add(val,mul(weights[q],flat(z[q],local)))
                g[h]=scl(val,3**(s-k))
            assert isum(g.values())==scl(vt,3**s*bit)
            # This compares the full zero Fourier coefficient against the flat target,
            # with all omitted u explicitly accounted for by equal syndrome fibers.
    print(f'4 fair slots for both hidden bit values; all 3x3 ternary Fourier shifts verified.')
    print(f'All {3**s} public points; {3**k} equal fibers. Every one of {3**k-1} nonzero shifts cancels at least {d+1} parent coordinates.')
    print(f'D={D}, polynomial Vandermonde leading coefficient {V[-1]} with norm {norm(V[-1])}.')
    print('All syndromes, two hidden bit values, three actual cyclic-pad fixtures (including wraps), ordinary degree-three flat kernel and its exact constant residual verified.')

if __name__=='__main__': main()
