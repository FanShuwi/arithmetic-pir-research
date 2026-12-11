"""Exact cost test and response innovations on the previously archived true cycle."""
from fractions import Fraction
from itertools import combinations, product
from math import comb, isqrt

def actual_cost(n, p, q):
    offset = p*q-1
    lo, hi = offset-1, offset
    while comb(hi,offset) < n:
        hi *= 2
    while hi-lo>1:
        mid = (hi+lo)//2
        if comb(mid,offset)<n:
            lo=mid
        else:
            hi=mid
    u=(p-1).bit_length()*comb(hi,p-1)+(q-1).bit_length()*comb(hi,q-1)
    assert comb(hi-1,offset)<n<=comb(hi,offset)
    return hi,u

def qr_width(n,u):
    # 2 ln 2 < 7/5, hence every equal-width binary PIR must satisfy
    # 5n <= 7 (u+w+1) 2^w.  No floating point arithmetic is used.
    w=0
    while 5*n>7*(u+w+1)*(1<<w):
        w+=1
    return w

def rank(rows):
    basis={}
    for row in rows:
        while row:
            j = row.bit_length()-1
            if j not in basis:
                basis[j]=row
                break
            row ^= basis[j]
    return len(basis)

m=8
labels=tuple(combinations(range(m),5))
pairs=tuple(combinations(range(m),2))
def unpack(a):
    digits=[]
    for _ in pairs:
        a,x=divmod(a,3)
        digits.append(x)
    assert a==0
    return digits

def shifted(a,d,sgn):
    return sum((x+sgn*y)%3 * 3**i for i,(x,y) in enumerate(zip(unpack(a),d)))

def slot_image(seed,d):
    g=3**len(pairs)
    limit=1<<(g-1).bit_length()
    a=seed%g
    orbit=[a,shifted(a,d,1),shifted(a,d,2)]
    pos=orbit.index(min(orbit))
    orbit=orbit[pos:]+orbit[:pos]
    groups=[[u]+([u+g] if u+g<limit else []) for u in orbit]
    cycle=sum(groups,[])
    return cycle[(cycle.index(seed)+max(map(len,groups)))%len(cycle)]%g

def endpoint_rows(endpoint):
    x,y=endpoint
    tern=unpack(y)
    rows=[]
    for p,order in [(2,2),(3,1)]:
        residues=[]
        for s in labels:
            s=set(s)
            value=(sum((x>>i)&1 for i in s)%2 if p==2 else
                   sum(z for pair,z in zip(pairs,tern) if set(pair)<=s)%3)
            residues.append(value)
        for k in range((p-1).bit_length()):
            for j in range(order+1):
                for key in combinations(range(m),j):
                    rows.append(sum(1<<v for v,s in enumerate(labels)
                                    if (residues[v]>>k)&1 and set(key)<=set(s)))
    assert len(rows)==55
    return rows

def shared_cycle():
    # Same eight previously archived genuine witnesses; no search over partners.
    from pathlib import Path
    witness=Path(__file__).with_name('cycle.tsv').read_text().splitlines()
    states={}
    reused={}
    quality=[]
    for line in witness:
        i,l0,seed,r0,r1=map(int,line.split())
        s=set(labels[i])
        d=[int(set(pair)<=s) for pair in pairs]
        left=(l0,seed%(3**len(pairs)))
        right=(r0,r1)
        assert slot_image(seed,d)==r1 and l0^sum(1<<j for j in s)==r0
        vecs=[]
        for side,q in enumerate((left,right)):
            if (side,q) not in states:
                states[side,q]=endpoint_rows(q)
            reused[side,q]=reused.get((side,q),0)+1
            vecs.append(states[side,q])
        a,b=map(rank,vecs)
        joint=rank(vecs[0]+vecs[1])
        assert rank(vecs[0]+vecs[1]+[1<<i])==joint
        v=Fraction((1<<(joint-a))+(1<<(joint-b)),2)
        known=(rank(vecs[0]+[1<<i])==a, rank(vecs[1]+[1<<i])==b)
        quality.append((i,a,b,joint,known,v))
    assert len(states)==8 and set(reused.values())=={2}
    print('published cycle, shared functions (index, ranks L/R/joint, locally known L/R, conditional alphabet mean):')
    for i,a,b,j,(kl,kr),v in quality:
        print(i,a,b,j,int(kl),int(kr),str(v))
    print('cycle mean inverse conditional alphabet:',sum(Fraction(1,v) for *_,v in quality)/8)

def binary_control():
    # On a tiny broadcast-free dot product, enumerate the true edge attainable pairs.
    n=3
    def answer(q,x):return (q&x).bit_count()%2
    for i in range(n):
        harmonic=0
        for q in range(1<<n):
            pairs=[(answer(q,x),answer(q^(1<<i),x)) for x in range(1<<n)]
            support=set(pairs)
            assert all((a^b)==((x>>i)&1) for x,(a,b) in enumerate(pairs))
            total=sum(sum(u==a for u,_ in support)+sum(y==b for _,y in support) for a,b in pairs)
            v=Fraction(total,2*len(pairs))
            harmonic+=1/v
        assert harmonic/(1<<n)==Fraction(13,24)
    print('three-bit dot product exact harmonic profile = 13/24 at each target')

if __name__=='__main__':
    n=1<<511
    b=n.bit_length()
    assert isqrt(b//b.bit_length())==7
    # Public next primes at this single parameter: 7,11; no prime sweep.
    m_big,u=actual_cost(n,7,11)
    w=qr_width(n,u)
    assert (m_big,w)==(3115,415)
    assert n<(1<<((1<<(11-1))-1)) # rho < 3/2 by the archived girth bound
    print('explicit v0.1.5 N=2^511 m/U/min equal F2 width:',m_big,u,w,'; endpoint cover < 3/2')
    n2=comb(20,5)
    s=max(2,isqrt(n2.bit_length()//n2.bit_length().bit_length()))
    assert s==2
    m_small,u=actual_cost(n2,2,3)
    print('explicit v0.1.5 N=15504 m/U/min equal F2 width:',m_small,u,qr_width(n2,u))
    binary_control()
    shared_cycle()
