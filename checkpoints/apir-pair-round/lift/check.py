"""Independent pairs, exact signed replies, and complete fair-slot marginals."""
from collections import Counter
from itertools import product
from math import comb

def encode(addr, p):
    return sum(v * p**k for k, v in enumerate(addr))

def digits(value, p, width):
    out = []
    for _ in range(width):
        value, r = divmod(value, p)
        out.append(r)
    return tuple(out)

def slot_edges(p, i, j):
    # Outer b_j = (1,j). Child v_i = (1,i), with its first moment used as tag.
    step = (1, j%p, i, i*j%p)
    G = p**4
    M = 1 << (G-1).bit_length()
    remaining = set(range(G))
    edges = [None]*M
    while remaining:
        start = digits(min(remaining), p, 4)
        orbit = [encode(tuple((v+k*d)%p for v,d in zip(start,step)), p) for k in range(p)]
        for e in orbit:
            remaining.remove(e)
        slots = [list(range(e,M,G)) for e in orbit]
        rot = max(map(len, slots))
        ring = sum(slots, [])
        assert 2*rot <= len(ring)
        for k,s in enumerate(ring):
            t = ring[(k+rot)%len(ring)]
            x,y = digits(s%G,p,4),digits(t%G,p,4)
            scale=(y[0]-x[0])%p
            assert scale and y==tuple((v+scale*d)%p for v,d in zip(x,step))
            edges[s] = (t,x,y)
    assert sorted(t for t,_,_ in edges)==list(range(M))
    return [(x,y) for _,x,y in edges]

def projection(addr,w,p):
    # c_w=(1-w,1). Returns child empty moment, child singleton moment.
    a,b,c,d=addr
    return ((a*(1-w)+b)%p,(c*(1-w)+d)%p)

def gate(p,j):
    # Basis of zero-sum integral rows: e0-e2, e1-e2.
    other=(j+1)%3 if p==3 else (1 if j in (0,2) else 0)
    assert (1+j-other)%p==0
    return [p*(int(j==w)-int(w==other)) for w in range(3)]

def fields(addr,z,w,p):
    empty,singleton=projection(addr,w,p)
    cell=singleton if z else (empty-singleton)%p
    left=[1]+[int(cell==c) for c in range(p)]
    right=[int(cell!=c) for c in range(p)]
    return empty,left+right

def bank_column(addr,z,w,p):
    tag,rows=fields(addr,z,w,p)
    e=(int(w==0)-int(w==2),int(w==1)-int(w==2))
    return {(a,k,c,h):v*int(((tag>>k)&1)==c)*row
            for a,v in enumerate(e) for k in range((p-1).bit_length())
            for c in (0,1) for h,row in enumerate(rows)}

def verify_branch(p):
    sites=list(product(range(p),repeat=4))
    bank={(q,z,w):bank_column(q,z,w,p) for q in sites for z in range(2) for w in range(3)}
    marg=None; checks=edges_count=0
    tagged=[]
    for i in range(2):
        for j in range(3):
            g=gate(p,j)
            es=slot_edges(p,i,j)
            law=Counter(x for x,y in es),Counter(y for x,y in es)
            assert law[0]==law[1]
            if marg is not None: assert law==marg
            marg=law
            tagged.append(es)
            for x,y in es:
                t,_=fields(x,i,j,p);tp,_=fields(y,i,j,p)
                k=next(k for k in range((p-1).bit_length()) if (t^tp)&(1<<k))
                c=(t>>k)&1
                right_target=projection(y,j,p)
                b=(right_target[1] if i else right_target[0]-right_target[1])%p
                for z in range(2):
                    for w in range(3):
                        def diff(e,row):
                            return sum(g[a]*(bank[x,z,w][a,k,e,row]-bank[y,z,w][a,k,e,row])
                                       for a in range(2))
                        # child decoder: left total - left equality - right complement
                        out=diff(c,0)-diff(c,1+b)+diff(1-c,1+p+b)
                        assert out==p*int((i,j)==(z,w))
                        checks+=1
                edges_count+=1
    print("p",p,"target-seed edges",edges_count,"integer column checks",checks,
          "named sites",len(marg[0]),"slot multiplicities",sorted(set(marg[0].values())))
    return tagged

def eleven():
    for a in range(12):
        for b in range(12):
            d2=(comb(a,3)*comb(b,3))%2
            d3=(comb(a,2)*comb(b,2))%3
            h2=(a-3)*(a-7)*(b-3)*(b-7)
            def g(v): return 3*comb(v,3)-12*comb(v,2)+26*v-40
            h3=g(a)*g(b)
            for p,shift,h,scale in [(2,d2,h2,32**2),(3,d3,h3,81**2)]:
                for root in range(p):
                    for lam in range(1,p):
                        for target_root in range(p):
                            end=(target_root+lam)%p
                            for k in range((p-1).bit_length()):
                                sign=((end>>k)&1)-((target_root>>k)&1)
                                if not sign or (a==b==11 and root!=target_root): continue
                                coeff=sign*((((root+lam*shift)%p>>k)&1)-((root>>k)&1))*h
                                assert coeff==scale*int(a==b==11)
    print("two independent eleven-subsets: every 12 x 12 intersection type, both primes, every sign, bit and residue")

if __name__=="__main__":
    arms=[verify_branch(p) for p in (2,3)]
    first=None
    for binary,ternary in zip(*arms):
        left=Counter((s[0],t[0]) for s,t in product(binary,ternary))
        right=Counter((s[1],t[1]) for s,t in product(binary,ternary))
        assert left==right and (first is None or left==first)
        first=left
    print("six independent targets; all",sum(first.values()),"joint seeds per target; complete marginals identical; scales 3-2=1")
    eleven()
