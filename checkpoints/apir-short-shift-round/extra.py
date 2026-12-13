"""Redundant, nonlinear recoding and a two-run conditioning check. Python 3.10+."""
from adaptive import data, plan, output, dot, span, dim, outer, points
from collections import Counter
from itertools import product
from fractions import Fraction as F
from math import log2, fsum, log

def extend(x):
    return x | (int((x&3)==3)<<7) | (int((x&12)==12)<<8)

valid = {data(Y)&127:Y for Y in range(512) if data(Y)==extend(data(Y)&127)}
assert len(valid)==128 and any(valid[x]^valid[z]!=valid[x^z] for x,z in product(valid,repeat=2))
assert len(span(valid.values()))>len(valid) and 0 in valid.values()

def private():
    counts=Counter()
    for X,Y in valid.items():
        ref=None
        for x in range(7):
            L,R=Counter(),Counter()
            fail=0
            for u,full in product(points,(0,1)):
                b=Y&1
                P,A,B,D=plan(x,b,u,full)
                left=output(A,Y)
                right=output(B,Y)
                mult=63 if full else 1
                L[b,u,full,left]+=mult
                R[P[:2],full,right]+=mult
                if full:
                    assert dot(D,left+(right<<3))==((X>>x)&1)
                else:
                    fail+=sum(g!=((X>>x)&1) for g in (0,1))
                counts[1+4+7+len(A)+len(B)]+=mult
            assert F(fail,2*sum(L.values()))==F(1,128)
            if ref is None:ref=L,R
            assert (L,R)==ref
    print('N=7 valid arrays',len(valid),'span dimension',dim(span(valid.values())),
          'redundancy bits 2, error=1/128 TV=0,0')
    print('weighted tape counts by total bits',sorted(counts.items()))

def entropy(P):
    return -fsum((v/P.total())*log2(v/P.total()) for v in P.values())

def kl(P,Q):
    return fsum((v/P.total())*log2((v*Q.total())/(P.total()*Q[k])) for k,v in P.items())

def tv(P,Q):
    m,n=P.total(),Q.total()
    return F(sum(abs(n*P[k]-m*Q[k]) for k in P.keys()|Q.keys()),2*m*n)

def independent(P,Q):
    return Counter({(a,b):p*q for a,p in P.items() for b,q in Q.items()})

def pairs():
    # Condition on first row. Then directions only depend on the fixed first bit.
    checks=broken=disjoint=refined=0
    peak=F(0)
    for prefix,x in product(range(8),range(7)):
        Q=list(range(prefix,512,8))
        P=[y for y in Q if y in valid.values()]
        if not P:continue
        deficit=log2(len(Q)/len(P))
        entries=[]
        for u,full in product(points,(0,1)):
            plane,L,R,_=plan(x,prefix&1,u,full)
            # New tests after restriction, then a whole row and column exposure.
            S=span(t>>3 for t in L+R)
            H=span(t>>3 for t in
                  ([outer(u,j) for j in (1,2,4)]+
                   [outer(j,v) for j in (1,2,4) for v in plane[:(2 if full else 1)]]))
            assert S<=H
            p=tuple(output(L+R,y) for y in P)
            q=tuple(output(L+R,y) for y in Q)
            entries.append((S,H,p,q,Counter(p),Counter(q)))
        for i,j in product(range(14),repeat=2):
            S,H,p,q,C,D=entries[i]
            T,J,p1,q1,C1,D1=entries[j]
            common=Counter(zip(p,p1))
            amb=Counter(zip(q,q1))
            div=kl(common,amb)
            assert -1e-10<=div<=deficit+1e-10
            assert div>=max(kl(C,D),kl(C1,D1))-1e-10
            checks+=1
            if len(S&T)==1:
                assert independent(D,D1)==Counter({k:v*len(Q) for k,v in amb.items()})
                d=tv(common,independent(C,C1))
                bound=tv(common,amb)+tv(C,D)+tv(C1,D1)
                assert d<=bound
                assert float(bound)**2 <= 9*log(2)*div/2+1e-9
                disjoint+=1
                if d:broken+=1
                peak=max(peak,d)
            if not (x==0 or (i%2==j%2==0)):continue
            whole=span(H|J)
            # Build the actual refined cells without enumerating arbitrary bases.
            forms=[]
            for f in sorted(whole):
                if f not in span(forms):forms.append(f)
            labels=Counter(output(forms,y>>3) for y in P)
            lost=dim(whole)-entropy(labels)
            assert div<=lost+1e-10
            newdef=fsum(v/len(P)*log2((64>>dim(whole))/v) for v in labels.values())
            assert abs(deficit-newdef-lost)<1e-9
            refined+=1
    assert broken and disjoint>broken
    print('paired tests',checks,'disjoint',disjoint,'dependent among disjoint',broken,
          'maximum disjoint TV',str(peak))
    print('refinement and entropy chain checks',refined)

if __name__=='__main__':
    private()
    pairs()
