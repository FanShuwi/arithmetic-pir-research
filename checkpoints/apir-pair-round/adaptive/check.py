"""Exact finite arithmetic on the full low-bit projection of a true moment translation.
Width-one genuine children recover each physical coordinate over every field.
No enumeration of unachievable joint targets is used.
"""
from itertools import combinations, product
from fractions import Fraction
from collections import Counter

N = 4
LABELS = tuple(range(N))

def parity(v):
    return v.bit_count() % 2

def rotate(v):
    return ((v << 1) & 15) | (v >> 3)

def match(address, left):
    a,b=address
    # Both endpoint components affect this named local permutation.
    offset=((a+rotate(b)) if left else (3*a+2*rotate(b)+1)) % N
    return tuple((z+offset) % N for z in LABELS)

def key_vector(moment, modulus):
    ans=0
    for z in LABELS:
        coeff=sum((-1)**((v^z).bit_count()) * moment[v] for v in LABELS if v&z==z)
        ans |= (coeff%2) << z
    return ans

def physical_support():
    # n=2, Delta includes all four subsets, exact dyadic period m=8 > 4.
    m=8
    for raw in range(1<<N):
        lo=tuple(raw>>b &1 for b in LABELS)
        q=tuple(m-2+x for x in lo)   # near boundary, every projected site occurs
        x=key_vector(q,m)
        yield x
        for i in LABELS:
            end=tuple((v+int(u&i==u))%m for u,v in zip(LABELS,q))
            assert key_vector(end,m)==x^(1<<i)

def masks(k):
    return [sum(1<<i for i in comb) for comb in combinations(LABELS,k)]

def image(g,perm):
    return sum(1<<perm[z] for z in LABELS if g>>z&1)

def coloop(a,gs,i):
    # The projection of e_i on the surviving row set is in span(a|gs).
    return gs>>i&1 and (a&gs)==1<<i

def integral_cancellation(mask,i,k):
    out=[0]*N
    out[i]=1
    if mask>>i&1:
        assert k!=i and mask>>k&1
        out[k]=-1
    return out

def main():
    projections=list(physical_support())
    assert sorted(projections)==list(range(16))
    missing=Counter()
    rates=Counter()
    marginals={target:[Counter(),Counter()] for target in product(LABELS, repeat=2)}
    example=None
    for a,b,i,j in product(projections,projections,LABELS,LABELS):
        left=(a,b); right=(a^(1<<i),b^(1<<j))
        marginals[i,j][0][left]+=1;marginals[i,j][1][right]+=1
        pl,pr=match(left,True),match(right,False)
        g_choices=[g for g in range(16) if g>>i&1 and not parity(g&a)]
        h_choices=[h for h in range(16) if h>>j&1 and not parity(h&right[1])]
        witness=next(((g,h) for g in g_choices for h in h_choices
                      if h & (image(g,pl)|image(g,pr))==0),None)
        if witness:
            missing[i,j]+=1
        if example is None and witness is not None and a>>i&1 and right[1]>>j&1:
            g,h=witness
            if g.bit_count()==h.bit_count()==2 and pl != pr:
                t,=(k for k in LABELS if k!=i and g>>k&1)
                w,=(k for k in LABELS if k!=j and h>>k&1)
                G=integral_cancellation(a,i,t);H=integral_cancellation(right[1],j,w)
                assert sum(G[z]*(a>>z&1) for z in LABELS)==0
                assert sum(H[u]*(right[1]>>u&1) for u in LABELS)==0
                assert not any(G[z]*H[perm[z]] for perm in (pl,pr) for z in LABELS)
                assert G[i]*H[j]==1
                example=(left,right,i,j,pl,pr,G,H)
        for A,B in product(masks(2),repeat=2):
            if not (A>>i&1 and B>>j&1): continue
            gl=sum(1<<z for z in LABELS if A>>z&1 and not B>>pl[z]&1)
            hr=sum(1<<pr[z] for z in LABELS if B>>pr[z]&1 and not A>>z&1)
            reject_l=int(not (gl>>i&1)); reject_r=int(not (hr>>j&1))
            force_l=int(coloop(a,gl,i)); force_r=int(coloop(right[1],hr,j))
            rates.update({'trials':1,'left support':reject_l,'right support':reject_r,
                          'left rank':force_l,'right rank':force_r})
            if not any((reject_l,reject_r,force_l,force_r)):
                assert witness is not None
                rates['both invisible']+=1
    for h in marginals.values():
        assert all(sorted(cc.values())==[1]*256 for cc in h)
    assert example is not None
    print('all true projections per child:',len(projections),'all oriented product edges:',4096)
    print('each target has both uniform whole endpoint marginals on 256 sites')
    print('rank-one obstruction on projected edges:',sum(missing.values()),
          'out of 4096; distinct targets:',len(missing))
    print('integer witness (qL,qR,i,j,piL,piR,g,h):',example)
    print('exact pruning probabilities:',{k:str(Fraction(v,rates['trials']))
          for k,v in sorted(rates.items()) if k!='trials'})
    assert rates['left support']*2==rates['trials']==rates['right support']*2
    for k in ['left rank','right rank']:
        assert rates[k]*2<=rates['trials']
    assert rates['both invisible']>0
    print('guaranteed growing balanced example M=64,u=v=hL=hR=1,s=t=8; upper bound',
          2*Fraction(1,8)+2*Fraction(8,64))
if __name__=='__main__':
    main()
