"""Replay a local-specialization compiler. Python standard library; no network."""
from collections import Counter
from itertools import product
from functools import lru_cache

K = 16
one = 1

def digs(x, h=4, base=3):
    return [(x // base**i) % base for i in range(h)]

def enc(z):
    return sum(3**i*(a % 3) for i, a in enumerate(z))

@lru_cache(None)
def plus(x,y): return enc([a+b for a,b in zip(digs(x),digs(y))])
@lru_cache(None)
def minus(x,y): return enc([a-b for a,b in zip(digs(x),digs(y))])

@lru_cache(None)
def times(x,y):
    z = [0]*7
    for i,a in enumerate(digs(x)):
        for j,b in enumerate(digs(y)): z[i+j] += a*b
    # F_3[X]/(X^4 + X + 2)
    for i in (6,5,4):
        z[i-4] -= 2*z[i]
        z[i-3] -= z[i]
    return enc(z[:4])

inv = {x:next(y for y in range(1,81) if times(x,y)==one) for x in range(1,81)}

def left(g,r): return plus(g,r)
def right(s,t): return plus(t,1-s)

def invalid(g,r,s):
    return {t for t in range(K) if left(g,r)==right(s,t)}

def menus(star):
    others=sorted(set(range(K))-star)
    phi=dict(zip(sorted(star),others))
    return [sorted({i,j,phi.get(i,i),phi.get(j,j)})
            for i,j in product(range(K),repeat=2)]

def matching(choices,capacities):
    # Augment on candidate labels, each with its exact integer capacity.
    owner=[[] for _ in range(K)]
    def place(s,seen):
        for t in choices[s]:
            if t not in seen and len(owner[t])<capacities[t]:
                owner[t].append(s)
                return True
        for t in choices[s]:
            if t in seen: continue
            seen.add(t)
            for j,z in enumerate(owner[t]):
                if place(z,seen):
                    owner[t][j]=s
                    return True
        return False
    for s in range(K*K): assert place(s,set())
    assert list(map(len,owner))==capacities
    # A canonical order for copies of each candidate.
    return [s for row in owner for s in sorted(row)]

def main():
    edges=seeds=terms=changed=0
    # F9 as scalars in E[Y]/(Y²+1)=E⊗F9, represented (const,Y coeff).
    # This algebra has zero divisors; only E constants are inverted.
    v=next(v for v in range(81) if times(v,v)==2)
    assert plus(times(v,minus(0,v)),2)==0 and plus(v,minus(0,v))==0
    # (Y+v)(Y-v)=(-v²+2)+(v-v)Y=0 and both factors nonzero.
    native=((1,2),(2,2))
    def dot(weights,data):
        return tuple(plus(times(weights[0],data[0][d]),
                          times(weights[1],data[1][d])) for d in range(2))

    bad_union=set()
    marg=[Counter(),Counter()]
    for g in range(K):
        for r,s in product(range(2),repeat=2):
            i=r^s
            bad = invalid(g,r,s)
            bad_union.update(bad)
            assert len(bad)<=1
            good=sorted(set(range(K))-bad)
            base,extra=divmod(K*K,len(good))
            cap=[0]*K
            for k,t in enumerate(good): cap[t]=base+(k<extra)
            tokens=[t for t in range(K) for _ in range(cap[t])]
            left_star=invalid(g,r,0)|invalid(g,r,1)
            right_star=invalid(g,0,s)|invalid(g,1,s)
            lm,rm=menus(left_star),menus(right_star)
            ml=matching(lm,cap)
            mr=matching(rm,cap)
            assert sorted(ml)==sorted(mr)==list(range(K*K))
            edges+=1
            # For this true target every candidate t=g fails somewhere,
            # not just because of a generic test stricter than row recovery.
            if r==0 and s==1: assert left(g,r)==right(s,g) and i==1
            for j,t in enumerate(tokens):
                ls,rs=ml[j],mr[j]
                assert t in lm[ls] and t in rm[rs]
                marg[i][(0,g,r,ls)]+=1
                marg[i][(1,g,s,rs)]+=1
                u,v=left(g,r),right(s,t)
                det=minus(v,u)
                assert det
                # (1,u),(1,v), linear coefficients for x_i
                if i: a,b=minus(0,inv[det]),inv[det]
                else: a,b=times(v,inv[det]),minus(0,times(u,inv[det]))
                assert plus(a,b)==1-i and plus(times(a,u),times(b,v))==i
                answers = (dot((1,u),native),dot((1,v),native))
                assert dot((a,b),answers)==native[i]
                seeds+=1; terms+=2; changed+=ls!=rs
    assert marg[0]==marg[1] and set(marg[0].values())=={1}
    assert len(bad_union)==K
    print(f'F81: verified all {len(inv)} inverses; {K} candidate labels')
    print(f'{edges} original edges; {seeds} edge/slot decodings; {terms} exact column identities')
    print(f'{len(marg[0])//2} distinct addresses/side and target; equal exact target marginals')
    print(f'{seeds} native F9 decodings in the split auxiliary tensor algebra')
    print(f'{len(bad_union)} genuinely failing candidates; {changed} nonidentity paired slots')
    print('PASS')

if __name__=="__main__": main()
