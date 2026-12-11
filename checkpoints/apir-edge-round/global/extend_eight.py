"""Extend the *same* eight absolute addresses from the sealed n=11 certificate."""
from itertools import product
from pathlib import Path
import json


def mul(x,y):
    ans=0
    while y:
        if y & 1:
            ans ^= x
        x <<= 1
        if x & 16:
            x ^= 19
        y >>= 1
    return ans


def run():
    n=11; N=2**n; cap=3
    good=[]
    for c in range(16):
        plane=[x+16*mul(x,c) for x in range(16)]
        if all(any(((255^label)&x).bit_count()%2 for x in plane) for label in [0]+[1<<j for j in range(8)]):
            good.append(plane)
    g=[[sum(1<<(i+(x<<3)) for x in plane if x) for plane in good] for i in range(8)]
    assert len(good)>=2*cap
    base=sum(1<<z for z in range(N) if z.bit_count()%2)
    for i in range(8):
        for j in range(cap):base ^=g[i][j]
    masks=[sum(1<<z for z in range(N) if (z>>j)&1) for j in range(n)]
    def q(s):return (s.bit_count(),)+tuple((s&m).bit_count() for m in masks)
    def direction(i):return (1,)+tuple((i>>j)&1 for j in range(n))
    def add(a,b):return tuple(x+y for x,y in zip(a,b))
    def witness(beta):
        s=base
        for i,value in enumerate(beta):
            sign=1-2*(i.bit_count()%2); flips=-value*sign
            assert abs(flips)<=cap
            for h in range(abs(flips)):s ^= g[i][cap+h if flips>0 else h]
        assert all(((s>>i)&1)==i.bit_count()%2 for i in range(8))
        return s
    old=json.loads((Path(__file__).resolve().parents[1]/'baseline/unwrapped-linear/certificate.json').read_text())
    original={tuple(t[k]) for t in old for k in ('q','end')}
    beta_for={}
    for s in range(256):
        beta=[(s>>i)&1 for i in range(8)]
        pt=tuple(sum(beta[i]*direction(i)[j] for i in range(8)) for j in range(4))
        beta_for[pt]=beta
    common=len(set(beta_for)&original)
    for pt in original:
        t,x,y,z=pt
        beta=[0]*8
        beta[0]=t-x-y-z;beta[1]=x;beta[2]=y;beta[4]=z
        beta_for.setdefault(pt,beta)
    center=q(base)
    seeds={add(center,p+(0,)*8):witness(beta) for p,beta in beta_for.items()}
    assert all(q(s)==a for a,s in seeds.items())
    # Radius-one dual coefficients for two shared rows. Coefficients outside the 8 colors are zero.
    def menu(a):
        total,*ones=a
        bank=[[0]*8 for _ in range(2)]
        for c,pos in ((0,0),(7,1)):
            for j in range(3):
                bank[pos][c^(1<<j)] = total-ones[j] if c&(1<<j) else ones[j]
            bank[pos][c] = total-sum(bank[pos])
        return bank
    bank={a:menu(a) for a in seeds}; edges={};directed=0
    fulldirs={direction(i):i for i in range(N)}
    for a in seeds:
        for b in seeds:
            diff=tuple(v-u for u,v in zip(a,b))
            if diff not in fulldirs: continue
            i=fulldirs[diff]; assert i<8
            sa=seeds[a] if not ((seeds[a]>>i)&1) else seeds[b]^(1<<i)
            sb=sa^(1<<i)
            assert q(sa)==a and q(sb)==b and q(sb^(1<<i))==a
            slot=int(i.bit_count()>=2)
            assert all(bank[b][slot][z]-bank[a][slot][z]==(z==i) for z in range(8))
            edges[a,b]=i;directed+=2
    for row in old:
        a=add(center,tuple(row['q'])+(0,)*8); b=add(center,tuple(row['end'])+(0,)*8)
        assert edges[a,b]==sum(bit<<j for j,bit in enumerate(row['i']))
    assert len(original)==8 and len(edges)>750
    print('archived center',center)
    print('All 8 original absolute sites and all 16 original edges present;', common,'old offsets in the 153-site translated cube;')
    print(len(seeds),'physical sites,',len(edges),'induced increasing edges,',directed,'verified role-oriented edges; colors',sorted(set(edges.values())))
    print('All endpoints of all edges backed by honest 2048-bit masks; both integer menus fixed sitewise; equal-width optimum 2 by original lower certificate.')

if __name__=='__main__':run()
