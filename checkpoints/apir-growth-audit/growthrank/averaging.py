"""Check the quotient averaging and degree obstruction on an honest trit subgroup.

The local design here is the archived two-comparison example, evaluated on
two 4-symbol positions. It checks the argument's exact conventions only.
"""
from itertools import product
from math import comb

J=(0,1,4,5)
def direction(i):
    return tuple([1]+[int(i//4==j) for j in range(4)]+[int(i%4==j) for j in range(4)])
DIR=[direction(i) for i in range(16)]
def plus(q,d,sign=1):
    return tuple((a+sign*b)%3 for a,b in zip(q,d))
S={tuple(sum(c*DIR[i][j] for c,i in zip(x,J))%3 for j in range(9)) for x in product(range(3),repeat=4)}

def actuals():
    witnesses={}
    q=(0,)*9
    old=0
    for t in range(1<<16):
        seed=t^(t>>1)
        if t:
            j=(seed^old).bit_length()-1
            q=plus(q,DIR[j],1 if seed>>j&1 else -1)
        if q in S:
            for i in J:
                if not (seed>>i)&1:
                    witnesses.setdefault((i,q),seed)
        old=seed
    assert len(witnesses)==len(S)*len(J)
    for (i,q),seed in witnesses.items():
        x=tuple(sum(DIR[j][h] for j in range(16) if seed>>j&1)%3 for h in range(9))
        assert x==q and not seed>>i&1
        y=tuple(sum(DIR[j][h] for j in range(16) if (seed^(1<<i))>>j&1)%3 for h in range(9))
        assert y==plus(q,DIR[i])
    return witnesses

def histogram(q,i,z):
    Z=(2*q[0]-q[1+z//4]-q[5+z%4])%3
    terms=[(q[0]-2*Z)%3]
    if z//4==i//4:terms.append(Z)
    if z%4==i%4:terms.append(Z)
    return terms.count(1),terms.count(2)

def features(q,i,z,D):
    r,s=histogram(q,i,z)
    return tuple(comb(r,j)*comb(s,t-j)%2 for t in range(D+1) for j in range(t+1))

def bitpack(bits):
    return sum(x<<j for j,x in enumerate(bits))

def solve(eq):
    pivots={}
    for v,p in eq:
        for j in sorted(pivots,reverse=True):
            if v>>j&1:
                b,a=pivots[j];v ^= b;p ^=a
        if v:pivots[v.bit_length()-1]=(v,p)
        elif p:return None
    ans=0
    for j,(v,p) in sorted(pivots.items()):
        ans|=(p^((ans&v).bit_count()%2))<<j
    return ans

def main():
    print('Actual count witnesses for every element of S and each target absent:',len(actuals()),'orders:',len(S),len(J))
    for D in (0,1,2):
        k=(D+1)*(D+2)//2
        V={(q,i,z):bitpack(features(q,i,z,D)) for q in S for i in J for z in J}
        choices={}
        for q in S:
            for i in J:
                r=plus(q,DIR[i])
                eq=[(V[q,i,z] | V[r,i,z]<<k,int(i==z)) for z in J]
                x=solve(eq)
                if x is not None:
                    assert all((row & x).bit_count()%2==rhs for row,rhs in eq)
                    choices[i,q]=x
        print('degree',D,'mod-2 admissible true edges',len(choices),'/',len(S)*len(J))
        if len(choices)!=len(S)*len(J):continue
        G={(q,i):(choices[i,q]&((1<<k)-1))^(choices[i,plus(q,DIR[i],-1)]>>k) for q in S for i in J}
        for i in J:
            for z in J:
                assert sum((G[q,i]&V[q,i,z]).bit_count() for q in S)%2==(i==z)
        deg=0
        for q in S:
            v=[G[q,i] for i in J]
            for j in range(2):
                for h in range(4):
                    if h>>j&1:v[h]^=v[h^(1<<j)]
            deg=max([deg]+[h.bit_count() for h in range(4) if v[h]])
        assert D+deg>=2
        print('joint coefficient degree in the two target bits at an attained center:',deg,'; all 16 odd-group averaged matrix entries match the identity')
if __name__=='__main__':main()
