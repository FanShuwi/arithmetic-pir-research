"""Exact degree and support certification. Python 3. SymPy for integer HNF only."""
from itertools import combinations
from math import comb
from random import Random
from collections import Counter
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

def subs(mask):
    i = mask
    while True:
        yield i
        if i == 0: return
        i = (i-1) & mask

def weight(z): return z.bit_count()

def osc(z, b): return (-1)**weight(z & b)

def capture(names, points):
    return {u:Counter(z & u for z in points) for u in names}

def walsh(keys, points):
    return {B:sum(osc(z,B) for z in points)%3 for B in keys}

def lookup(u,z,m):
    return (pow(pow(2,weight(u),3),-1,3)*sum(osc(z,B)*m[B] for B in subs(u)))%3

def small():
    # Exactly the 2-input linear lowering's functions in codes/protocol_example.py.
    n=2; N=1<<n; cols=range(N); names=(0,1,2)
    hist=Counter(); constraints=Counter()
    for b in range(1<<N):
        B={z for z in cols if (b>>z)&1}
        m=walsh(names,B)
        for i in cols:
            sign=1-2*int(i in B)
            mp=walsh(names,B^{i})
            assert all(mp[A]==(m[A]+sign*osc(i,A))%3 for A in names)
            L,R = [],[]
            for m_,pts,out in ((m,B,L),(mp,B^{i},R)):
                raw=capture(names,pts)
                for z in cols:
                    y=[lookup(u,z,m_) for u in names]
                    assert [raw[u][z&u]%3 for u in names]==y
                    eta=(2*y[0]-sum(y[1:]))%3
                    vals=[(y[0]-2*eta)%3]+[eta for u in names[1:] if i&u==z&u]
                    out.append((vals.count(1),vals.count(2)))
            flag=[int(z==i) for z in cols]
            def feasible(A,indices):
                mat=A.extract(indices,list(range(A.cols)))
                rhs=Matrix([flag[z] for z in indices])
                return hermite_normal_form(mat)==hermite_normal_form(mat.row_join(rhs))
            for d in range(4):
                A=Matrix([[comb(v[0],u)*comb(v[1],k-u) for v in (l,r)
                            for k in range(d+1) for u in range(k+1)]
                           for l,r in zip(L,R)])
                other=[z for z in cols if z!=i]
                basis=A.extract(other,list(range(A.cols))).T.rref()[1]
                cert=[other[j] for j in basis]+[i]
                ok=feasible(A,list(cols))
                assert ok==feasible(A,cert)
                constraints[d,len(cert)]+=1
                if ok:
                    hist[d]+=1; break
            else: raise AssertionError
    print('Archived physical 2-bit code, all 16 genuine masks and 4 targets; minimum separate degrees',dict(hist))
    print('All exact HNF equivalences before/after rational row basis, by (degree,retained actual columns):',dict(constraints))

def make_flats(n,names,i,biti):
    N=1<<n
    keys=sorted(set().union(*(set(subs(u)) for u in names)))
    r=len(keys); t=r.bit_length()
    # z=1_S for S in downward closure is a basis (Boolean zeta or Walsh).
    protected=set(keys)|{i}; occupied=set(protected)
    base={i} if biti else set()
    packs=[]
    for x in keys:
        xflats=[]
        for j in range(2):
            W=[0]
            generators=[]
            while len(W)<(1<<t):
                for u in range(1,N):
                    if u not in W and not any((x^u^v) in occupied for v in W):
                        break
                else: raise ValueError('dimension too small for disjoint construction')
                generators.append(u)
                W += [v^u for v in W]
            restricted = {sum((weight(B&g)%2)<<j for j,g in enumerate(generators))
                          for B in keys}
            c=next(v for v in range(1<<t) if v not in restricted)
            puncture={x^v for v in W[1:]}
            assert not occupied & puncture
            pos={x^v for z,v in enumerate(W) if z and weight(c&z)%2==0}
            base.update(pos)
            for u in names:
                tmp=Counter()
                for z,v in enumerate(W):
                    tmp[(x^v)&u]+=osc(c,z)
                assert not any(tmp.values())
            occupied.update(puncture); xflats.append(puncture)
        packs.append(xflats)
    return keys,base,packs

def large():
    # Unit test of the dictionary-uniform constructive support lemma. It does
    # not simulate the production APIR compiler's response polynomial.
    n=17; singles=[1<<j for j in range(n)]; names=[0]+singles+[3,6]
    i=(1<<n)-1
    keys,b,packs=make_flats(n,names,i,0)
    rng=Random(31); T=sum(1<<weight(u) for u in names)
    base=capture(names,b)
    for _ in range(19):
        beta=[rng.randrange(3) for _ in keys]
        seed=set(b)
        for j,c in enumerate(beta):
            for flat in packs[j][:c]: seed.symmetric_difference_update(flat)
        assert i not in seed
        phys=capture(names,seed)
        for u in names:
            expected=base[u].copy()
            for x,c in zip(keys,beta): expected[x&u]+=c
            assert phys[u]==expected
    print('Constructive lifting unit test: 17 binary coordinates, all singleton and two overlapping pair tables;',
          T,'cells,',len(keys),'basis anchors,',2*len(keys),'disjoint punctured flats,',
          '19 integer combinations checked on every physical cell, target bit protected.')

if __name__=='__main__':
    small()
    large()
