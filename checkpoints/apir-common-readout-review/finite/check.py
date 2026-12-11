"""Independent direct physical row checker. Input is Work's text integer witness only."""
import ast
from functools import lru_cache
from itertools import product
from math import comb, gcd
from pathlib import Path
import sys

import numpy as np


A, B = 23, 25
K = A+B
U = tuple(i for i in range(1,30) if gcd(i,30)==1)
CASES = [(2,23,25,1),(3,23,25,7),(5,23,25,0),(7,23,25,7),
         (11,21,21,0),(17,23,25,7),(19,18,18,0),(23,22,22,0)]
# Build the honest zero-target inner product in its exact monomial presentation.
def sieve(h):
    return (15*int(h%4!=0) + 10*int(h%3!=0) + 6*int(h%5!=0))%30
coef = tuple(sum((-1)**(d-j)*comb(d,j)*sieve(j) for j in range(d+1))%30
             for d in range(5))
svals = tuple(sum(c*comb(h,d) for d,c in enumerate(coef) if d<=h)%30
              for h in range(K+1))
assert svals==tuple(map(sieve,range(K+1)))
assert svals[0]==0 and all(svals[1:])


def binc(n,j):
    return comb(n,j) if 0<=j<=n else 0


class Physical:
    def __init__(self,a,b,gamma):
        self.a,self.b = a,b
        self.cells = list(product(range(a+1),range(b+1)))
        self.empty = (0,)*len(self.cells)
        self.left = tuple((1+j+gamma*l)%30 for j,l in self.cells)
        self.delta = tuple(svals[j+l] for j,l in self.cells)
        self.bin = self.setup_ordinary()
        self.weights = [self.count(0,0),self.count(1,0),self.count(0,1)]
        if a<A or b<B:
            self.weights.append(self.empty)

    @lru_cache(None)
    def count(self,need_l,need_r):
        # Coefficients of X^need_l Y^need_r (1+X)^(a-need_l) (1+Y)^(b-need_r).
        return tuple(binc(self.a-need_l,j-need_l)*binc(self.b-need_r,l-need_r)
                     for j,l in self.cells)

    def setup_ordinary(self):
        a,b=self.a,self.b
        fullgroups=(set(range(a)),set(range(A,A+b)),
                    set(range(a,A)),set(range(A+b,K)))
        rows=set()
        # One physical coordinate monomial per orbit under permutations of the four groups.
        for shape in product(*(range(min(4,len(g))+1) for g in fullgroups)):
            if not 1<=sum(shape)<=4:
                continue
            E=set().union(*(sorted(g)[:cnt] for g,cnt in zip(fullgroups,shape)))
            for ix in [None,*range(K)]:
                W=set() if ix is None else {ix}
                if W & (fullgroups[2]|fullgroups[3]):
                    continue  # weight identically zero
                total=self.count(len(W&fullgroups[0]),len(W&fullgroups[1]))
                EW=E|W
                if EW & (fullgroups[2]|fullgroups[3]):
                    rows.add(total)  # only bucket zero
                else:
                    hits=self.count(len(EW&fullgroups[0]),len(EW&fullgroups[1]))
                    rows.add(hits)   # bucket one
                    rows.add(tuple(x-y for x,y in zip(total,hits)))  # bucket zero
        return rows

    def rows(self,units):
        rows=self.bin.copy()
        for unit in (0,*units):
            phases=[(v+unit*s)%30 for v,s in zip(self.left,self.delta)]
            for col in range(30):
                for wt in self.weights:
                    rows.add(tuple(w if s==col else 0 for w,s in zip(wt,phases)))
        return sorted(rows)


def kernel(p, rows):
    # Solve the physical homogeneous equations with X_0=1 in an augmented column.
    # Gauss-Jordan, natural column order with target first; no F_101 pivot choices.
    arr = np.array(rows,dtype=np.int64)%p
    R=np.zeros((len(rows)+1,arr.shape[1]+1),dtype=np.int64)
    R[:-1,:-1]=arr
    R[-1,0]=R[-1,-1]=1
    piv=[]
    for j in range(arr.shape[1]):
        k=len(piv)
        nz=np.flatnonzero(R[k:,j])
        if not len(nz):
            continue
        r=k+nz[0]
        R[[k,r]]=R[[r,k]]
        v=R[k].copy()*pow(int(R[k,j]),-1,p)%p
        hit=np.flatnonzero(R[:,j])
        R[hit] = (R[hit]-R[hit,j,None]*v)%p
        R[k]=v
        piv.append(j)
    assert not R[len(piv):].any()
    x=np.zeros(arr.shape[1],dtype=np.int64)
    x[piv]=R[:len(piv),-1]
    assert x[0]==1
    assert not (arr@x%p).any()
    return len(piv)-1


def main():
    log=Path(sys.argv[1]).read_text()
    data=ast.literal_eval(next(x for x in log.splitlines()
                               if x.startswith('Nonzero (b,c,value):')).split(':',1)[1].strip())
    v={(j,l):x for j,l,x in data}
    whole=Physical(A,B,7)
    rows=whole.rows(U)
    values=[v.get(o,0) for o in whole.cells]
    assert len(data)==len(v)==72
    assert gcd(*values)==1
    assert max(abs(z).bit_length() for z in values)==76
    assert all(sum(z*w for z,w in zip(values,row))==0 for row in rows)
    exception=v[0,0]; factors=[]
    for p,*_ in CASES:
        e=0
        while exception%p==0:
            e+=1; exception//=p
        assert e>0
        factors.append((p,e))
    assert exception==1
    print(f"k=48, D=5 (finite template): {sum(comb(K,d) for d in range(5))} individual projections x 30 bins x 49 native entries/endpoint")
    print(f"624 physical weight orbits; 72 nonzero; {len(rows)} distinct complete-bin row types in integer stack; all vanish over Z; target={v[0,0]}; {factors}")
    for p,a,b,w in CASES:
        bank=Physical(a,b,w)
        ranks=[kernel(p,bank.rows([unit])) for unit in U]
        print(f"F_{p}, active face {a}+{b}, gamma={w}, ranks in order {U}: {ranks}; each target-one vector back-multiplied")
    print("Quantifier: one genuine left mask per prime, for every possible unit an actual database collision; field extensions retain the prime-field witnesses.")

if __name__=='__main__':
    main()
