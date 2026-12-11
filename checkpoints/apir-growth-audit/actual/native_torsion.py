"""Two specified true edges of the original four-position local lowering. No parameter search."""
from itertools import combinations
from math import comb, gcd
from functools import cache
from pathlib import Path
import argparse, sys
from sympy import Matrix,ZZ
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp

def run(archive):
    sys.path.insert(0,str(archive/'apir-char3-round/independent'))
    from row_check import lowered
    @cache
    def h(y):
        a=[lowered(b,y) for b in range(16)]
        for j in range(4):
            for m in range(16):
                if m>>j&1:a[m]=(a[m]-a[m^(1<<j)])%3
        return a
    def shape(raw,z):
        y=(raw[0]%3,)+tuple((raw[0]-raw[1+j] if z>>j&1 else raw[1+j])%3 for j in range(4))
        arr=[v for m,v in enumerate(h(y)) if not m&z]
        return arr.count(1),arr.count(2)
    def row(pair,degree):return [comb(r,u)*comb(s,k-u) for k in range(degree+1) for u in range(k+1) for r,s in pair]
    for seed,deg,prime in [((1,2,12),1,3),((2,3,8,10),3,2)]:
        q=(len(seed),)+tuple(sum(not(z>>j&1) for z in seed) for j in range(4))
        assert 0 not in seed
        r=tuple(v+1 for v in q)
        pairs=[(shape(q,z),shape(r,z)) for z in range(16)]
        A=Matrix([row(p,deg) for p in pairs])
        e=Matrix([1]+[0]*15)
        d,s,t=[x.to_Matrix() for x in smith_normal_decomp(DomainMatrix.from_Matrix(A).convert_to(ZZ))]
        assert s*A*t==d
        y=s*e
        def solvable(modulus):
            return all(int(y[j])%gcd(int(d[j,j]) if j<d.cols else 0,modulus)==0 for j in range(d.rows))
        assert solvable(prime)
        m=next(prime**h for h in range(2,12) if not solvable(prime**h))
        assert all(solvable(prime**h) for h in range(1,12) if prime**h<m)
        j=next(j for j in range(d.rows) if int(y[j])%gcd(int(d[j,j]) if j<d.cols else 0,m))
        g=gcd(int(d[j,j]) if j<d.cols else 0,m)
        dual=s.row(j).applyfunc(lambda z:int(z)%g)
        assert all(v%g==0 for v in dual*A) and (dual*e)[0]%g
        def integer_witness(scale):
            xx=[0]*d.cols
            for i in range(d.rows):
                b=int(scale*y[i]);di=int(d[i,i]) if i<d.cols else 0
                if di:
                    assert b%di==0
                    xx[i]=b//di
                else:assert b==0
            v=t*Matrix(xx)
            assert A*v==scale*e
            return tuple(v)
        v=integer_witness(prime)
        if prime==2:
            # Short representative found by lattice reduction; exact multiplication checks it.
            v=(0,0,1,-1,-1,1,-3,3,0,0,3,-3,-1,0,3,-5,-5,3,0,-1)
            assert A*Matrix(v)==2*e
        cur=[0]*d.cols
        for i in range(d.rows):
            rhs=int(y[i]);di=int(d[i,i]) if i<d.cols else 0
            if di%prime:cur[i]=(pow(di,-1,prime)*rhs)%prime
            else:assert rhs%prime==0
        mod=(t*Matrix(cur)).applyfunc(lambda z:int(z)%prime)
        assert all(int(z)%prime==0 for z in A*mod-e)
        print('target 0 insertion, actual mask labels',seed,'raw total and four zero-key counts',q,'degree',deg)
        print('  histogram pairs by database column:',pairs)
        print('  degree-k layers, exponent of r increasing within layer, left/right interleaved')
        print('  exact',prime,'times e0:',v)
        print('  mod',prime,'unit witness:',tuple(mod))
        print('  mod',g,'annihilator on actual columns:',tuple(dual),'gives target pairing',dual[0])
        print('  actual Smith diagonal:',tuple(d[i,i] for i in range(min(d.shape)) if d[i,i]))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--checkpoints',type=Path,default=next((p for p in Path(__file__).resolve().parents if (p/'apir-char3-round/independent/row_check.py').is_file()),None))
    args=ap.parse_args()
    if not args.checkpoints:ap.error('pass --checkpoints /path/to/repo/checkpoints')
    run(args.checkpoints)
