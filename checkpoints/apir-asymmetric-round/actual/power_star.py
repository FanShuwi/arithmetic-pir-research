"""One honest 0 -> delta edge, with the archived gap-two unary majority row and fixed asymmetric choices."""
from functools import cache
from itertools import product
from math import comb
import argparse
from pathlib import Path
from collections import Counter
from importlib.util import spec_from_file_location, module_from_spec

def row_polynomial(root):
    path=root/'apir-char3-round/codes/check.py'
    spec=spec_from_file_location('native_small_gap',path)
    mod=module_from_spec(spec);spec.loader.exec_module(mod)
    return mod.small_polynomial()

def remainder(f,g):
    f=list(f)
    while len(f)>=len(g):
        c=f[-1]
        for i,v in enumerate(g):
            f[len(f)-len(g)+i]=(f[len(f)-len(g)+i]-c*v)%3
        f.pop()
    return tuple(f)
def irreducible(m):
    for co in product(range(3),repeat=m):
        f=co+(1,)
        if all(any(remainder(f,low+(1,))) for d in range(1,m//2+1) for low in product(range(3),repeat=d)):
            return f
def field(d):
    f=irreducible(d); card=3**d
    def digits(v):return tuple(v//3**j%3 for j in range(d))
    def pack(cs):return sum((v%3)*3**j for j,v in enumerate(cs))
    @cache
    def mul(x,y):
        a,b=digits(x),digits(y); c=[0]*(2*d-1)
        for i,v in enumerate(a):
            for j,w in enumerate(b):c[i+j]=(c[i+j]+v*w)%3
        return pack(remainder(c,f))
    @cache
    def power(x,n):
        if n==0:return 1
        y=power(x,n//2);return mul(x,mul(y,y)) if n%2 else mul(y,y)
    assert all(power(x,card-1)==1 for x in range(1,card))
    return f,card,mul,power,pack

def inspect(m,deriv):
    ir,card,mul,power,pack=field(m)
    n=2*m; Q=card-1
    exponents=[j for j,c in enumerate(deriv[1]) if j and c]
    assert max(exponents)<Q,'one-step unary polynomial exceeds homogeneous budget'
    def phase(pairs):return pack(tuple(2-x for x in pairs))
    @cache
    def function(al,ze):
        out=1
        for k in exponents:
            out+=deriv[1][k]*(-1)**k*(mul(power(al,Q-k),power(ze,k))%3)
        return out%3
    def counts(nu):
        ze=phase(nu)
        out=Counter()
        for a in product(*(range(v+1) for v in nu)):
            h=sum((-1)**(sum(a)-sum(b))*function(phase(b),ze)*
                  prodbinom(a,b) for b in product(*(range(v+1) for v in a)))%3
            out[h]+=prodbinom(nu,a)
        return out[1],out[2]
    H={v:counts(v) for v in product(range(3),repeat=m)}
    assert H[(2,)*m]==(1,0)
    for v,(r,s) in H.items():assert (r+2*s)%3==int(v==(2,)*m)
    # Independent binomial-free reconstruction at a few physical columns; actual zero seed / inserted target all ones.
    for M in {0,1,(1<<n)-1, (1<<n)-2, sum(1<<(2*j) for j in range(m))}:
        nu=tuple(((M>>(2*j))&3).bit_count() for j in range(m)); vals=[]
        for X in range(1<<n):
            pairs=tuple(((X>>(2*j))&3).bit_count() for j in range(m))
            vals.append(function(phase(pairs),phase(nu)))
        for j in range(n):
            for x in range(1<<n):
                if x>>j&1:vals[x]=(vals[x]-vals[x^(1<<j)])%3
        active=[v for x,v in enumerate(vals) if x&M==x]
        assert H[nu]==(active.count(1),active.count(2))
    target=(2,)*m; off=sorted({v for w,v in H.items() if w!=target})
    print('physical bits',n,'first monic irreducible in low-to-high lex order',ir,'true pair-count patterns',len(H),'total columns',1<<n)
    print('distinct off-target bins',len(off),'off range r,s',max(x for x,y in off),max(y for x,y in off))
    from sympy import factorint
    from math import gcd
    mod0=0; w0=None
    for v,h in H.items():
        if v==target:continue
        g=gcd(abs(h[0]-1),h[1])
        assert g
        for p,t in factorint(g).items():
            if p**t>mod0:mod0=p**t;w0=(v,h)
    print('largest one-column prime-power collision',mod0,'matching position counts and actual histogram',w0)
    def mons(r,s,d):return [comb(r,u)*comb(s,k-u) for k in range(d+1) for u in range(k+1)]
    from flint import fmpz_mat, nmod_mat
    def lattice(arr):
        h=fmpz_mat(arr).transpose().hnf()
        return [row for row in h.tolist() if any(row)]
    points=[(1,0)]+off
    for d in range(max(1,mod0-1),min(20,max(x+y for x,y in off))+1):
        a=[mons(*h,d) for h in points]; aug=[row+[int(j==0)] for j,row in enumerate(a)]
        ra=fmpz_mat(a).rank();rb=fmpz_mat(aug).rank()
        index=0
        if ra==rb:
            from math import prod
            ha, hb = lattice(a),lattice(aug)
            pa=[next(i for i,x in enumerate(row) if x) for row in ha]
            pb=[next(i for i,x in enumerate(row) if x) for row in hb]
            assert pa==pb
            aa=prod(int(row[i]) for row,i in zip(ha,pa))
            bb=prod(int(row[i]) for row,i in zip(hb,pb))
            assert aa%bb==0
            index=abs(aa//bb)
        ok=index==1
        print('degree',d,'rational ranks',ra,rb,'unit scale gcd (0=infinite order)',index,flush=True)
        if index>1:
            for p in factorint(index):
                lifted = nmod_mat(a,p)
                print('   modulus',p,'ranks',lifted.rank(),nmod_mat(aug,p).rank())
                ker,dim=lifted.transpose().nullspace()
                def dual(k):
                    scale=pow(int(ker[0,k]),-1,p)
                    return [(points[i],scale*int(ker[i,k])%p) for i in range(len(a)) if ker[i,k]]
                cert=min((dual(k) for k in range(dim) if ker[0,k]), key=len)
                assert cert[0]==(points[0],1)
                assert all(sum(coef*mons(*pt,d)[col] for pt,coef in cert)%p==0 for col in range(len(a[0])))
                print('   dual relation on true coordinate bins, target coefficient 1:',cert)
                def actual_column(pt):
                    return min(sum(((1<<v)-1)<<(2*j) for j,v in enumerate(nu)) for nu,label in H.items() if label==pt)
                print('   one genuine column per dual index (target first):',[actual_column(pt) for pt,coef in cert])
        if ok:break
    print('checked all pair count profiles and 5 independent Boolean Möbius reconstructions')
    return H
def prodbinom(a,b):
    r=1
    for x,y in zip(a,b):r*=comb(x,y)
    return r
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--checkpoints',type=Path,default=next((x for x in Path(__file__).resolve().parents if (x/'apir-char3-round/codes/check.py').is_file()),None));args=p.parse_args()
    if args.checkpoints is None:p.error('supply --checkpoints')
    _,deriv=row_polynomial(args.checkpoints)
    inspect(4,deriv)
