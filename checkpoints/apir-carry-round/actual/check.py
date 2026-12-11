"""Verifier for the three-phase degree-eight ternary terminal obstruction. Python >=3.9."""
import argparse
import json
from pathlib import Path
from itertools import product
from functools import lru_cache
from math import gcd, prod
from functools import reduce

# Pair (u,v) encodes u+jv over F_3, with j^2=-1.
def add(x,y):
    return tuple((a+b)%3 for a,b in zip(x,y))

def mul(x,y):
    a,b=x; c,d=y
    return ((a*c-b*d)%3, (a*d+b*c)%3)

def power(x,n):
    return reduce(mul,[x]*n,(1,0))

@lru_cache(None)
def row_coefficients(raw):
    b,*h=raw
    values=[]
    for mask in range(16):
        alpha=zeta=(0,0)
        for i,e in enumerate(((1,0),(1,0),(0,1),(0,1))):
            alpha=add(alpha,mul(e,(1-(mask>>i&1),0)))
            zeta=add(zeta,mul(e,(b-h[i],0)))
        xi=add(mul(alpha,(b,0)),mul((-1,0),zeta))
        val=(b if mask==15 else 0,0)
        for t in (5,7):
            val=add(val,mul((2,0),mul(power(alpha,8-t),power(xi,t))))
        values.append(val[0])
    for j in range(4):
        for a in range(16):
            if a>>j&1:
                values[a]=(values[a]-values[a^(1<<j)])%3
    assert all(values[a]==0 for a in range(16) if a.bit_count()>2)
    return tuple(values)

def physical_bit_moments(b,tau):
    u=(1<<b)-1
    # The shared empty moment is zero. Each entry records the moments except empty.
    return [{u:1,u^(1<<(b-1)):1} if t else {1:1} for t in tau]

def physical_raw(moments,b,c,role,mask):
    u=(1<<b)-1
    return sum((-1)**((s^mask).bit_count())*(moments.get(s,0)+c+role)
               for s in range(u+1) if s&mask==mask)%3

def choose_keys(moments,b,t):
    u=(1<<b)-1
    base=[physical_raw(moments,b,0,0,k) for k in range(u+1)]
    assert base[u]==t
    return [next(k for k in range(u) if base[k]==(t+j)%3) for j in range(3)]+[u]

TYPES=list(product(range(4),repeat=4))
MASKS=[a for a in range(16) if a.bit_count()<=2]
ROWS=[(a,index) for a in MASKS for index in product(range(4),repeat=a.bit_count())]
def rows(c,tau,split=False):
    bank={key:[0]*256 for key in ROWS}
    for j,k in enumerate(TYPES):
        state=(c,)+tuple((t+(c if z==3 else z))%3 for t,z in zip(tau,k))
        coeffs=row_coefficients(state)
        for a in MASKS:
            idx=tuple(k[g] for g in range(4) if a>>g&1)
            bank[a,idx][j]=coeffs[a]
    ans=list(bank.values())
    return [[int(v==d) for v in r] for r in ans for d in (1,2)] if split else ans

def physical_check(b,tau):
    L=1<<b
    r=4*L-3
    moment=physical_bit_moments(b,tau)
    keys=[choose_keys(m,b,t) for m,t in zip(moment,tau)]
    checks=0
    for c in range(r+1):
        for role in range(2):
            assert 1+c+role<4*L
            for h,(m,t) in enumerate(zip(moment,tau)):
                for k in range(4):
                    actual=physical_raw(m,b,c,role,keys[h][k])
                    assert actual==(t+(c+role if k==3 else k))%3
                    checks+=1
    print('b, labels, torus modulus, valid cuts, physical coordinate checks:',b,L**4,4*L,r+1,checks)
    return keys

def regenerate(M,target):
    from flint import fmpz_mat,nmod_mat
    A=fmpz_mat(M)
    B=fmpz_mat(M+[target])
    print('Q ranks:',A.rank(),B.rank())
    Z,k=A.nullspace()
    options=[]
    for j in range(k):
        if Z[255,j]:
            col=[int(Z[i,j]) for i in range(256)]
            g=reduce(gcd,col)
            col=[w//g for w in col]
            options.append((sum(bool(x) for x in col),max(map(abs,col)),col))
    return min(options)[2]

def exact_order(rows,target):
    from flint import fmpz_mat
    A=fmpz_mat(rows).hnf();B=fmpz_mat(rows+[target]).hnf()
    def index(H):
        reduced=[row for row in H.tolist() if any(row)]
        return len(reduced),prod(next(t for t in row if t) for row in reduced)
    na,ia=index(A);nb,ib=index(B)
    return ia//ib if na==nb else 0

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--regenerate',action='store_true')
    p.add_argument('--hnf',action='store_true')
    opt=p.parse_args()
    tau=(1,0,1,1)
    path=Path(__file__).with_name('witness.json')
    fields=physical_check(3,tau)
    print('representative real keys (target is last in each row):',fields)
    M=sum((rows(c,tau) for c in range(3)),[])
    target=[0]*255+[1]
    if opt.regenerate:
        cert=regenerate(M,target)
        path.write_text(json.dumps(cert)+'\n')
    cert=json.loads(path.read_text())
    assert len(cert)==256 and cert[-1]%5!=0
    assert all(sum(a*b for a,b in zip(row,cert))==0 for row in M)
    for j,key in enumerate(TYPES):
        chosen=[k for k,(a,index) in enumerate(ROWS) if all(i==3 for i in index)]
        for c in range(3):
            def query(s):
                return sum(M[113*s+k][j] for k in chosen)
            assert (query((c+1)%3)-query(c))%3 == (j==255)
    print('actual archived bank:',len(M),'rows on 256 real columns, zero integer dot products;', 'target',cert[-1], 'nonzero columns',sum(map(bool,cert)), 'max absolute',max(map(abs,cert)))
    print('verified 768 native mod-3 unit-coordinate differences')
    if opt.hnf:
        zeros=(0,)*4
        Z=sum((rows(c,zeros) for c in range(3)),[])
        print('all-zero target-key state, one cut / all cuts:',exact_order(Z[:226],target),exact_order(Z,target))
        split=sum((rows(c,tau,True) for c in range(3)),[])
        print('split-symbol rows on obstruction, all cuts, integer order:',exact_order(split,target))
