"""Solve the FORMAL translated ternary row conditions, then verify the real lowering independently."""
from itertools import product
from math import comb
import numpy as np


def s3(k):
    return k%3+s3(k//3) if k else 0


def solve_row(dim, degree, gap):
    # Independent small exact method. For these tests dim=2.
    mons=[(i,j) for i in range(degree+1) for j in range(degree-i+1)]
    obs=[g for g in mons if s3(sum(g))<gap]
    rows=[]
    for b in product(range(3), repeat=dim):
        for g in obs:
            def coeff(e):
                if any(k>j for k,j in zip(g,e)):
                    return 0
                return (comb(e[0],g[0])*comb(e[1],g[1])*pow(b[0],e[0]-g[0],3)*pow(b[1],e[1]-g[1],3))%3
            rows.append([coeff(m) for m in mons]+[int(g==(0,0))*b[0]*b[1]%3])
    mat=np.array(rows,dtype=np.int16)
    original=mat.copy()
    piv=[]
    for j in range(len(mons)):
        k=len(piv)
        nz=np.flatnonzero(mat[k:,j])
        if not len(nz):
            continue
        p=k+int(nz[0]); mat[[k,p]]=mat[[p,k]]
        mat[k]=(mat[k]*int(mat[k,j]))%3
        factors=mat[:,j].copy(); factors[k]=0
        mat=(mat-factors[:,None]*mat[k])%3
        piv.append(j)
    if np.any(mat[len(piv):,-1]):
        return None
    sol=np.zeros(len(mons),dtype=np.int16)
    sol[piv]=mat[:len(piv),-1]
    assert np.all((original[:,:-1].astype(np.int64)@sol-original[:,-1])%3==0)
    return {m:int(v) for m,v in zip(mons,sol) if v}



# Auxiliary field F9=F3[j]/(j^2+1); labels 0..8 store the two F3 digits.
def plus(a,b): return (a%3+b%3)%3+3*((a//3+b//3)%3)
def minus(a,b): return (a%3-b%3)%3+3*((a//3-b//3)%3)
def times(a,b): return (a%3*(b%3)-a//3*(b//3))%3+3*((a%3*(b//3)+a//3*(b%3))%3)
def power(a,n):
    v=1
    for _ in range(n):
        v=times(a,v)
    return v


def lowered(lam, y):
    alpha=zeta=0
    for j in range(4):
        basis=(1,1,3,3)[j]
        alpha=plus(alpha,times(basis,1-((lam>>j)&1)))
        zeta=plus(zeta,times(basis,(y[0]-y[j+1])%3))
    xi=minus(times(alpha,y[0]),zeta)
    inv=0
    for exponent in (5,7):  # P(X,1)=2 X^5+2 X^7
        inv=plus(inv,times(2,times(power(alpha,8-exponent),power(xi,exponent))))
    return plus((lam==15)*y[0],inv)%3  # projection onto 1


def compile_rows():
    H={}
    for y in product(range(3),repeat=5):
        vals=[lowered(lam,y) for lam in range(16)]
        co=vals[:]
        for j in range(4):
            for mask in range(16):
                if mask&(1<<j):
                    co[mask]=(co[mask]-co[mask^(1<<j)])%3
        assert not any(co[a] for a in range(16) if a.bit_count()>2)
        H[y]=co
        for lam in range(16):
            assert vals[lam]==sum(co[a] for a in range(16) if a&lam==a)%3
            direction=[1]+[(lam>>j)&1 for j in range(4)]
            for sign in (1,-1):
                yp=tuple((u+sign*v)%3 for u,v in zip(y,direction))
                assert (lowered(lam,yp)-vals[lam])%3==((lam==15)*sign)%3
    return H


def all_slots(H):
    # Complete physical query has y_empty plus 2 entries for each of 4 singleton tables.
    S=3**9
    M=1<<(S-1).bit_length()
    universe=np.arange(S,dtype=np.int32)
    radix=np.array([3**j for j in range(9)],dtype=np.int32)
    trits=(universe[:,None]//radix)%3
    allowed=[a for a in range(16) if a.bit_count()<=2]
    cells=[(a,z) for a in allowed for z in range(16) if (z&a)==z]
    # Two linearly independent native F9 coordinates; the servers have scalar records.
    x=np.array([(5*z+z*z+3*(z//3)+2)%9 for z in range(16)],dtype=np.int32)
    x[0]=1; x[1]=3
    assert x.max()>=3
    reply=np.zeros((S,len(cells),2),dtype=np.int32)
    tab=np.array([H[tuple((i//3**j)%3 for j in range(5))] for i in range(3**5)],dtype=np.int32)
    for z in range(16):
        reads=[0]+[1+2*j+((z>>j)&1) for j in range(4)]
        columns=tab[trits[:,reads]@radix[:5]]
        for c,(a,index) in enumerate(cells):
            if (z&a)==index:
                reply[:,c,0]+=columns[:,a]*(x[z]%3)
                reply[:,c,1]+=columns[:,a]*(x[z]//3)
    reply%=3
    mult=np.ones(S,dtype=np.int32)
    mult[:M-S]+=1
    left=np.arange(M,dtype=np.int32)%S
    nnegative=0
    for i in range(16):
        select=[c for c,(a,index) in enumerate(cells) if (i&a)==index]
        contract=reply[:,select,:].sum(axis=1)%3
        direction=np.zeros(9,dtype=np.int32)
        direction[[0]+[1+2*j+((i>>j)&1) for j in range(4)]]=1
        fwd=((trits+direction)%3)@radix
        back=fwd[fwd]
        right_slot=np.empty(M,dtype=np.int32)
        for r in np.flatnonzero((universe<fwd)&(universe<back)):
            orb=(r,fwd[r],back[r])
            sl=[int(v+k*S) for v in orb for k in range(mult[v])]
            ds=max(mult[v] for v in orb)
            for j,v in enumerate(sl):
                right_slot[v]=sl[(j+ds)%len(sl)]
        assert np.array_equal(np.sort(right_slot),np.arange(M))
        right=right_slot%S
        assert np.array_equal(np.bincount(right,minlength=S),mult)
        signs=np.where(right==fwd[left],1,-1)
        assert np.all((signs==1)|(right==back[left]))
        nnegative+=np.sum(signs==-1)
        recovered=(signs[:,None]*(contract[right]-contract[left]))%3
        assert np.all(recovered==np.array([x[i]%3,x[i]//3]))
    print('One complete native F9 protocol, 16 targets, 32768 fair seeds per target,',
          16*M,'decodes;',nnegative,'reverse shifts; complete slot law checked for every target.')
    print('Small protocol message lengths with two Boolean coordinates per trit:',18,18,len(cells),len(cells))


def main():
    P=solve_row(2,8,2)
    print('F3 formal two-entry polynomial with degree cap 8, gap 2:',P)
    mono={}
    for (i,j),v in P.items():
        mono[i]=(mono.get(i,0)+v)%3
    assert {k:v for k,v in mono.items() if v}=={5:2,7:2}
    H=compile_rows()
    print('243 real row tuples, 16 Boolean masks, both shifts:',243*16*2,'identities; all support sizes <=2')
    all_slots(H)

if __name__=='__main__':
    main()
