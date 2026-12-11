"""Field-two proof kernel: two independently address-selected affine layouts and the common physical certificate."""
from math import comb
from dense_check import B, M, mom_from_low, shift
from random import Random

def pack(vs):
    return sum((v&1)<<i for i,v in enumerate(vs))

def basis(vs):
    out={}
    for new in vs:
        w=new
        while w and w.bit_length() in out:
            w^=out[w.bit_length()]
        if w: out[w.bit_length()]=w
    return out

def contains(Bs,w):
    while w and w.bit_length() in Bs: w^=Bs[w.bit_length()]
    return not w

def monom(e):
    return [pack(int((z&m)==m) for z in range(M))
            for m in range(M) if m.bit_count()<=e]

def perm(seed,x,axis):
    # A map from the genuine complete two-child query into affine label permutations.
    rr=Random(17*axis+sum((2*k+1)*q for k,q in enumerate(seed)))
    mask=rr.randrange(M); v=x^mask
    for _ in range(B+5):
        a,b=rr.sample(range(B),2)
        v ^= ((v>>a)&1)<<b
    return v

def tables(seed):
    tab=[[perm(seed,z,axis) for z in range(M)] for axis in (1,2)]
    assert all(len(set(row))==M for row in tab)
    return tab

def cell(lp,rp,i):
    return pack(int(lp[z]>>(B-1)==lp[i]>>(B-1) and rp[z]>>(B-1)==rp[i]>>(B-1))
                for z in range(M))

def linear_form_null(rows,block,i):
    # Identify a binary dependence among column vectors on the block containing i.
    packed=(sum(((r>>i)&1)<<k for k,r in enumerate(rows)))
    table={0:0}
    for z in range(M):
        if z==i or not(block>>z&1):continue
        v=sum(((r>>z)&1)<<k for k,r in enumerate(rows))
        table.update({j^v: w^(1<<z) for j,w in list(table.items()) if (j^v) not in table})
    return None if packed not in table else table[packed]^(1<<i)

def main():
    rng=Random(621); lkeys=[rng.randrange(2) for _ in range(M)];rkeys=[rng.randrange(2) for _ in range(M)]
    l=mom_from_low(lkeys); r=mom_from_low(rkeys)
    left=l+r
    lmaps=tables(left)
    child1=pack(lkeys); child2=pack(rkeys)
    # Width one dense operator, with both first/second amplitudes depending on the complete local query.
    ll=pack((lmaps[0][z].bit_count()//2)&1 for z in range(M))
    lr=pack((lmaps[1][u].bit_count()//2)&1 for u in range(M))
    rm=monom(2); rmspan=basis(rm)
    assert len(rmspan)==sum(comb(B,j) for j in range(3))
    star=0;found=0;ties=0; multiplications=0
    # Sample several true right sites, enough to test layouts changing row and column bit order.
    for i,j in [(i,(11*i+offset)%M) for i in range(16) for offset in (3,7,13,30)]:
        rr=shift(l,i)+shift(r,j); rmap=tables(rr)
        if any(m[0][i]>>(B-1)==m[1][j]>>(B-1) for m in [lmaps,rmap]):
            ties+=1;continue
        I=cell(lmaps[0],rmap[0],i); J=cell(lmaps[1],rmap[1],j)
        assert contains(rmspan,I) and contains(rmspan,J)
        assert all((lmaps[0][z]>=lmaps[1][u])==(lmaps[0][i]>=lmaps[1][j])
                   and (rmap[0][z]>=rmap[1][u])==(rmap[0][i]>=rmap[1][j])
                   for z in range(M) if I>>z&1 for u in range(M) if J>>u&1)
        rl=pack((rmap[0][z].bit_count()//2)&1 for z in range(M))
        r2=pack((rmap[1][u].bit_count()//2)&1 for u in range(M))
        Uw=[child1,ll]; Vw=[child2^(1<<j),r2]
        for W,F in [(Uw,I),(Vw,J)]:
            lift=basis(w&f for w in W for f in rm)
            for w in W: assert contains(lift,w&F);multiplications+=1
        g=linear_form_null(Uw,I,i); h=linear_form_null(Vw,J,j)
        star+=1
        if g is None or h is None: continue
        for W,amp1,amp2 in ((lmaps,ll,lr),(rmap,rl,r2)):
            v=sum(1 for z in range(M) if (g& amp1)>>z&1
                  for u in range(M) if (h & amp2)>>u&1 and W[0][z]>=W[1][u])%2
            assert v==0
        assert ((g>>i)&(h>>j)&1)==1
        found+=1
    print('true dyadic product edges calibrated:',star+ties,'ordinary among them:',star)
    print('multiplier-space membership checks:',multiplications,'RM dimension:',len(rmspan),
          'complete binary null witnesses:',found)
    assert found and star and ties

if __name__=='__main__':main()
