"""Check honest queries in the actual 16-target, gap-two archived instance."""
from pathlib import Path
from itertools import product
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"apir-char3-round/independent"))
from row_check import lowered


def rank2(maskrows):
    basis={}
    for v in maskrows:
        x=int(v)
        while x:
            p=x.bit_length()-1
            if p not in basis:
                basis[p]=x
                break
            x ^= basis[p]
    return len(basis)


def main():
    radix=3**np.arange(9)
    G=3**9; M=1<<(G-1).bit_length(); q=np.arange(G)
    trits=(q[:,None]//radix)%3
    lut=np.array([[lowered(l,tuple(j//3**k%3 for k in range(5))) for l in range(16)] for j in range(243)])
    H=np.zeros((G,16,16),dtype=np.uint8)
    cells=lambda z:[0]+[1+2*j+(z>>j&1) for j in range(4)]
    for z in range(16):
        idx=trits[:,cells(z)]@radix[:5]
        for i in range(16): H[:,i,z]=lut[idx,15^i^z]
    assert np.all(np.diagonal(H,axis1=1,axis2=2)==trits[:,0,None])
    ranks=[]
    for c in (0,1):
        masks=(H==c)@(2**np.arange(16))
        rr=np.array([rank2(rows) for rows in masks])
        ranks.append(rr)
        print('all 19683 physical queries F2-rank histogram c=',c,np.bincount(rr,minlength=17).tolist())
    # Members of the honest support. These also illustrate the full-constant slice assertion.
    const=np.logical_and.reduce([trits[:,1+2*j]==trits[:,2+2*j] for j in range(4)])
    assert int(sum(const))==243
    for c in (0,1):
        for t in (0,1,2):
            if t==c: continue
            sel=const & ((trits[:,0]==t)|(trits[:,0]==c))
            witness=q[sel&(ranks[c]==16)]
            assert len(witness)%2==1
            print('constant queries, colors',c,t,'full-rank count',len(witness),'first',witness[0])
    # Proof with the highest physical cell (index 8) never read: keep the z_3=0 halfcube.
    kept=np.arange(8)
    high=0 if M-G>=G//3 else 2
    # enumerate 3^5 formal constants; some never-read tables may share a value.
    result=[]
    for y in product(range(3),repeat=5):
        if y[0] not in (0,2): continue
        v=[y[0]]+[x for x in y[1:] for _ in range(2)]
        v[8]=high
        num=int(np.array(v)@radix)
        rows=((H[num,:8,:8]==0)@(2**kept)).tolist()
        if rank2(rows)!=8: continue
        for i in kept:
            d=np.zeros(9,dtype=int);d[cells(i)]=1
            num2=int(((v+ d)%3)@radix);num3=int(((v-d)%3)@radix)
            assert all((k<M-G)==(num<M-G) for k in (num2,num3))
            # forward map under equal multiplicities = +d; one orientation gives 0/2
            partner=num2 if y[0]==2 else num3
            assert trits[partner,0]==(2-y[0]) and int(H[num,i,i])==y[0]
            assert np.all((H[num,i,kept]==H[partner,i,kept])==(kept!=i))
        result.append((num,y,rows))
    assert len(result)%2==1
    print('first forced-row certificate q, constant parameters, bitmask rows, count:',result[0],len(result))

if __name__=='__main__': main()

def fourcheck():
    # On the clamped 3-cube count the integer weight of own-color. Find explicit second-adic certificate.
    hi=0 # M-G > G/3 in this instance.
    total=0; best=None
    for y in product(range(3),repeat=5):
        bits=np.array([int(lowered(8|l,y)==y[0]) for l in range(8)])
        total+=int(sum(bits))
        anf=bits.copy()
        for j in range(3):
            for p in range(8):
                if p&(1<<j): anf[p]^=anf[p^(1<<j)]
        if sum(bits)%4==0: continue
        mask=max(np.flatnonzero(anf),key=lambda v:int(v).bit_count())
        sub=[v for v in range(8) if (v&mask)==v]
        hist=[sum(lowered(8|l,y)==c for l in sub) for c in (0,1,2)]
        if int(mask).bit_count()>=2 and (best is None or int(mask).bit_count()>best[0]):
            best=(int(mask).bit_count(),y,int(mask),hist)
    assert total==3**4*(2**3+2) and total%4==2 and best is not None
    print('own-color integer weight sum / best odd subcube (dimension,table tuple,mask,three weights):',total,best)

if __name__=='__main__': fourcheck()
