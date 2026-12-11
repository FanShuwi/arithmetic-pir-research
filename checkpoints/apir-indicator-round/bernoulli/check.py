from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'apir-char3-round/independent'))
from row_check import lowered
import numpy as np
from itertools import product
from collections import Counter

def main():
    ids=np.arange(1<<16,dtype=np.int32)
    targets=np.arange(16)
    bits=((ids[:,None]>>targets)&1).astype(np.int16)
    signs=1-2*bits
    v=np.zeros((16,9),dtype=np.int16)
    for i in targets:
        v[i,[0]+[1+2*j+(i>>j&1) for j in range(4)]]=1
    q=bits@v%3
    loc=(q@(3**np.arange(9))).astype(np.int32)
    image=np.unique(loc); J=len(image)
    counts=np.bincount(loc,minlength=3**9)
    H=np.empty((J,16,16),dtype=np.int8)
    table=np.array([[lowered(l,y) for l in range(16)] for y in product(range(3),repeat=5)])
    trits=(image[:,None]//(3**np.arange(9)))%3
    for z in targets:
        use=[0]+[1+2*j+(z>>j&1) for j in range(4)]
        H[:,:,z]=table[(trits[:,use]@(3**np.arange(4,-1,-1)))[:,None],(15^z^targets)[None,:]]
    codes=np.searchsorted(image,loc)
    support=np.zeros((16,2),dtype=int)
    both=np.ones(J,dtype=bool)
    for i in targets:
        partner=ids^(1<<i)
        assert np.array_equal(np.bincount(loc[partner],minlength=3**9),counts)
        assert np.array_equal(q[partner],(q+signs[:,i,None]*v[i])%3)
        left=H[codes,i,:]; right=H[codes[partner],i,:]
        delta=(right-left)%3
        assert np.all(delta[:,targets!=i]==0)
        assert np.all(delta[:,i]==(signs[:,i]%3))
        avail=[]
        for s in (0,1):
            sub=np.unique(codes[bits[:,i]==s])
            support[i,s]=len(sub)
            avail.append(np.isin(np.arange(J),sub))
        both &= avail[0]&avail[1]
    ranks=Counter()
    def r2(rows):
        piv={}
        for value in rows:
            value=int(value)
            while value:
                j=value.bit_length()
                if j not in piv:
                    piv[j]=value
                    break
                value^=piv[j]
        return len(piv)
    for k in range(J):
        d=(H[k]==H[k].diagonal()[:,None])@(1<<targets)
        ranks[r2([*d,65535])-1]+=1
    print('selected-color site width lower bound histogram F2:',sorted(ranks.items()))
    print('fixed S vector',v.shape,'seeds',len(ids),'full joint address support',J)
    print('per-target conditional support sizes (+,-):',support.tolist())
    print('common sites permitting both signs for every target',int(both.sum()))
    print('multiplicities (number of addresses for each value):',list(zip(*[a.tolist() for a in np.unique(counts[image],return_counts=True)])))
    print('joint marginals compared for each target; all',16*len(ids),'seed/target signs and row differences verified')
if __name__=='__main__': main()
