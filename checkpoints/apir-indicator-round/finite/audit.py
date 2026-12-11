"""Enumerate the complete nine-trit query support of the archived four-index-bit example."""
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys, json
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"apir-char3-round/independent"))
from row_check import lowered
import numpy as np
from flint import fmpz_mat
from math import prod

def main():
    t=9; n=16; total=3**t
    table=np.array([[lowered(lam,tuple((s//3**j)%3 for j in range(5))) for lam in range(n)] for s in range(3**5)],dtype=np.int8)
    trits=np.array([[(q//3**j)%3 for j in range(t)] for q in range(total)],dtype=np.int16)
    H=np.empty((total,n,n),dtype=np.int8)
    idx=np.arange(n)
    for z in range(n):
        reads=[0]+[1+2*j+(z>>j&1) for j in range(4)]
        H[:,:,z]=table[(trits[:,reads]@(3**np.arange(5)))[:,None],(15^z^idx)[None,:]]
    phase=Counter(); ranks=Counter(); dets=Counter(); allminor={}
    hist=Counter(); diag=Counter(); sn=Counter(); sample={}
    # Source encoding bijects each trit address to one or two slots. All addresses occur.
    for q in range(total):
        a=(H[q]==0).astype(int); b=(H[q]==1).astype(int)
        v=(H[q]-H[q,:,0,None])%3 # row-centering, not an allowed edge rule in general
        m0,m1,both=[fmpz_mat(x.tolist()) for x in (a,b,np.vstack((a,b)))]
        r0,r1,rs=m0.rank(),m1.rank(),both.rank()
        ranks[r0,r1,rs]+=1
        phase[rs]+=1
        if (r0,r1,rs) not in sample: sample[r0,r1,rs]=q
        if r0==r1==16 and len(allminor)<5: allminor[q]=[int(m0.det()),int(m1.det())]
        # A different implementation: sort table indices by diagonal values on each root/trit-orbit.
        # Extract two orbit-relative indicators using +delta(i) shifts.
    print('complete trit address count',total)
    print('joint ranks (#distinct categories)',len(ranks))
    print('marginal rational ranks, [H=0], [H=1], stacked:')
    for col in range(3):
        h=Counter()
        for tup,count in ranks.items(): h[tup[col]]+=count
        print(sorted(h.items()))
    out=dict(joint=[[list(tup),count,sample[tup]] for tup,count in sorted(ranks.items())],full_examples=allminor)
    print('full-rank pair exact determinants',allminor)
    print('pair full freq',sum(v for k,v in ranks.items() if k[:2]==(16,16)))
    d=Path(__file__).parent; (d/'ranks.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    # checksum signed edge identities for both indicators and all possible orientations, including stationary off-target
    radix=3**np.arange(t)
    edges=0
    for i in range(n):
        shift=np.zeros(t,dtype=int); shift[[0]+[1+2*j+(i>>j&1) for j in range(4)]]=1
        for sign in (1,-1):
            succ=((trits+sign*shift)%3)@radix
            a=H[succ,i,:]; b=H[:,i,:]
            for k in range(2):
                diff=(a==k).astype(np.int8)-(b==k).astype(np.int8)
                assert not np.any(diff[:,idx!=i])
            assert np.all(a[:,i]!=b[:,i])
            edges+=total
    print('all site addresses, targets and both allowed signs:',edges)

if __name__=='__main__': main()
