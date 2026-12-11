"""Rank certificates for row-wise, edge-dependent scalar recoloring, using actual slot law."""
from pathlib import Path
from itertools import product
from collections import Counter
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'apir-char3-round/independent'))
from row_check import lowered
import numpy as np

def rank2(rows):
    piv={}
    for v in map(int,rows):
        while v:
            j=v.bit_length()
            if j not in piv:
                piv[j]=v
                break
            v^=piv[j]
    return len(piv)

def main():
    vals=np.array([[lowered(l,tuple(y)) for l in range(16)] for y in product(range(3),repeat=5)],dtype=np.int8)
    t=9; S=3**t; M=1<<(S-1).bit_length()
    addr=np.arange(S,dtype=np.int32)
    digits=(addr[:,None]//(3**np.arange(9)))%3
    mult=1+(addr<M-S)
    rows=np.zeros((S,16),dtype=np.int32); eligible=np.zeros((S,16),dtype=bool)
    idx=np.arange(16)
    bits=(1<<idx)
    tr=np.empty((S,16,16),dtype=np.int8)
    for z in idx:
        use=[0]+[1+2*j+(int(z)>>j&1) for j in range(4)]
        qcode=digits[:,use] @ (3**np.arange(4,-1,-1))
        tr[:,:,z]=vals[qcode[:,None],(15^int(z)^idx)[None,:]]
    for i in idx:
        use=[0]+[1+2*j+(int(i)>>j&1) for j in range(4)]
        v=np.zeros(9,dtype=int); v[use]=1
        plus=((digits+v)%3)@(3**np.arange(9))
        minus=((digits-v)%3)@(3**np.arange(9))
        h=tr[:,i,:]; target=h[:,i]
        sees_plus=np.any(h==(target[:,None]+1)%3,axis=1)
        sees_minus=np.any(h==(target[:,None]-1)%3,axis=1)
        eligible[:,i]=((~sees_plus)|(mult+mult[plus]>mult[minus])) & ((~sees_minus)|(mult+mult[minus]>mult[plus]))
        rows[:,i]=(h==target[:,None])@bits
    hist=Counter(); ex={}
    for q,r in enumerate(rows):
        good=r[eligible[q]]
        # rank of span of D mod the constant database functional is rank(D;1)-1.
        lb=rank2([*good,65535])-1
        hist[lb]+=1
        ex.setdefault(lb,q)
    consts=np.all(digits[:,1::2]==digits[:,2::2],axis=1)
    parity=np.sum(tr[:,0,:]==tr[:,0,0,None],axis=1)%2
    print('all-site selected-color F2 lower bounds:',sorted(hist.items()))
    print('q=1 normalized-rank bound:',rank2([*rows[1,eligible[1]],65535])-1)
    print('constant sites',sum(consts),'odd target-fiber sizes',sum(parity[consts]),'and double slots',sum(parity[consts&(mult==2)]))
    f=tr[1,0,[15^l for l in range(16)]]
    print('q=1 equality mask values:',f.tolist())
    for c in range(3):
        v=(f==c).astype(np.int32)
        for j in range(4):
            for l in range(16):
                if l>>j&1: v[l]-=v[l^(1<<j)]
        print('color',c,'integer Moebius coefficients',v.tolist())
    assert hist[15]>0 and rows[1].size==16 and all(eligible[1])

if __name__=='__main__': main()
