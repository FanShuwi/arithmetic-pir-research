from itertools import product
from collections import Counter
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'apir-char3-round'/'independent'))
from row_check import lowered

def transform(f):
    a=f[:]
    for k in range(len(f).bit_length()-1):
        for j in range(len(f)):
            if j&(1<<k)==0:
                x,y=a[j],a[j+(1<<k)]
                a[j],a[j+(1<<k)]=x+y,x-y
    return a

def slot(q,v):
    G=3**9; M=1<<(G-1).bit_length()
    orbit=[tuple((x+j*b)%3 for x,b in zip(q,v)) for j in range(3)]
    ids=[sum(x*3**k for k,x in enumerate(vec)) for vec in orbit]
    i=ids.index(min(ids))
    order=ids[i:]+ids[:i]
    groups=[[j for j in [r,r+G] if j<M] for r in order]
    d=max(map(len,groups)); sl=sum(groups,[])
    return {z:(sl[(k+d)%len(sl)]%G) for k,z in enumerate(sl)}

if __name__=='__main__':
    G=3**9; M=1<<(G-1).bit_length()
    last=0 if M-G>=G//3 else 2
    # Restrict to physical bit 3 fixed at 0, avoiding the most significant table cell (bit 3, assignment 1).
    n=3; totals=[0]*8; ranks=Counter(); best=None; nedges=0
    for y in product(range(3),repeat=5):
        q=(y[0],y[1],y[1],y[2],y[2],y[3],y[3],y[4],last)
        f=[int(lowered(8+lam,y)==y[0]) for lam in range(8)]
        totals=[a+b for a,b in zip(totals,f)]
        wh=transform(f)
        if wh[-1]:
            rk=sum(bool(v) for v in wh)
            ranks[rk]+=1
            if best is None or rk>best[0]:best=(rk,q,y,f,wh)
        qi=sum(v*3**k for k,v in enumerate(q))
        for i in range(8):
            direction=(1,)+tuple(int(((i>>j)&1)==b) for j in range(4) for b in (0,1))
            shift=tuple((v+d)%3 for v,d in zip(q,direction))
            pre=tuple((v-d)%3 for v,d in zip(q,direction))
            pm=slot(q,direction)
            si=sum(v*3**j for j,v in enumerate(shift)); pi=sum(v*3**j for j,v in enumerate(pre))
            assert pm[qi]==si and pm[pi]==qi
            nedges+=2
    assert totals==[81]*7+[243]
    print('frozen cell trit, address images per trial, endpoint orientations checked:',last,3**5,nedges)
    print('sum over constant-pattern honest observations of own-color indicator:',totals)
    print('full real degree slices by rational Walsh rank:',sorted(ranks.items()))
    print('maximum rank witness (rank, honest physical q, common local y, agreement row, Walsh numerators):',best)
