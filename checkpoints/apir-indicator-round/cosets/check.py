"""Classify affine marginal-consistent supports of the exact four-position-bit lowering."""
from itertools import product
from collections import Counter,defaultdict
from pathlib import Path
import sys,json
import numpy as np
from flint import fmpz_mat
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'apir-char3-round/independent'))
from row_check import lowered
def run():
    tab=np.array([[lowered(l,tuple((s//3**j)%3 for j in range(5))) for l in range(16)] for s in range(243)])
    rad=3**np.arange(9); y=(np.arange(19683)[:,None]//rad)%3
    H=np.empty((19683,16,16),dtype=np.int8)
    for z in range(16):
        ix=[0]+[1+2*j+((z>>j)&1) for j in range(4)]
        H[:,:,z]=tab[(y[:,ix]@rad[:5])[:,None],(15^z^np.arange(16))[None,:]]
    data=defaultdict(lambda:[0,0,0,0,None])
    for s,t in enumerate(y):
        key=tuple(int((t[1+2*j]+t[2+2*j]-t[0])%3) for j in range(4))
        pure=all(t[1+2*j]==t[2+2*j] for j in range(4))
        u,v=[(H[s]==c).astype(int).tolist() for c in (0,1)]
        ru,rv=[fmpz_mat(a).rank() for a in (u,v)]
        rs=fmpz_mat(u+v).rank()
        rec=data[key]
        rec[0]+=1; rec[1]=max(rec[1],rs); rec[2]=max(rec[2],rs if pure else 0)
        rec[3]+=min(ru,rv)==16
        if min(ru,rv)==16 and rec[-1] is None: rec[-1]=[s,int(fmpz_mat(u).det()),int(fmpz_mat(v).det())]
    assert len(data)==81 and {x[0] for x in data.values()}=={243}
    print('distribution (max stacked, max pure stacked, contains simultaneous full):',sorted(Counter((x[1],x[2],x[3]>0) for x in data.values()).items()))
    print('min/max number of simultaneous full queries per coset:',min(x[3] for x in data.values()),max(x[3] for x in data.values()))
    Path(__file__).with_name('certificates.json').write_text(json.dumps({str(k):v for k,v in data.items()},indent=1)+'\n')
if __name__=='__main__': run()
