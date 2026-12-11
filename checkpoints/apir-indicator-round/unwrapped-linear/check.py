"""Exact sparse dual certificate on an integer box, computed by 16 honest differences."""
from itertools import product
from collections import Counter
import json
from pathlib import Path

def main():
    collected=Counter(); rhs=0; rows=[]; points=set(); dualnorm=0
    for bits in product((0,1),repeat=3):
        a,b,c=bits
        v=(1,a,b,c)
        sign=(-1)**sum(bits)
        # +e1 applied to both terms to keep the physical box nonnegative.
        for q in ((0,1-a,0,0),(1,1,1-b,1-c)):
            dest=tuple(x+y for x,y in zip(q,v))
            rows.append(dict(i=bits,q=q,end=dest,signed_multiplicity=sign))
            points.update((q,dest)); rhs+=sign*(bits==(0,0,0))
            for k,w in enumerate(v):
                collected[q,k]-=sign*w
                collected[dest,k]+=sign*w
            dualnorm+=abs(sign)
    assert not any(collected.values())
    assert rhs==2 and rhs%3==2
    bounds=[(min(q[k] for q in points),max(q[k] for q in points)) for k in range(4)]
    assert bounds==[(0,2),(0,2),(0,1),(0,1)]
    print('physical bounds:',bounds,'different addresses used:',len(points))
    print('signed equations:',len(rows),'ell-one norm:',dualnorm,'nonzero LHS coefficients:',sum(v!=0 for v in collected.values()),'integer RHS:',rhs,'mod 3:',rhs%3)
    Path(__file__).with_name('certificate.json').write_text(json.dumps(rows,indent=2)+'\n')

if __name__=='__main__':
    main()
