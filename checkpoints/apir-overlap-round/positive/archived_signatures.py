"""Genuine Bernoulli raw counts; archived two-bit lowering as in codes/protocol_example.py."""
from collections import Counter
from fractions import Fraction

n=2
N=1<<n
def columns(b):
    total=b.bit_count()
    one=[sum(b>>s&1 for s in range(N) if s>>j&1) for j in range(n)]
    out=[]
    for z in range(N):
        entries=[one[j] if z>>j&1 else total-one[j] for j in range(n)]
        eta=(2*total-sum(entries))%3
        col=[(total-2*eta)%3,0,0,0,0]
        for j in range(n):
            col[1+2*j+(z>>j&1)]=eta
        out.append(tuple(col))
    return out

def H(col,i):
    return (col[0]+sum(col[1+2*j+(i>>j&1)] for j in range(n)))%3
allcols=[columns(b) for b in range(1<<N)]
state_hist=Counter(); supports=detect=0
for b,mat in enumerate(allcols):
    keys=[tuple(bool(x) for x in v) for v in mat]
    K=len(set(keys))
    state_hist[K]+=1
    for z,v in enumerate(mat):
        active={j for j in range(n) if v[1+2*j+(z>>j&1)]}
        supports+=len(active)
        assert keys.count(keys[z]) <= (1 << (n-len(active)))
        assert H(v,z)==b.bit_count()%3
        for j in range(n):
            t=z^(1<<j)
            got=(H(v,t)!=b.bit_count()%3)
            if got:
                detect+=1
                assert j in active
            paired=b^(1<<t)
            assert H(allcols[paired][z],t)==H(v,t)
            assert got or (H(allcols[paired][z],t)!=paired.bit_count()%3)
cnt=(1<<N)*N*n
print('Archived two-bit five-row ternary code on genuine count table:')
print('number of complete fair seeds',1<<N,'records',N,'ordered neighbor-coordinate evaluations',cnt)
print('K for nonzero support alone:',sorted(state_hist.items()))
print('mean fraction of active bits:',Fraction(supports,cnt),
      'mean fraction detected by diagonal-minus-neighbor:',Fraction(detect,cnt))
assert 2*supports>=cnt and 2*detect>=cnt
