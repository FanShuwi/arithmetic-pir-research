from itertools import combinations
from pathlib import Path
import z3

D=4; N=1<<D
left=[z3.BitVec(f'l{x}',N) for x in range(N)]
S=z3.SolverFor('QF_BV')
for i,j in combinations(range(D),2):
    k=1<<i|1<<j
    for o in range(N):
        if o&k: continue
        r=z3.BitVec(f'r_{k}_{o}',N)
        for sub in range(N):
            if sub&~k: continue
            x=o|sub; e=1<<(x^k)
            S.add(z3.Or(left[x]==e,r==e,left[x]^r==e))
print(S.check())
