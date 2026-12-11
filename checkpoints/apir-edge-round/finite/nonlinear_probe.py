"""Small exact nonlinear test; only unsat can certify a lower bound."""
from itertools import combinations
import z3,sys
d=4;n=1<<d
pweight=int(sys.argv[1]) if len(sys.argv)>1 else 1
inputs=[s for s in range(1<<n) if s.bit_count()<=pweight]
memo={}
def label(v,i):
    if i==0:return z3.BoolVal(False)
    if (v,i) not in memo:memo[v,i]=z3.Bool(f'z_{v}_{i}')
    return memo[v,i]
S=z3.SolverFor('QF_BV');S.set(timeout=12000)
for a,b in combinations(range(d),2):
    k=1<<a|1<<b
    for x in range(n):
        o=x&~k
        # Direct decoder truth-table constraints: value at 00=0 by normalization.
        table=(z3.BoolVal(False),*[z3.Bool(f'dec_{k}_{x}_{j}') for j in (1,2,3)])
        for db in inputs[1:]:
            l,r=label(x,db),label(n+k*n+o,db)
            val=z3.If(l,z3.If(r,table[3],table[2]),z3.If(r,table[1],table[0]))
            S.add(val if db>>(x^k)&1 else z3.Not(val))
print('weight',pweight,'databases',len(inputs),S.check(),flush=True)
