from itertools import combinations
from pathlib import Path
from functools import reduce

def conj(entries,oper):return '('+f' {oper} '.join(entries)+')'

def build():
  n=16
  V=[f'l{x}' for x in range(n)]
  E={}; names=[]; clauses=[]
  for a,b in combinations(range(4),2):
    k=1<<a|1<<b
    for x in range(n):
        u=f'l{x}';v=f'r{k}_{x&~k}'
        if v not in V:V.append(v)
        i=x^k;e=1<<i;j=f'b{len(E)}'
        E[u,v]=(i,j);names.append(j)
        clauses.append(f'({j} = true ∨ {u} = {e} ∨ {v} = {e})')
        clauses.append(f'({j} = true → (({u} &&& {65535-e}) = ({v} &&& {65535-e}) ∧ (({u} ||| {v}) &&& {e}) ≠ 0))')
  cycles=0
  for u,w in combinations([f'l{x}' for x in range(n)],2):
    for v,b in combinations([j for j in V if (u,j) in E and (w,j) in E],2):
        es=[E[u,v],E[w,v],E[w,b],E[u,b]]
        cols={i for i,j in es}
        if len(cols)!=4:continue
        mask=65535-sum(1<<i for i in cols)
        lhs=conj((f'{j} = true' for i,j in es),'∧')
        rhs=conj((f'({h} &&& {mask}) = 0' for h in (u,v,w,b)),'∧')
        clauses.append('('+lhs+' → '+rhs+')');cycles+=1
  assert len(V)==40 and len(names)==96 and cycles==96
  return '\n'.join(['import Std.Tactic.BVDecide','set_option maxRecDepth 100000','set_option maxHeartbeats 0',
    'theorem projective_support_unsat ('+' '.join(V)+' : BitVec 16) ('+' '.join(names)+' : Bool) :','    ¬ ('+' ∧\n       '.join(clauses)+') := by','  bv_decide','#print axioms projective_support_unsat',''])
if __name__=='__main__': Path(__file__).with_name('ProjectiveSupport.lean').write_text(build())
