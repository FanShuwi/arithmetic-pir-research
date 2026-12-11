from itertools import combinations
from pathlib import Path

def build():
    n=16
    labels=[f'l{x}' for x in range(n)]
    clauses=[]
    for i,j in combinations(range(4),2):
        k=1<<i|1<<j
        for o in range(n):
            if o&k:continue
            r=f'r{k}_{o}'; labels.append(r)
            for x in range(n):
                if x&~k != o:continue
                e=1<<(x^k)
                clauses.append(f'({f"l{x}"} = {e} ∨ {r} = {e} ∨ (l{x} ^^^ {r}) = {e})')
    out=['import Std.Tactic.BVDecide','set_option maxRecDepth 20000','set_option maxHeartbeats 0','theorem no_width_one ('+' '.join(labels)+' : BitVec 16) :','    ¬ ('+' ∧\n       '.join(clauses)+') := by','  bv_decide','#print axioms no_width_one','']
    return '\n'.join(out)

if __name__=='__main__': Path(__file__).with_name('NoWidthOne.lean').write_text(build())
