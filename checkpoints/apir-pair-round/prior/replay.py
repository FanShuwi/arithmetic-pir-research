"""Replay only the archived three-phase/order-six baseline on representative keys."""
import sys
import importlib.util
from itertools import combinations
from pathlib import Path
from flint import fmpz_mat

def run(check):
    spec = importlib.util.spec_from_file_location("archived", check)
    archived = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(archived)
    target = [0]*255+[1]
    by_phase=[archived.rows(p,(0,0,0,0)) for p in range(3)]
    proof=[]
    for ps in list(combinations(range(3),2))+[(0,1,2)]:
        rows=sum((by_phase[p] for p in ps),[])
        ranks=fmpz_mat(rows).rank(),fmpz_mat(rows+[target]).rank()
        proof.append(ranks)
        print("phases",ps,"rank before and after appending target",ranks)
    assert sorted(proof[:3])==[(110,111),(110,111),(184,185)] and proof[3]==(199,199)
    order=archived.exact_order(sum(by_phase,[]),target)
    assert order==6
    print("restricted 256-column native fixture; joint minimum positive integer scale",order)

if __name__=="__main__":
    archive=Path(__file__).resolve().parents[2]/"apir-carry-round"/"actual"/"check.py"
    run(Path(sys.argv[1]) if len(sys.argv)>1 else archive)
