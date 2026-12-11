"""Encode arbitrary local Boolean answers and arbitrary edge Boolean decoders, then verify RUP."""
from itertools import combinations,product
from pathlib import Path
import os,gzip,subprocess,tempfile
D=Path(__file__).parent

def problem():
    variables={}; rows=[]
    def var(*key):
        return variables.setdefault(key,len(variables)+1)
    dbs=[b for b in range(1,2**16) if b.bit_count()<=2]
    for j,k in combinations(range(4),2):
        m=1<<j|1<<k
        for x in range(16):
            o=x&~m; target=x^m
            for b in dbs:
                bit=b>>target&1
                left=var('left',x,b);right=var('right',m,o,b)
                for p,q in product((0,1),repeat=2):
                    pre=[-left if p else left,-right if q else right]
                    if p==q==0:
                        if bit:rows.append(tuple(pre))
                    else:
                        dec=var('dec',m,x,p,q)
                        rows.append(tuple(pre+[dec if bit else -dec]))
    return len(variables),rows

def check(rows,proof):
    db=dict(enumerate(rows,start=1));cnt=0;empty=False
    for line in proof:
        fields=line.split()
        if fields[1]=='d':
            for j in fields[2:-1]:db.pop(int(j),None)
            continue
        ints=list(map(int,fields));k=ints.index(0); facts=tuple(ints[1:k]); hints=ints[k+1:-1]
        assert ints[-1]==0 and all(h>0 for h in hints) and ints[0] not in db
        # Falsify the proposed clause; selected hints must successively produce units and a conflict.
        vals={abs(u):u<0 for u in facts}
        assert len(vals)==len(facts)
        conflict=False
        for idx,h in enumerate(hints):
            c=db[h]
            pending=[u for u in c if abs(u) not in vals]
            assert not any(vals.get(abs(u))==(u>0) for u in c)
            assert len(pending)<=1
            if not pending:
                assert idx==len(hints)-1
                conflict=True
            else:
                u=pending[0];vals[abs(u)]=u>0
        assert conflict
        db[ints[0]]=facts;cnt+=1
        if not facts:empty=True
    assert empty
    print('RUP additions independently checked:',cnt,'; empty clause verified')

def main():
    import sys
    variables,rows=problem()
    print('Boolean scalar arbitrary local answers: 137 databases, 96 edges,',variables,'variables,',len(rows),'clauses',flush=True)
    if '--build' in sys.argv:
        exe=os.environ.get('CADICAL','/workspace/pir-dec03/toolchain/lean-4.19.0-linux/bin/cadical')
        with tempfile.TemporaryDirectory() as wd:
            prob=Path(wd)/'in.cnf';pr=Path(wd)/'proof.lrat'
            with prob.open('w') as f:
                print('p cnf',variables,len(rows),file=f)
                for row in rows:print(*row,0,file=f)
            rc=subprocess.run([exe,'--plain','--lrat','--no-binary','-q',str(prob),str(pr)]).returncode
            assert rc==20
            with gzip.open(D/'nonlinear.lrat.gz','wb') as f:f.write(pr.read_bytes())
    with gzip.open(D/'nonlinear.lrat.gz','rt') as f:check(rows,f)
if __name__=='__main__':main()
