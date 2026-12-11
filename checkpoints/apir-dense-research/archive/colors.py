"""One fixed right seed, actual selected finite primitive. Zero error on all databases."""
from itertools import product
import finite

def dot(v,w):
    return sum(x*y for x,y in zip(v,w))%3

def main():
    db=list(product(range(3),repeat=3))
    for gauge in [(0,0,0,0),(0,0,1,0),(0,0,0,1)]:
        raw,r,b,d,H,U,rem=finite.one(0,[32]*9,gauge)
        bad=set(tuple(v) for v in db if any(dot(h,v) and all(dot(row,v)==0 for row in ui) for h,ui in zip(H,U)))
        adj=[sum(1<<j for j,w in enumerate(db) if j!=i and tuple((x-y)%3 for x,y in zip(v,w)) not in bad) for i,v in enumerate(db)]
        best=[]
        def search(clique, pool):
            nonlocal best
            if len(clique)>len(best):best=clique
            while pool and len(clique)+pool.bit_count()>len(best):
                bit=pool&-pool;i=bit.bit_length()-1;pool-=bit
                search(clique+[i],pool&adj[i])
        # Translation invariance means some optimum fiber contains the origin.
        search([0],adj[0])
        lower=next(w for w in range(4) if 3**w*len(best)>=27)
        print(gauge, 'bad nonzero ternary differences',len(bad),'exact fiber upper',len(best),'max fiber witness',[db[i] for i in best], 'arbitrary fixed-width lower/linear upper',lower,r)
        assert lower==r
if __name__=='__main__': main()
