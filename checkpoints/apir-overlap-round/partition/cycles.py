"""Direct construction of all cycle-product edges in two concrete marginals."""
from itertools import product

def trial(names):
    phys=range(16)
    blocks=[[z | (v<<2) for v in range(4)] for z in range(4)]
    keys=[sorted({i & name for i in phys}) for name in names]
    def address(mask):
        return tuple(sum(int((i & name)==val) for i in mask) for name,dom in zip(names,keys) for val in dom)
    paths=[]
    for block in blocks:
        path=[{block[0],block[3]}]
        for i in block:
            path.append(path[-1]^{i})
        assert address(path[0])==address(path[-1])
        paths.append(path)
    verts=list(product(range(4),repeat=4))
    lift=lambda t:set.union(*(paths[j][v] for j,v in enumerate(t)))
    q={t:address(lift(t)) for t in verts}
    edges=0
    wraps=0
    for t in verts:
        incident=set()
        b=lift(t)
        for j,v in enumerate(t):
            incident.add(blocks[j][v-1])
            i=blocks[j][v]
            incident.add(i)
            bp=b^{i}
            tp=list(t)
            tp[j]=(v+1)%4
            assert address(bp)==q[tuple(tp)]
            assert len(bp)%2 != len(b)%2
            if v==3:
                assert bp != lift(tuple(tp))
                wraps+=1
            edges+=1
        assert len(incident)==8
    print("names,lift vertices,distinct physical addresses,real edges,verified wraps",
          names,len(verts),len(set(q.values())),edges,wraps)

if __name__=='__main__':
    trial([7,11,1])
    trial([1,2])
