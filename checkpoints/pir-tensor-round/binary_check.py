"""Exact checks of the graph argument and of the necessary defect."""
from itertools import product
from collections import Counter


def bitpar(x):
    return x.bit_count() & 1


def make_graph(n, edges):
    rows = [0]*n
    for a,b in edges:
        rows[a] |= 1<<b
        rows[b] |= 1<<a
    return rows


def polar_image(rows):
    image = {0}
    for r in rows:
        image |= {v ^ r for v in image}
    return image


def val(rows, x):
    return sum(bitpar(row & ((1<<i)-1) & x)
               for i,row in enumerate(rows) if (x>>i)&1) & 1


def biases(rows):
    table = [(-1)**val(rows,x) for x in range(1<<len(rows))]
    for i in range(len(rows)):
        for j in range(len(table)):
            if j & (1<<i):
                a,b=table[j^(1<<i)],table[j]
                table[j^(1<<i)],table[j]=a+b,a-b
    return {x:c for x,c in enumerate(table) if c}


def examples():
    for m in (1,2,3):
        n=3*m+1
        a=(1<<m)-1
        b=a<<m
        c=b<<m
        target=1<<(n-1)
        rows=make_graph(n,((i,j) for i in range(3*m)
                           for j in range(i) if i//m!=j//m))
        img=polar_image(rows)
        assert img=={0,a^b,b^c,a^c}
        corr=Counter()
        for x in range(1<<n):
            P=(bitpar(x&(target^a)) ^ val(rows,x), bitpar(x&(a^b)), bitpar(x&(a^c)))
            assert P[0]^(P[1]*P[2])==bool(x&target)
            for blend in range(8):
                corr[blend] += (-1)**(bitpar(x&target)+sum(P[k] for k in range(3) if (blend>>k)&1))
        defects=[]
        for blend,z in sorted(corr.items()):
            if not blend & 1:
                assert z==0
                continue
            assert abs(z)==1<<(n-1)
            lin=a ^ ((a^b) if blend&2 else 0) ^ ((a^c) if blend&4 else 0)
            defects.append(min((lin^r).bit_count() for r in img))
        assert defects==[m]*4
        print("complete tripartite, block",m,"nonzero correlation defects",defects)


def graph_checks():
    # A dense bipartition. No enumeration of query laws is involved.
    rows=make_graph(9, [(i,j) for i in range(4) for j in range(4,9) if j-i!=4])
    img=polar_image(rows)
    spec=biases(rows)
    assert set(spec)==img
    assert all(v*v*len(img)==1<<18 for v in spec.values())
    print("bipartite: Walsh support = image, cardinality",len(spec))
    for n in (3,5,7):
        rows=make_graph(n,[(i,(i+1)%n) for i in range(n)])
        img=polar_image(rows)
        spec=biases(rows)
        assert len(img)==1<<(n-1) and set(spec)=={u^1 for u in img}
        assert all(v*v*len(img)==1<<(2*n) for v in spec.values())
        print("odd cycle length",n,"rank",n-1,"radical defect",1)


if __name__ == "__main__":
    examples()
    graph_checks()
