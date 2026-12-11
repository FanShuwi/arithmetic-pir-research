"""Native F3, edgewise minimum over both canonical dense shifted frame banks."""
from itertools import product,combinations
from collections import Counter


def local_solver():
    table={}
    # All four translates, one minus among the four up to native signs.
    for y in product(range(3),repeat=4):
        best=4
        for a in product(range(3),repeat=4):
            residual=[(b-sum(c*(-1 if i==j else 1) for j,c in enumerate(a)))%3
                      for i,b in enumerate(y)]
            best=min(best,sum(c!=0 for c in a)+sum(c!=0 for c in residual))
        if 0 not in y:
            assert best==(1 if sum(c==2 for c in y)%2 else 2)
        if sum(c!=0 for c in y)<=2: assert best==sum(c!=0 for c in y)
        table[y]=best
    return table


def run():
    n=4;N=1<<n
    pairs=list(combinations(range(n),2))
    local=local_solver()
    hist=Counter()
    for edges in product(range(2),repeat=len(pairs)):
        # An attainable raw C, strictly upper triangular and zero diagonals.
        col=[sum((e<<i) for e,(i,j) in zip(edges,pairs) if j==k)
             for k in range(n)]
        def matrix_vector(v):
            y=0
            for j,c in enumerate(col):
                if v>>j&1:y^=c
            return y
        def sign(v):return (-1)**(v.bit_count()%2)
        g=[matrix_vector(1<<j)^sum(((col[b]>>j&1)<<b) for b in range(n)) for j in range(n)]
        img={0}
        for c in g:img|={x^c for x in img}
        qc=[sign(t&matrix_vector(t)) for t in range(N)]
        wh=[pow(N,-1,3)*sum(x*sign(v&t) for t,x in enumerate(qc))%3 for v in range(N)]
        size=len(img)
        assert sum(x!=0 for x in wh)==size
        for a,u in product(range(N),repeat=2):
            y=[wh[t^a^u] for t in range(N)]
            K={0,a,u,a^u}
            if len(K)<4:
                cost=size
            else:
                reps=[w for w in range(N) if w==min(w^v for v in K)]
                cost=sum(local[tuple(y[w^v] for v in sorted(K))] for w in reps)
                if not K<=img: assert cost==size
                else: assert cost in (size//4,size//2)
            hist[(size,cost)]+=1
    print('F3 genuine symmetric polar states, each an honest singleton section. Affine polar support / exact bilateral width / count:')
    for (sz,co),num in sorted(hist.items()):print(sz,co,num)
    print('total',sum(hist.values()))
if __name__=='__main__':run()
