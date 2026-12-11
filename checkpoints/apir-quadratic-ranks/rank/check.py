"""Exact F2 interpolation and integer PIR coefficient certificates."""
from itertools import combinations
from math import prod
from random import Random


def monomials(n):
    return [0] + [1 << i for i in range(n)] + [
        (1 << i) | (1 << j) for i,j in combinations(range(n),2)]


def eval_vectors(n):
    return [sum(int((a & t) == a) << j for j,a in enumerate(monomials(n)))
            for t in range(1 << n)]


def insert(v, basis):
    while v:
        j = v.bit_length()-1
        if j not in basis:
            basis[j] = v
            return True
        v ^= basis[j]
    return False


def duals(rows,ncols):
    """Find evaluations-to-coefficients dual basis over F2."""
    m=len(rows)
    aug=[x+(1<<(ncols+i)) for i,x in enumerate(rows)]
    pivots=[]
    for k in range(ncols):
        j=len(pivots)
        idx=next((i for i in range(j,m) if (aug[i]>>k)&1),None)
        if idx is None:
            continue
        aug[idx],aug[j]=aug[j],aug[idx]
        for i in range(m):
            if i!=j and (aug[i]>>k)&1:
                aug[i]^=aug[j]
        pivots.append(k)
    assert len(pivots)==m
    return [sum(((aug[i]>>(ncols+t))&1)<<k for i,k in enumerate(pivots)) for t in range(m)]


def partition(n):
    if n==5:
        return [[x for x in range(32) if x.bit_count()<=2],
                [x for x in range(32) if x.bit_count()>=3]]
    if n==6:
        return [
            [0,5,13,15,18,20,23,26,27,29,30,32,33,38,39,43,44,45,48,50,51,62],
            [6,7,8,12,16,17,19,21,28,31,34,35,37,40,41,52,54,55,56,61,63],
            [1,2,3,4,9,10,11,14,22,24,25,36,42,46,47,49,53,57,58,59,60]]
    raise ValueError(n)


def check(n):
    bins=partition(n)
    N=1<<n
    v=eval_vectors(n)
    K=len(monomials(n))
    assert sorted(x for cell in bins for x in cell)==list(range(N))
    cellnum={z:i for i,cell in enumerate(bins) for z in cell}
    polynomials={}
    for cell in bins:
        polys=duals([v[z] for z in cell],K)
        polynomials.update(zip(cell,polys))
    for x in range(N):
        for z in range(N):
            q=(polynomials[z]&v[x]).bit_count()&1
            h=(-1)**q
            ar=int(cellnum[z]==cellnum[x])
            assert ar-h*ar==2*int(z==x)
    print(f"n={n}: cells {list(map(len,bins))}; {N*N} exact integer identities, scale 2.")
    print(f"rank-one-plus-two necessary: {N} <= {K+1+2+6} (fails).")
    if n==6:
        print(f"F3 rank-two-plus-two necessary with no null rows or columns: {N} <= {2*K+16} (fails).")


def shortening_check(n):
    v=eval_vectors(n)
    N=1<<n
    K=len(monomials(n))
    for subset in range(1<<N):
        b={}
        for x in range(N):
            if not (subset>>x)&1:
                insert(v[x],b)
        assert (K-len(b))*N<=K*subset.bit_count()
    print(f"n={n}: shortened-code dimension verified on all {1<<N} subsets.")


def flat_check(n):
    """Check all 3-flat/column product identities on one exact signed instance."""
    rng = Random(2314)
    vectors = eval_vectors(n)
    N = len(vectors)
    polynomials = [rng.randrange(1 << len(monomials(n))) for _ in vectors]
    signs = [[(-1) ** ((v & q).bit_count() % 2) for q in polynomials] for v in vectors]
    right = [[rng.choice([-2, -1, 1, 2]) for _ in vectors] for _ in vectors]
    left = [[int(x == z) - signs[x][z]*right[x][z] for z in range(N)] for x in range(N)]
    flats = set()
    for u, v, w in combinations(range(1, N), 3):
        span = {0, u, v, w, u^v, u^w, v^w, u^v^w}
        if len(span) == 8:
            flats.update(tuple(sorted(x^offset for x in span)) for offset in range(N))
    for flat in sorted(flats):
        for z in range(N):
            diff = prod(left[x][z] for x in flat) - prod(right[x][z] for x in flat)
            expect = -signs[z][z]*prod(right[x][z] for x in flat if x != z) if z in flat else 0
            assert diff == expect
    print(f"n={n}: {len(flats)} affine 3-flats; {len(flats)*N} exact product identities.")


if __name__=="__main__":
    for n in (5,6):
        check(n)
    shortening_check(3)
    flat_check(4)
