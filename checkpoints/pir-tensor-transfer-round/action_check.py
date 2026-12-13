"""Independent scalar matrices for the product representation and block-action tests.
Python 3, requires numpy.  No group algebra, filtered-cube or counting bound as input.
"""
from itertools import product
import numpy as np


def multiply(a, b, p):
    """Multiply in F_p[t_0,...,t_{j-1}] / (all t_i^2), coefficient axis last."""
    k = a.shape[-1]
    c = np.zeros_like(a)
    for t in range(k):
        j = t
        while True:
            c[..., t] += a[..., j] * b[..., t ^ j]
            if not j:
                break
            j = (j - 1) & t
    return c % p


def val(y, p):
    """Last two axes are leaves and coefficients. Combine leaves bottom-up."""
    while y.shape[-2] > 1:
        k = y.shape[-1] // 2
        left = y[..., ::2, :]
        right = y[..., 1::2, :]
        y = (multiply(left[..., :k], right[..., :k], p)
             + left[..., k:] + right[..., k:]) % p
    return y[..., 0, 0]


def scalar_matrices(d, p):
    """The basis directions of L, indexed by node and outer ring monomial.
    All actions on the scalar arrays are column matrix actions.
    """
    n = 2**d
    rows = n*n
    for j in range(d):
        for vtx in range(2**j):
            first = vtx << (d-j)
            half = 1 << (d-j-1)
            nextbit = 1 << j
            high = n-2*nextbit
            for m, case in product(range(2**j), 'uvw'):
                a = np.eye(rows+1, dtype=np.int64)
                for right in (0, 1):
                    start = first + right*half
                    if (case, right) in (('u', 0), ('v', 1)):
                        a[start*n+high+m, -1] += 1
                    if case == 'w':
                        a[start*n+high+nextbit+m, -1] += 1-2*right
                        continue
                    if (case == 'u') != bool(right):
                        continue
                    for h in range(half):
                        # D at child scales all terms of the leftmost leaf.
                        # Otherwise scale those involving the first right turn.
                        for t in range(n):
                            if t & (m | nextbit):
                                continue
                            if h and not (t & (1 << (d-h.bit_length()))):
                                continue
                            src = (start+h)*n+t
                            a[src+m+nextbit, src] -= 1
                yield (j, vtx, m, case), a % p


def check(d, p, entire):
    n = 1 << d
    w = n*n
    r = np.random.default_rng(40*d+p)
    if entire:
        a = np.arange(p**w, dtype=np.int64)
        weights = p**np.arange(w, dtype=np.int64)
        points = (a[:, None] // weights) % p
    else:
        points = r.integers(p, size=(101, w), dtype=np.int64)
    cubes = np.array(list(product(range(2), repeat=n)))
    marks = np.zeros((len(cubes), w), dtype=np.int64)
    marks[:, ::n] = cubes
    assert np.array_equal(val(marks.reshape(-1,n,n),p), np.prod(cubes, axis=1))
    old = val(points.reshape(-1,n,n),p)
    gens = dict(scalar_matrices(d,p))
    assert len(gens) == w-1
    deg = np.array([int(t % n).bit_count() for t in range(w)] + [-1])
    perms = []
    I = np.eye(w+1, dtype=np.int64)
    for name, g in gens.items():
        i, j = np.nonzero(g-I)
        assert (deg[i]>deg[j]).all()
        assert ((j==w)|(i//n==j//n)).all()
        transformed = (points @ g[:-1,:-1].T+g[:-1,-1]) % p
        assert np.array_equal(val(transformed.reshape(-1,n,n),p),old)
        if entire:
            perms.append(transformed @ weights)
    # Independent nonzero commutator in the associated grading.
    # A translation and d upper steps from the chain of left children.
    v = gens[(d-1,0,0,'u')]-I
    for j in reversed(range(d)):
        u = gens[(j,0,0,'v')]-I
        v = (u@v-v@u) % p
    assert np.any(v)
    assert np.all((deg[:,None]-deg[None,:])[v!=0]==d+1)
    if entire:
        seen=set()
        sizes=[]
        for k in range(len(a)):
            if k in seen:
                continue
            todo=[k]
            seen.add(k)
            for pt in todo:
                for perm in perms:
                    v=int(perm[pt])
                    if v not in seen:
                        seen.add(v)
                        todo.append(v)
            assert np.all(old[todo]==old[k])
            sizes.append(len(todo))
        assert sorted(sizes)==[p**(w-1)]*p
        assert len(a) == p*len(todo)
        info=f'full fibres={sizes}'
    else:
        info=f'generator tests at {len(old)} deterministic sample points'
    print(f'p={p} depth={d} inputs={n} symbols={w} generators={len(gens)} '
          f'class={d+1} {info}')


def compose(g,h):
    return tuple(g[t] for t in h)


def group(gens,k):
    ident=tuple(range(k))
    seq=[ident]
    seen={ident}
    for x in seq:
        for y in gens:
            z=compose(x,y)
            if z not in seen:
                seen.add(z)
                seq.append(z)
    return seq


def lamp():
    """A coupled lamp action on two positions (address, auxiliary bit)."""
    def flip(left,right):
        return tuple((i+2*(left if i<4 else right))%4 + 4*(i//4)
                     for i in range(8))
    t1=list(flip(1,0));t1[6]^=1; t1[7]^=1
    t2=list(flip(0,1));t2[2]^=1; t2[3]^=1
    A=group([tuple(t1),tuple(t2)],8)
    L=[g for g in A if g[0]<2 and g[4]<6]
    base=(0,4)
    def test(v):
        return (v[0]//2-0,v[1]//2-2)
    def act(g,v):
        return tuple(g[x] for x in v)
    def rep(v,group):
        return min(act(g,v) for g in group)
    trans=[next(g for g in A if test(act(g,base))==j) for j in ((1,0),(0,1))]
    def reduce(v):
        h=tuple(range(8))
        for b,t in zip(test(v),trans):
            if b:
                h=compose(t,h)
        inv=tuple(h.index(i) for i in range(8))
        r=act(inv,v)
        assert test(r)==(0,0)
        return r
    allpts=list(product(range(4),range(4,8)))
    for x,y in product(allpts,repeat=2):
        assert (rep(x,A)==rep(y,A))==(rep(reduce(x),L)==rep(reduce(y),L))
    assert all((rep((2*x,4+2*y),A)==base)==(not x*y)
               for x,y in product(range(2),repeat=2))
    print(f'coupled lamps order={len(A)} stabilizer={len(L)} '
          f'full ordered comparisons={len(allpts)**2} marked output=AND')


if __name__=='__main__':
    lamp()
    for p,d in [(2,1),(3,1),(5,1),(2,2),(3,2),(2,3),(3,3)]:
        check(d,p,p**((2**d)**2) <= 65536)
