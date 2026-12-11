"""Exact center, lattice, genuine-neighbor and integer counting checks."""
from collections import Counter
from itertools import combinations

import sympy as sp


def test(n, tables):
    labels = list(range(1 << n))
    cells = [(name, key) for name in tables for key in labels if key & ~name == 0]
    full = labels[-1]
    one = [(tuple(int(z & name == key) for name, key in cells)) for z in labels]
    D = sp.Matrix(one).T
    covered = [m for m in labels if any(m & name == m for name in tables)]
    missing = sorted(set(labels) - set(covered))
    parity = sum(((z.bit_count() & 1) << z) for z in labels)
    def histogram(seed):
        return tuple(sum(row[c] for z,row in enumerate(one) if (seed >> z) & 1)
                     for c in range(len(cells)))
    root = histogram(parity)
    query_set = {root}
    for col in one:
        query_set.update(tuple(q+sign*x for q,x in zip(root,col)) for sign in (-1,1))
    fibers = {q:[] for q in query_set}
    # Gray order updates the actual full count vector once per honest seed.
    hist = [0] * len(cells)
    last = 0
    for j in range(1 << len(labels)):
        seed = j ^ (j >> 1)
        if j:
            z = (seed ^ last).bit_length()-1
            step = 1 if (seed >> z) & 1 else -1
            hist = [v+step*x for v,x in zip(hist,one[z])]
        if tuple(hist) in fibers:
            fibers[tuple(hist)].append(seed)
        last=seed
    G=sp.Matrix([[(-1)**(s.bit_count()-z.bit_count()) if z & ~s == 0 else 0
                  for s in labels] for z in labels])
    Z=sp.Matrix([[int(a & z == a) for z in labels] for a in labels])
    assert Z*G==sp.eye(len(labels)) and D.rank()==len(covered)
    assert D*G[:,missing]==sp.zeros(len(cells),len(missing))
    for s in missing:
        neighboring_seed=parity ^ sum(1<<z for z in labels if z & ~s == 0)
        assert neighboring_seed in fibers[root]
        diff=sp.Matrix([((neighboring_seed>>z)&1)-((parity>>z)&1) for z in labels])
        assert diff==G[:,s] or diff==-G[:,s]
    def moments(q):
        B=sp.Matrix([[(b>>i)&1 for i in labels] for b in fibers[q]])
        return len(fibers[q]),sum((B.row(j) for j in range(B.rows)),sp.zeros(1,len(labels))),B.T*B
    size, first, second=moments(root)
    assert size and all(x==size//2 for x in first)
    assert (size//2)%2==len(missing)%2
    assert second.rank()==len(missing)+1
    xor_missing=0
    for s in missing:
        xor_missing ^= s
    binary_kernel=[[ (len(missing)+((i^j)&xor_missing).bit_count())%2
                      for j in labels] for i in labels]
    assert all(int(second[i,j])%2==binary_kernel[i][j] for i in labels for j in labels)
    binary_rank=2 if xor_missing else len(missing)%2
    assert (size*second-first.T*first).rank()==len(missing)
    equalities=0
    for i,col in enumerate(one):
        for sign in (-1,1):
            other=tuple(q+sign*x for q,x in zip(root,col))
            if sign==1:
                q,r=root,other
            else:
                q,r=other,root
            count, A, M=moments(q)
            _, _, R=moments(r)
            scalar=count-A[i]
            assert scalar==size//2>0
            assert M.row(i)+R.row(i)-A==scalar*sp.eye(len(labels)).row(i)
            equalities+=len(labels)
    # Honest graph central edge cover by a pair of complementary affine seeds.
    b=sum((((z & missing[0]).bit_count() & 1)<<z) for z in labels)
    bc=b ^ ((1<<len(labels))-1)
    assert b in fibers[root] and bc in fibers[root]
    for i in labels:
        for s in (b,bc):
            sign=1-2*((s>>i)&1)
            q=tuple(v+sign*x for v,x in zip(root,one[i]))
            assert (s ^ (1<<i)) in fibers[q]
    print(f"n={n} tables={tables} physical_cells={len(cells)} D_rank={len(covered)} "
          f"center_seeds={size} Gram_rank={second.rank()} center_covariance_rank={len(missing)} "
          f"Gram_rank_mod_2={binary_rank} both_direction_scales={size//2} unit_coefficient_equalities={equalities} "
          f"split_center_seed_pair={b},{bc}")

if __name__=="__main__":
    test(3, [3,6])
    test(4, [3,6,12])
    test(4, [sum(1<<i for i in t) for t in combinations(range(4),2)])
