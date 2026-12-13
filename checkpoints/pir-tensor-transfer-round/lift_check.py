"""Exact mask-by-mask binary elimination, independent of the degree argument."""
from itertools import combinations
from math import comb
from random import Random


def insert(a, piv):
    while a:
        j = a.bit_length() - 1
        if j not in piv:
            piv[j] = a
            return True
        a ^= piv[j]
    return False


def rank(rows):
    piv = {}
    for z in rows:
        insert(z, piv)
    return len(piv)


def subsets(w, k):
    return [sum(1 << i for i in T) for T in combinations(range(w), k)]


def small_sets(w, k):
    return [x for j in range(k+1) for x in sorted(subsets(w, j))]


def standard(w, S):
    piv, D = {}, set()
    for x in small_sets(w, w):
        if insert(sum(1 << i for i, v in enumerate(S) if x & v == x), piv):
            D.add(x)
    assert len(D) == len(S)
    assert all(not (b & x) or x ^ b in D for x in D for b in subsets(w, 1))
    return D


def mark(v, A):
    return sum(1 << i for i, c in enumerate(A) if v & c == c)


def direct(m, S, L, R):
    # Row space of all endpoint measurements in unknown truth tables P_A(y), Q_B(z).
    # Subtract mask zero. Outputs are the additional rank of single-mask evaluations.
    piv, initial = {}, []
    for v in S:
        l, r = mark(v, L), mark(v, R) << ((1 << m)*len(L))
        base = l ^ (r << (v*len(R)))
        initial.append(base)
        for y in range(1, 1 << m):
            row = (l << (len(L)*y)) ^ (r << (len(R)*(y^v)))
            insert(row ^ base, piv)
    return sum(insert(z, piv) for z in initial)


def test(m, S, l, r):
    S = sorted(S)
    d = l+r+1
    D = standard(m, S)
    actual = direct(m, S, small_sets(m, l), small_sets(m, r))
    low = sum(x.bit_count() <= d for x in D)
    assert low <= actual
    e = set(subsets(m, d)) - D
    determines = set(small_sets(m, d-1)) <= D
    clique = sum(all(j in e for j in subsets(m, d) if j & t == j)
                 for t in range(1 << m) if t.bit_count() > d)
    if determines:
        assert actual <= low + clique
        if not e:
            assert actual == low

    def z(a, b):
        sets = subsets(m, b+1)
        return max(W.bit_count() for C in D if C.bit_count() <= a
                   for W in range(1 << m) if W & C == 0
                   if not any(H & W == H and H | C in D for H in sets))
    top = max(d, l+r+min(z(l,r), z(r,l)))
    assert actual <= sum(x.bit_count() <= top for x in D)
    return (m,len(S),l,r,int(determines),len(e),clique,low,actual,top)


def main():
    print('m N l r determines(d-1) defects cliques low-rank output-rank degree-cap')
    for m,l,r in [(5,1,1),(6,2,0),(6,1,1),(6,1,2),(7,1,1)]:
        d=l+r+1
        cube = list(range(1<<m))
        # full, random, minimal, one isolated defect, complete-face defect
        for S in (cube, Random(m).sample(cube, 2**(m-1)+9),
                  small_sets(m,d), [v for v in cube if v & ((1<<d)-1) != (1<<d)-1],
                  [v for v in cube if (v & ((1<<(d+1))-1)).bit_count() < d],
                  [v for v in cube if all(v & (3<<i) != 3<<i for i in range(0,m-1,2))]):
            print(*test(m, S, l, r))
    # Exact ranks of the block moments on the two Hamming balls.
    total=0
    for j in range(2,9):
        for d in range(1,j):
            for l in range(d):
                r=d-l-1
                labels=[u for u in range(1<<j)
                        if u.bit_count() <= l or (j-u.bit_count()) <= r]
                full=[mark(u, small_sets(j,d)) for u in labels]
                thru=sum(comb(j,b) for b in range(d))
                assert rank(full) == len(labels)
                assert rank(x & ((1<<thru)-1) for x in full) == len(labels)-1
                total += 1
    print('blocks with exact one-dimensional unresolved part until degree d',total)


if __name__ == '__main__':
    main()
