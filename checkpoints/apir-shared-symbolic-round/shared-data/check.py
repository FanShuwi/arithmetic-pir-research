"""Private integer wrapper; verify actual named queries and disjoint projections."""
from itertools import product
from collections import Counter

N = 32
s = (N-1).bit_length()
M = N - 2*s
height = 4
width = N // height
labels = [i | (i << s) for i in range(M)] + [1 << i for i in range(2*s)]


def xor(rows):
    result = 0
    for row in rows:
        result ^= row
    return result


def base_rows(name):
    # Row for D_j=X_j−Σ label_jk Z_k, over the native binary field.
    residual = [(1 << j) ^ (lab << M) for j, lab in enumerate(labels)]
    return [xor(residual[t*width+k] for t in range(height) if name[t])
            for k in range(width)]


def project(row):
    return xor(labels[j] for j in range(N) if (row >> j) & 1)


def rank(rows):
    pivots = {}
    for v in rows:
        while v:
            h = v.bit_length()
            if h not in pivots:
                pivots[h] = v
                break
            v ^= pivots[h]
    return len(pivots)


if __name__ == '__main__':
    mask = (1 << s)-1
    named = list(product(range(2), repeat=height))
    full = {}
    for q in named:
        old = base_rows(q)
        assert all(project(row) == 0 for row in old)
        full[q] = ([*old, *(1 << (M+k) for k in range(s))],
                   [*old, *(1 << (M+s+k) for k in range(s))])
    edges = 0
    for i, lab in enumerate(labels):
        a, k = divmod(i, width)
        for q in named:
            z = tuple(x ^ (a == h) for h, x in enumerate(q))
            l, r = full[q][0], full[z][1]
            assert rank(list(map(project, l)) + list(map(project, r))) == 2*s
            assert all(project(row) & (mask << s) == 0 for row in l)
            assert all(project(row) & mask == 0 for row in r)
            left = l[k] ^ xor(l[width+j] for j in range(s) if (lab >> j) & 1)
            right = r[k] ^ xor(r[width+j] for j in range(s) if (lab >> (j+s)) & 1)
            assert left ^ right == 1 << i
            assert (project(left), project(right)) == (lab & mask, lab & (mask << s))
            edges += 1
    assert len({v & mask for v in labels[:M]}) == M
    assert len({v >> s for v in labels[:M]}) == M
    print(f"F2: {edges} honest edges, {M} ordinary labels each identifiable by either"
          f" projection; projected joint rank {2*s} at every edge")

    # Full integer coordinates: q+e_a without wrap is the formal lift.
    # Test each column at integer starts, then enumerate all actual marginals.
    count = 0
    for i, lab in enumerate(labels):
        a,k = divmod(i, width)
        for q in named:
            z = tuple(x+int(a==h) for h,x in enumerate(q))
            for j in range(N):
                zi = int(j >= M and (lab >> (j-M)) & 1)
                def D(h):
                    label = labels[h*width+k]
                    zpart = 0 if j < M else (label >> (j-M)) & 1
                    return int(h*width+k == j) - zpart
                assert sum((z[h]-q[h])*D(h) for h in range(height)) + zi == int(i==j)
                count += 1
    print(f"integer unit identities on database columns: {count}")
    for p in (2,3,5):
        qs = list(product(range(p), repeat=height))
        for a in range(height):
            marginal = Counter(tuple((x+int(h==a))%p for h,x in enumerate(q)) for q in qs)
            assert marginal == Counter(qs)
        print(f"F{p}: both complete marginal laws uniform on {len(qs)} names for all 32 targets")
