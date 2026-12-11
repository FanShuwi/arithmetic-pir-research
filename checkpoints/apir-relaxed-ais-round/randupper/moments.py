"""Independent signed-fiber cross-check of convolution followed by one global unary lift."""
from itertools import combinations
from math import comb, factorial

P, M, BLOCK = 101, 8, 6
OMEGA = (1, 1, 2, 2, 4, 4)
DEG, D = 3, 6


def nonzero_kernel(columns):
    mat = [list(row) for row in zip(*columns)]
    pivots = []
    for col in range(len(columns)):
        lead = len(pivots)
        pivot = next((j for j in range(lead, len(mat)) if mat[j][col] % P), None)
        if pivot is None:
            continue
        mat[pivot], mat[lead] = mat[lead], mat[pivot]
        inv = pow(mat[lead][col], -1, P)
        mat[lead] = [v * inv % P for v in mat[lead]]
        for j in range(len(mat)):
            if j != lead:
                mult = mat[j][col]
                mat[j] = [(a - mult*b) % P for a, b in zip(mat[j], mat[lead])]
        pivots.append(col)
        if len(pivots) == len(mat):
            break
    free = next(i for i in range(len(columns)) if i not in pivots)
    vec = [0] * len(columns)
    vec[free] = 1
    for j, c in enumerate(pivots):
        vec[c] = -mat[j][free] % P
    assert all(sum(a*b for a,b in zip(row,vec)) % P == 0 for row in zip(*columns))
    return vec


def main():
    local = [[] for _ in range(M)]
    rawsum = [sum(v for i, v in enumerate(OMEGA) if x & (1<<i)) for x in range(1<<BLOCK)]
    for x, v in enumerate(rawsum):
        local[v % M].append(x)
    mass = {}
    for r, fiber in enumerate(local):
        w = pow(len(fiber), -1, P)
        columns = [[1] + [(x>>i)&1 for i in range(BLOCK)] for x in fiber]
        perturb = nonzero_kernel(columns) if r == 0 else [0] * len(fiber)
        mass.update({x:(w + u) % P for x,u in zip(fiber, perturb)})
        assert sum(mass[x] for x in fiber) % P == 1
        assert all(sum(mass[x] for x in fiber if x & (1<<i)) % P == pow(2,-1,P)
                   for i in range(BLOCK))
    b = 2*BLOCK
    # Per X,Y-degree, sum X^A * binom((w·X-r)/M,j)/binom(b,j).
    coords = []
    for k in range(DEG+1):
        for chosen in combinations(range(b), k):
            coords.append((sum(1<<i for i in chosen),k))
    moments, unequal, tests = [], 0, 0
    blocks = 1<<BLOCK
    for j in range(DEG+1):
        table = [[0] * (1<<b) for _ in range(M)]
        for x in range(1<<b):
            left, right = x % blocks, x // blocks
            total = rawsum[left] + rawsum[right]
            r, t = total % M, total // M
            table[r][x] = mass[left]*mass[right]*pow(M,-1,P)*comb(t,j)*pow(comb(b,j),-1,P) % P
        # Superset zeta transform accumulates over X containing A.
        for row in table:
            for bit in range(b):
                for x in range(1<<b):
                    if not x & (1<<bit):
                        row[x] = (row[x]+row[x|(1<<bit)]) % P
        c0 = sum(OMEGA)*2-M*b
        for support,k in coords:
            if k+j>DEG:
                continue
            h = [row[support] for row in table]
            m = h[:]
            for _ in range(j+1):
                m = [(v-u) % P for u,v in zip(m,m[1:])]
            assert not any(m)
            if j == 0 and h[0] != pow(pow(2,k,P),-1,P):
                unequal += 1
            for e in range(D-DEG):
                val = sum((-1)**(D-r)*comb(D,r)*h[r]*(c0-2*r)**e for r in range(D+1))
                assert val % P == 0
                tests += 1
            if support == j == 0:
                norm = sum((-1)**(D-r)*comb(D,r)*h[r]*(c0-2*r)**D for r in range(D+1))
                assert norm % P == ((-2)**D*factorial(D)) % P
    assert unequal
    print(f"F_{P}, {M} residues, two {BLOCK}-bit blocks, degree {DEG}: "
          f"{unequal} raw moments differ from cube average yet are residue-independent")
    print(f"global unary lift and finite difference: {tests} monomial/low-moment equations vanish, "
          f"degree-{D} target moment normalizes to 1")


if __name__=="__main__":
    main()
