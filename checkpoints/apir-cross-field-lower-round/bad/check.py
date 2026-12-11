"""Deterministic checks of the integral cut and one entire (d=4) private fixture."""
from collections import Counter
from itertools import product


def rank_mod(rows, prime):
    basis = {}
    for row in rows:
        w = [a % prime for a in row]
        for j in sorted(basis):
            if w[j]:
                w = [(a - w[j] * b) % prime for a, b in zip(w, basis[j])]
        if any(w):
            j = next(i for i, a in enumerate(w) if a)
            inverse = pow(w[j], -1, prime)
            basis[j] = [a * inverse % prime for a in w]
    return len(basis)


def contained(rows, goal, p):
    return rank_mod(rows, p) == rank_mod(rows + [goal], p)


def calibration():
    assert 3 - 2 == 1
    for p in (2, 3, 5, 7):
        assert contained([(2,), (3,)], (1,), p)
        assert contained([(2, 0), (0, 1)], (1, 0), p) == (p != 2)
        assert contained([(2, 0), (0, 1)], (0, 1), p)
        assert contained([(1, 2), (0, 4)], (1, 0), p)
    # Check the finite ring obstruction by genuine full rows at a marked target.
    assert (1, 0) not in {((a + 0*b) % 4, (2*a+4*b) % 4)
                          for a, b in product(range(4), repeat=2)}
    print("calibrations: Bezout 3-2, genuine target loss only at p=2,"
          " other unit survives rank drop, hidden target fails mod 4")


def example():
    d, torsion_prime = 4, 2
    k = d*d
    n = 2*k
    masks = list(range(1 << d))
    tags = list(range(1 << k.bit_length()))
    zero = (0,) * n
    units = [tuple(int(a == j) for a in range(n)) for j in range(n)]

    def add(u, v, a=1, b=1):
        return tuple(a*x + b*y for x, y in zip(u,v))

    X, Y = units[:k], units[k:]
    first = [add(x, y, 1, torsion_prime) for x, y in zip(X,Y)]
    second = [add(zero, y, 0, torsion_prime**2) for y in Y]

    def sums(v, rows):
        out = []
        for c in range(d):
            z = zero
            for r in range(d):
                if v & (1<<r):
                    z = add(z, rows[r*d+c])
            out.append(z)
        return tuple(out)

    def single(a):
        return Y[a-1] if 1 <= a <= k else zero

    base = {v:(sums(v, first), sums(v, second), sums(v, Y)) for v in masks}
    empty = (zero,)*d
    left, right, repaired = {}, {}, {}
    for v,a in product(masks,tags):
        c1,c2,cy = base[v]
        left[v,a] = (c1,c2,cy,single(a))
        right[v,a] = (c1,c2,cy if a else empty,single(a))
        repaired[v,a] = tuple(X) if a == 0 else (c1,cy,single(a))

    primes=(2,3,5,7)
    draws=0
    for target in range(n):
        aux, j = divmod(target,k)
        r,c = divmod(j,d)
        counts=[Counter(),Counter()]
        for v,a in product(masks,tags):
            w,b=v^(1<<r),a^((j+1) if aux else 0)
            counts[0][v,a]+=1
            counts[1][w,b]+=1
            draws+=1
            sigma=1-2*((v>>r)&1)
            l1,l2,ly,ls=left[v,a]
            r1,r2,ry,rs=right[w,b]
            if aux:
                row = add(ry[c],ly[c],sigma,-sigma) if b else ls
                assert row==Y[j]
            else:
                value1 = add(r1[c],l1[c],sigma,-sigma)
                value2 = add(r2[c],l2[c],sigma,-sigma)
                for p in primes:
                    coef = 0 if p == torsion_prime else pow(torsion_prime,-1,p)
                    assert all((x-coef*y-z)%p==0
                               for x,y,z in zip(value1,value2,X[j]))
            if a==0:
                row=rs if aux else repaired[v,a][j]
            else:
                rl1,rly,rls=repaired[v,a]
                if aux:
                    row=add(ry[c],rly[c],sigma,-sigma) if b else rls
                else:
                    value1=add(r1[c],rl1[c],sigma,-sigma)
                    valueY=add(ry[c],rly[c],sigma,-sigma)
                    row=add(value1,valueY,1,-torsion_prime)
            assert row == units[target]
        assert counts[0] == counts[1]
        assert len(counts[0])==len(masks)*len(tags) and set(counts[0].values())=={1}
    # The marked star consists of d distinct legal partners, all primary targets.
    rows = []
    for r in range(d):
        b1,b2,by,bs=right[1<<r,0]
        assert all(z==zero for z in by+(bs,))
        rows += list(b1)+list(b2)
    def torsion_image(row):
        return tuple((y-torsion_prime*x)%(torsion_prime**2)
                     for x,y in zip(row[:k],row[k:]))
    assert all(not any(torsion_image(row)) for row in rows)
    images=[torsion_image(unit) for unit in X]
    assert rank_mod([tuple(z//torsion_prime for z in row) for row in images],
                    torsion_prime)==k
    for p in primes:
        assert all(contained(rows,e,p) for e in X)
    print(f"N={n}, k={k}, marked partners={d}, auxiliary marginal pairs={len(masks)*len(tags)},"
          f" true target/seed draws={draws}")
    print(f"repaired integer basis coefficients={draws*n}; all complete named marginals equal;"
          f" unsigned prime list={primes}")
    print(f"whole marked star: p^2-image of all joint right rows zero;"
          f" p-layer target rank={k}; every tested prime recovers all {k} before repair")
    print(f"distinct-role uploads={d+k.bit_length()} each; short widths={3*d+1},{3*d+1};"
          f" sharp uniform repaired widths={k},{3*d+1}")


if __name__ == "__main__":
    calibration()
    example()
