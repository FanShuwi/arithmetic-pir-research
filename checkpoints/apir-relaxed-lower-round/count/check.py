"""Exact integer and finite-field checks of the gated tag wrapper."""
from collections import Counter
from itertools import product
from fractions import Fraction


def product2(a, b, p):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return ((a0*b0+a1*b2) % p, (a0*b1+a1*b3) % p,
            (a2*b0+a3*b2) % p, (a2*b1+a3*b3) % p)


def inverse(a, p):
    x, y, z, w = a
    invdet = pow((x*w-y*z) % p, -1, p)
    return tuple(n*invdet % p for n in (w, -y, -z, x))


def apply2(a, x, p):
    return ((a[0]*x[0]+a[1]*x[1]) % p, (a[2]*x[0]+a[3]*x[1]) % p)


IDENTITY = (1, 0, 0, 1)


def generator(i, p):
    power = (1, 2*i, 0, 1)
    return product2(product2(power, (1, 0, 2, 1), p), inverse(power, p), p)


def targets(k, p):
    out = []
    for i in range(1, k+1):
        w = (2*i % p, 1)
        out.append((generator(i, p), 1, (0, 0), (*w, 0), (-w[0], -w[1], 0)))
    for x,h in [((1,0),IDENTITY), ((0,1),IDENTITY),
                ((1,0),(1,0,1,1)), ((0,1),(1,1,0,1))]:
        y = apply2(inverse(h, p), x, p)
        out.append((h, 1, (0,0), (*x, 0), (-y[0], -y[1], 0)))
    for sign,shift in [(1,(0,0)),(-1,(0,0)),(1,(-1,0)),(1,(0,-1))]:
        out.append((IDENTITY, sign, shift, (0,0,1), (0,0,-sign)))
    return out


def expected(k, p):
    rows = []
    for i in range(1,k+1):
        rows.append((2*i,1,0, -2*i,-1,0, 0,0))
    rows.extend([(1,0,0, -1,0,0, 0,0), (0,1,0, 0,-1,0, 0,0),
                 (1,0,0, -1,1,0, 0,0), (0,1,0, 1,-1,0, 0,0),
                 (0,0,1, 0,0,-1, 0,0), (0,0,1, 0,0,1, 0,0),
                 (0,0,1, 0,0,-1, 1,0), (0,0,1, 0,0,-1, 0,1)])
    return [tuple(v % p for v in row) for row in rows]


def rank(rows, p):
    data = [list(r) for r in rows]
    t = 0
    for j in range(len(data[0])):
        k = next((k for k in range(t, len(data)) if data[k][j] % p), None)
        if k is None:
            continue
        data[t], data[k] = data[k], data[t]
        coef = pow(data[t][j], -1, p)
        for k in range(t+1,len(data)):
            f = data[k][j]*coef % p
            data[k] = [(a-f*b) % p for a,b in zip(data[k],data[t])]
        t += 1
    return t


def check_wrapper(p, k=3):
    rows = expected(k,p)
    assert rank(rows[-8:], p) == 8
    group = [a for a in product(range(p), repeat=4) if (a[0]*a[3]-a[1]*a[2]) % p]
    ts = list(product(range(p),repeat=2))
    cases = 0
    for row,(h,sign,shift,alpha,beta) in zip(rows, targets(k,p)):
        seen = set()
        for a in group:
            b = product2(a,h,p)
            x = apply2(a, alpha, p)
            y = apply2(b, beta, p)
            for t in ts:
                v = tuple((sign*z+s)%p for z,s in zip(t,shift))
                seen.add((b,v))
                c = tuple((x[j]+alpha[2]*t[j]+y[j]+beta[2]*v[j])%p for j in range(2))
                assert tuple(z % p for z in (*alpha,*beta,*c)) == row
                cases += 1
        assert len(seen) == len(group) * p*p
    # Exact law of the first invertible sample for a two-trial finite test.
    if p == 3:
        mats = tuple(product(range(p),repeat=4))
        invertibles = set(group)
        counts = Counter(next((m for m in pair if m in invertibles), None)
                         for pair in product(mats,repeat=2))
        assert len({counts[m] for m in group}) == 1
        assert Fraction(counts[None],len(mats)**2) == (1-Fraction(len(group),p**4))**2
    print(f"F_{p}: all {cases} successful tag/target pairs; eight reserved rows have rank 8; all full tag distributions coincide")


def check_girth():
    p, k = 1000003, 4
    gs = [generator(i,p) for i in range(1,k+1)]
    invgs = [inverse(s,p) for s in gs]
    paths = [(IDENTITY, -1)]
    n = 0
    for level in range(1,9):
        steps = gs if level % 2 else invgs
        paths = [(product2(t,step,p),i) for t,last in paths
                 for i,step in enumerate(steps) if i != last]
        if level % 2 == 0:
            assert all(t != IDENTITY for t,_ in paths)
            n += len(paths)
    # A concrete one-sided sparse set with many neighbors.
    left = {IDENTITY:5, product2(gs[0],invgs[1],p):3, product2(gs[0],invgs[2],p):2}
    right = {product2(t,g,p): 1 + (t[0]+g[0]) % 5 for t in left for g in gs}
    total = sum(min(mass,right[product2(t,g,p)]) for t,mass in left.items() for g in gs)
    for threshold in range(1,1+max(max(left.values()),max(right.values()))):
        A = [t for t in left if left[t] >= threshold]
        B = {t for t in right if right[t] >= threshold}
        edges = sum(product2(t,g,p) in B for t in A for g in gs)
        assert edges <= len(A)+len(B)
    assert total <= sum(left.values())+sum(right.values())
    print(f"F_{p}: {n} reduced alternating even words through length 8 avoid identity; sparse weighted forest bound holds")


if __name__ == "__main__":
    check_wrapper(3)
    check_wrapper(5)
    check_girth()
