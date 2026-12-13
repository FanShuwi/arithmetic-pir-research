"""Newton relation and its two sharp failure modes. Python 3, no packages."""
from itertools import product
from random import Random
from math import comb


def elem(coords, d, p):
    a = [1]+[0]*d
    for x in coords:
        for i in range(d, 0, -1):
            a[i] = (a[i]+x*a[i-1]) % p
    return a[d]


def example(p):
    # The 2p-label construction, using an odd prime field as the data field.
    m = 2*p-1
    I = tuple(tuple(int(i == j) for j in range(m)) for i in range(m))
    signs = (1,)*p+(-1,)*(p-1)
    D = I+(tuple(x % p for x in signs),)
    assert all(sum(sum(x[j] for x in D[a:a+p]) * (1 if a == 0 else -1)
                   for a in (0, p)) % p == 0 for j in range(m))
    rng = Random(91+p)
    def add(y, z):
        return tuple((a+b) % p for a, b in zip(y,z))

    def shifted_value(y):
        return elem([y[i]*signs[i] for i in range(m-1)], p, p)

    def unshifted_list(y):
        c = [y[i]*signs[i] for i in range(m-1)]
        gradient = [signs[i]*elem(c[:i]+c[i+1:],p-1,p) % p
                    for i in range(m-1)] + [0]
        return [elem(c,p,p)] + gradient

    # Pure powers on the prime symbols have zero first derivative.
    checks = 0
    masks = product(range(p), repeat=m) if p == 3 else \
            (tuple(rng.randrange(p) for _ in range(m)) for i in range(30))
    for y in masks:
        g = unshifted_list(y)
        for j, z in enumerate(D):
            s = add(y,z)
            diff = (shifted_value(s)-sum(a*b for a,b in zip(g,(1,)+z))) % p
            assert diff == int(j == m)
            for q in range(m+1):
                # Use the linear part X[0:m], plus the correction at v'.
                c = 1 if q == m else -D[-1][q]
                pure = 0 if q == m else pow(s[q],p,p)-pow(y[q],p,p)
                assert (pure+c*diff) % p == int(j == q)
                checks += 1
    assert all(comb(2*p-2-j,p-j) % p == 0 for j in range(1,p-1))
    assert comb(2*p-2,p) % p == 1
    bits = lambda symbols:(p**symbols-1).bit_length()
    print("l=p", p, "directions", len(D), "unit checks", checks,
          "separate dense bits", 2*bits(m)+bits(1)+bits(m+1),
          "whole prime words", 2*m+1+(m+1), "width", bits(1))


def nonscaling():
    p = 5
    for y in product(range(p), repeat=2):
        for x in product(range(2), repeat=2):
            got = (y[0]+x[0])*(y[1]+x[1])-y[0]*y[1]-y[0]*x[1]-y[1]*x[0]
            assert got % p == x[0]*x[1]
    # Opposite corners have equal sums, the products have unequal sums.
    assert (2*2 - 2*1) % p != 0
    print("l=2 p=5 outside scaling, exact quadratic checks", 100)


def relation():
    # Test group-algebra Newton recurrence at many lengths. Operator lists
    # are actual cyclic shifts chosen with equal sum in the group.
    rng = Random(234)
    trials = 0
    for p in (3,5,7,11,13,17):
        for l in range(1,p):
            assert sum((-1)**(k-1)*comb(l,l-k) for k in range(1,l+1)) % p == 1
            for _ in range(4):
                a = [rng.randrange(p) for i in range(l)]
                b = [rng.randrange(p) for i in range(l-1)]
                b.append((sum(a)-sum(b))%p)
                prod = [[1]+[0]*(p-1)]
                for j in range(1,l+1):
                    v = [0]*p
                    for k in range(1,j+1):
                        for x in a+b:
                            sign = (-1)**(k-1)
                            for i, y in enumerate(prod[j-k]):
                                v[(i+k*x)%p] += sign*y
                    # Compare with a direct product of the combined list.
                    prod.append([z * pow(j,-1,p) % p for z in v])
                def direct(items):
                    f = [[1]+[0]*(p-1)]+[[0]*p for j in range(l)]
                    for x in items:
                        for j in range(l,0,-1):
                            for i, y in enumerate(f[j-1]):
                                f[j][(i+x)%p] = (f[j][(i+x)%p]+y) % p
                    return f
                assert direct(a+b) == prod
                assert direct(a)[-1] == direct(b)[-1]
                # Also compare E^+ to E^- times the exponential from (7).
                ratio = [[1]+[0]*(p-1)]
                for j in range(1,l+1):
                    v = [0]*p
                    for k in range(1,j+1):
                        for sign, items in ((1,a),(-1,b)):
                            for x in items:
                                for i, y in enumerate(ratio[j-k]):
                                    v[(i+k*x)%p] += (-1)**(k-1)*sign*y
                    ratio.append([z * pow(j,-1,p) % p for z in v])
                f, g = direct(a), direct(b)
                for j in range(l+1):
                    v = [0]*p
                    for k in range(j+1):
                        for i, x in enumerate(g[k]):
                            for h, y in enumerate(ratio[j-k]):
                                v[(i+h)%p] += x*y
                    assert [x%p for x in v] == f[j]
                trials += 1
    print("Newton operator tests", trials)


def mixture():
    p = 5
    # On two binary positions the target is x0+x0*x1.  The shift
    # response has degrees 5 and 2.  H is the affine space in x.
    coeffs = (2, -pow(2,-1,p))
    assert sum(c*v for c,v in enumerate(coeffs,1)) % p == 1
    assert sum(c*c*v for c,v in enumerate(coeffs,1)) % p == 0
    def A(y):
        return (y[0]**p + y[0]*y[1]) % p
    def P(y):
        return sum(v*A([c*t for t in y]) for c,v in enumerate(coeffs,1)) % p
    def add(y, x):
        return [(s+t)%p for s,t in zip(y,x)]
    def f(x):
        return (x[0]+x[0]*x[1])%p
    grid = list(product(range(2),repeat=2))
    done = 0
    for y in product(range(p),repeat=2):
        assert P(y) == y[0]
        for x in grid:
            assert (A(add(y,x))-A(y)-x[0]*y[1]-x[1]*y[0])%p == f(x)
            assert (P(add(y,x))-f(x))%p == (y[0]-x[0]*x[1])%p
        for c in (1,2):
            vals = {}
            for X in product(grid,repeat=c):
                w = [c*z for z in y]
                for x in X:
                    w = add(w,x)
                vals[X] = (A(w)-sum(map(f,X)))%p
            for i in range(c):
                for fix in product(grid,repeat=c-1):
                    terms = [vals[fix[:i]+(x,)+fix[i:]] for x in grid]
                    assert (terms[0]-terms[1]-terms[2]+terms[3])%p == 0
                    done += 1
    print("mixed p=5 degrees 5 and 2, affine lines", done,
          "separating coefficients", [v%p for v in coeffs])


if __name__ == "__main__":
    relation()
    for p in (3,5,7,11):
        example(p)
    nonscaling()
    mixture()
