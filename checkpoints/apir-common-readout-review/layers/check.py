"""Independent rational Gram calculation and exact zero-target telescoping."""
from fractions import Fraction
from itertools import combinations, product
from math import gcd


def gram():
    # On the two-sets of five points, X is the singleton incidence matrix.
    # X^t X = 3I+J, whence projection P=X(X^t X)^-1 X^t.
    labels = list(combinations(range(5), 2))
    n = len(labels)
    p6 = [[2*len(set(a) & set(b)) - 1 for b in labels] for a in labels]
    assert all(sum(p6[i][k]*p6[k][j] for k in range(n)) == 6*p6[i][j]
               for i in range(n) for j in range(n))
    assert sum(p6[i][i] for i in range(n)) == 6*5
    # Characters 1 and omega^A; norm squared of their sum is 4 or 1.
    # Normalize by the layer size; |tr(Gram-I)^2| via the row kernel
    # becomes sum |character kernel|^2 P_zw^2 minus #features.
    total, masks = 0, 0
    for q in product(range(3), repeat=5):
        a = [(q[i]+q[j]) % 3 for i,j in labels]
        total += sum((4 if a[i]==a[j] else 1)*p6[i][j]**2 for i in range(n)
                     for j in range(n)) - (2*5)*36
        masks += 1
    avg = Fraction(total,36*masks)
    assert avg == Fraction(2*(2-1)*5**2,n)
    print(f'F3 character evaluation, two-set slice: {masks} masks, 10 physical rows,'
          f' 2 characters x 5 label features; exact expected squared Gram error {avg}')


def crt_walk():
    m = 30
    primes = (2,3,5)
    eps = [next(i for i in range(m) if all(i % q == int(q == p) for q in primes))
           for p in primes]
    assert sum(eps) % m == 1
    changes = [1] + [(1-e) % m for e in eps]
    cases = 0
    for unit in range(m):
        if gcd(unit,m) != 1:
            continue
        # Qu_i may have any coordinates. A scalar image test suffices for linear telescoping.
        for x in range(m):
            step = lambda s: (unit*x*s) % m
            vertices = [(0,0), (1,step(1))]
            for ch in changes[1:]:
                l = (vertices[-1][1] - step(1)) % m
                vertices.extend(((0,l), (1,(l+step(ch)) % m)))
            assert vertices[-1] == (1,0)
            sums = {}
            for j,(u,v) in enumerate(zip(vertices,vertices[1:])):
                left,right = (u,v) if u[0] == 0 else (v,u)
                assert (right[1]-left[1]) % m in {step(s) for s in changes}
                for vertex in (u,v):
                    sums[vertex] = sums.get(vertex,0) + (-1)**j
            assert {key:v for key,v in sums.items() if v} == {(0,0):1,(1,0):1}
            cases += 1
    print(f'CRT m=30, residue shifts {changes}: signed path reproduces both zero'
          f' endpoints in all {cases} unit/scalar images, including degenerate images')


if __name__ == '__main__':
    gram()
    crt_walk()
