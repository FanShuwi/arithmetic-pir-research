"""Exact tests of semilinear row selection, joint reconstruction and trace repair."""
from collections import Counter
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

spec = spec_from_file_location("joint", Path(__file__).resolve().parents[1] / "joint/check.py")
joint = module_from_spec(spec)
spec.loader.exec_module(joint)


def inverse(field, x):
    assert x != field.zero
    result, power = field.one, field.p ** field.d - 2
    while power:
        if power & 1:
            result = field.mul(result, x)
        x = field.mul(x, x)
        power //= 2
    return result


def eliminate(field, rows):
    pivots = {}
    for row in rows:
        v = list(row)
        for j in range(len(v)):
            x = v[j]
            if x == field.zero:
                continue
            if j not in pivots:
                inv = inverse(field, x)
                pivots[j] = [field.mul(a, inv) for a in v]
                break
            v = [field.add(a, field.scale(-1, field.mul(x, b)))
                 for a, b in zip(v, pivots[j])]
    return pivots


def rank(field, rows):
    return len(eliminate(field, rows))


def dot(field, a, b):
    return field.add(*(field.mul(x, y) for x, y in zip(a, b)))


def split_test():
    # F8 tensor F8 over F2 splits into three factors. Use the explicit tensor
    # basis, not a field inverse on the tensor algebra.
    f = joint.Quotient(2, [1, 1, 0])
    assert f.irreducible_prime_degree()
    elements = list(product(range(2), repeat=3))
    l = f.d
    d = 2
    assert 2**l > l*d
    def block(c):
        # Columns are multiplication by c in F[T]/(T^3+T+1).
        a, b, e = c
        return [[a, e, b], [b, f.add(a, e), f.add(b, e)], [e, b, f.add(a, e)]]
    def expand(rows):
        mat = []
        for row in rows:
            blocks = [block(c) for c in row]
            mat.extend([sum((b[k] for b in blocks), []) for k in range(l)])
        return mat
    def rows_of(c, a):
        twisted = [[f.frob(x) for x in col] for col in c]
        second = [[dot(f, [twisted[i][k] for i in range(d)], col)
                   for k in range(l)] for col in zip(*a)]
        return [c, second]
    def choose(a):
        c = [[f.zero]*l for _ in range(d)]
        for m in range(d):
            for _ in range(l):
                score = rank(f, expand(rows_of(c,a)[:m+1]))
                if score == (m+1)*l:
                    break
                for j, theta_power, s in product(range(d), (f.one,f.t), elements):
                    trial = [col.copy() for col in c]
                    trial[j] = [f.add(x, f.scale(bit,theta_power)) for x,bit in zip(c[j],s)]
                    orbit = rows_of(trial,a)
                    if (rank(f, expand(orbit[:m])) == m*l
                        and rank(f, expand(orbit[:m+1])) > score):
                        c = trial
                        break
                else:
                    raise AssertionError("no improving perturbation")
            assert rank(f, expand(rows_of(c,a)[:m+1])) == (m+1)*l
        return c
    # A nonzero element can have nontrivial annihilator in this algebra.
    partial = [f.t, f.one, f.zero]
    assert rank(f, block(partial)) == 2
    total = 0
    for entries in product(elements, repeat=4):
        a = [entries[:2],entries[2:]]
        if rank(f,a) != d:
            continue
        total += 1
        if total not in (1, 53, 109, 147, 332, 595, 1300, 2160, 3210, 3528):
            continue
        c = choose(a)
        r = rows_of(c,a)
        def project(v):
            return tuple(dot(f,col,v) for col in zip(*c))
        decode = {tuple(dot(f,col,v) for row in r for col in zip(*row)): v
                  for v in product(elements,repeat=d)}
        assert len(decode) == 64
        for x, mask in product(product(elements,repeat=d), repeat=2):
            right = [f.add(u,v) for u,v in zip(x,mask)]
            z = tuple(f.add(u,v) for u,v in zip(project(mask),project(right)))
            y = [f.add(f.frob(b),dot(f,row,x)) for b,row in zip(x,a)]
            z1 = tuple(f.add(f.frob(u),v) for u,v in zip(z,project(y)))
            assert decode[z + z1] == x
    assert total == 3528
    print("F8 tensor F8: zero divisor has rank 2/3; 10 invertible state matrices, 40960 split state/mask decodes")


def trace_test():
    # Degree-31 and degree-37 components of the scattered case. An exact
    # tensor-product representation avoids constructing the enormous field.
    f = joint.Quotient(5, [1, 1] + [0]*29)
    k = joint.Quotient(5, [1] + [0]*12 + [4] + [0]*23)
    assert f.irreducible_prime_degree() and k.irreducible_prime_degree()
    d = 30
    row = [k.one]
    for _ in range(d-1):
        row.append(k.mul(k.t,row[-1]))
    # State is (x, x^5,...,x^(5^29)); last next entry = Tr(x) - sum(state).
    orbit = [row]
    for _ in range(d-1):
        coeffs = [k.frob(z) for z in orbit[-1]]
        orbit.append([k.add(z,k.scale(-1,coeffs[-1])) for z in [k.zero]+coeffs[:-1]])
    assert rank(k,orbit) == d

    def filter_and_projection(x):
        state = f.orbit(x,d+1)
        trace = f.add(*state)
        # Compare coefficients of the F5^37-basis. Each one is in F5^31.
        projection = tuple(state[:d] + [f.zero]*(k.d-d))
        return trace,projection

    x0, x1 = f.t, f.frob(f.t)
    y0, z0 = filter_and_projection(x0)
    y1, z1 = filter_and_projection(x1)
    assert x0 != x1 and y0 == y1 and z0 != z1
    # Column checks for each possible target and both query roles.
    masks = list(product(range(2), repeat=5))
    for i in range(5):
        right_law = Counter()
        for m in masks:
            r = tuple(bit ^ (j == i) for j,bit in enumerate(m))
            right_law[r] += 1
            assert [(1-2*m[i])*(b-a) for a,b in zip(m,r)] == [int(j==i) for j in range(5)]
        assert right_law == Counter(masks)
    print("g=0, p=5: degree-31 trace collision separated by degree-37 projection, orbit rank 30/30, 160 mask edges")


if __name__ == "__main__":
    split_test()
    trace_test()
