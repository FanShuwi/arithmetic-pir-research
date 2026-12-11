"""One primitive odd-characteristic parity gate, including a dependent extension case."""
from itertools import combinations, product
from math import comb, prod


def sign(mask, q):
    return (-1) ** ((mask & q).bit_count() % 2)


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def power(a, e):
    out = [1]
    for _ in range(e):
        out = mul(out, a)
    return out


def subtract(a,b):
    return [x-y for x,y in zip(a,b)]


def product_poly(polynomials):
    out = [1]
    for polynomial in polynomials:
        out = mul(out, polynomial)
    return out


def eval_syndrome():
    # A [7,3,4] simplex code. The seven columns are the nonzero 3-bit words.
    k, s, d, D = 3, 7, 3, 7
    masks = [sum(1 << (j-1) for j in range(1, 8) if (j >> i) & 1) for i in range(k)]
    syndromes = list(product([-1,1], repeat=k))
    fibers = {b: [] for b in syndromes}
    for q in range(1 << s):
        fibers[tuple(sign(mask,q) for mask in masks)].append(q)
    for b, fiber in fibers.items():
        assert len(fiber) == 1 << (s-k)
        for j in range(1, d+1):
            for bits in combinations(range(s),j):
                M=sum(1<<i for i in bits)
                assert sum(sign(M,q) for q in fiber)==0
    # V and its barycentric cofactors; orient pair factors j>i as z_j-z_i.
    deltas = [(i,j,subtract(syndromes[j],syndromes[i])) for i,j in combinations(range(D+1),2)]
    V=product_poly(delta for i,j,delta in deltas)
    while V[-1]==0: V.pop()
    weights=[[( (-1)**(D-r))*value for value in product_poly(delta for i,j,delta in deltas if i!=r and j!=r)] for r in range(D+1)]
    for e in range(D+1):
        parts=[mul(w,power(z,e)) for w,z in zip(weights,syndromes)]
        total=[sum(values) for values in zip(*parts)]
        while total and total[-1]==0: total.pop()
        assert total==(V if e==D else [])
    assert abs(V[-1]) == 2 ** comb(D+1,2)
    print(f's={s} k={k} d={d} D={D}: all degree-{d} fiber characters vanish; {D+1} barycentric moments verified in Z[T].')
    print(f'Cleared Vandermonde has degree {len(V)-1}, leading coefficient {V[-1]}, scale after unnormalized fiber sums {V[-1] * (1 << (s-k))}.')
    assert max(sum(1 for T in range(1 << 12) if T.bit_count()==6 and (T^a).bit_count() <= 3) for a in range(1<<12)) < comb(12,6)
    print('Width-count calibration: no single 12-bit displacement contracts all 6-bit parents by 3.')


if __name__=='__main__':
    eval_syndrome()
