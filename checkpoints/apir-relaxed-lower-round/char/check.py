"""Exact checks for the native matrix-action row graph. Standard library only."""
from itertools import product


def polymul(a, b, p):
    res = [0] * (len(a) + len(b) - 1)
    for i, aa in enumerate(a):
        for j, bb in enumerate(b):
            res[i + j] = (res[i + j] + aa * bb) % p
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return tuple(res)


def polyadd(a, b, p):
    res = list(a) + [0] * max(0, len(b) - len(a))
    for j, bb in enumerate(b):
        res[j] = (res[j] + bb) % p
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return tuple(res)


def multiply(A, B, add, mul):
    return tuple(add(mul(A[2*i], B[j]), mul(A[2*i+1], B[2+j]))
                 for i in range(2) for j in range(2))


def poly_words(p, limit=5):
    z, o = (0,), (1,)
    v = (0,) * 6 + (1,)
    w = (1,) + (0,) * 5 + (p-1,)
    A = (v, w, z, o)
    B = ((0, 1), z, w, (0,) * 7 + (1,))
    def neg(a):
        return tuple(-v % p for v in a)
    def adj(a):
        u, v, w, x = a
        return x, neg(v), neg(w), u
    letters = A, adj(A), B, adj(B)
    def mult(a, b):
        return multiply(a, b, lambda x,y: polyadd(x,y,p), lambda x,y: polymul(x,y,p))
    words = [(-1, (o,z,z,o))]
    count = 0
    for depth in range(1, limit + 1):
        words = [(k, mult(elem, letter))
                 for prev, elem in words for k, letter in enumerate(letters)
                 if prev < 0 or (prev ^ 1) != k]
        for _, (u,v,w,x) in words:
            assert v != z or w != z or u != x
            assert max(map(len,(u,v,w,x))) <= 7*depth + 1
        count += len(words)
    print(f"F_{p}(T): {count} reduced words of lengths 1..{limit}; nonscalar, polynomial degree at most 7 times length")


def matrices(t, p):
    a = pow(t, 6, p)
    eye = (1,0,0,1)
    if t == 0:
        return (eye, eye, eye)
    return (eye, (a,(1-a)%p,0,1), (1,0,(1-a)*pow(t,-1,p)%p,a))


def matrix_mul(a, b, p):
    return multiply(a,b, lambda x,y:(x+y)%p, lambda x,y:(x*y)%p)


def local(mask, R, p, n=8):
    bits = [(mask >> j) & 1 for j in range(n)]
    rows = [bits[:] for _ in range(2)]
    for i in range(2):
        rows[i][n-4+i] += 1
        for j in range(2):
            rows[i][n-2+j] += R[2*i+j]
    return [tuple(x%p for x in row) for row in rows]


def honest(p=11, n=8):
    count = 0
    matrices_to_test = [(1,0,0,1), (2,3,5,7), (1,1,2,3)]
    for t, R in product(range(p), matrices_to_test):
        transforms = matrices(t, p)
        for i in range(n):
            kind = i % 3
            partner = matrix_mul(transforms[kind],R,p)
            for s in range(1 << n):
                side = int(kind == 1)
                left = local(s, R, p, n)[side]
                right = local(s ^ (1 << i), partner, p, n)[side]
                sign = 1-2*((s >> i)&1)
                assert all(sign*(b-a)%p == int(j==i) for j,(a,b) in enumerate(zip(left,right)))
                count += 1
    print(f"F_{p}: {count} complete unguarded target/mask/parameter/matrix cases, every native unit column correct")


def test_laws_and_directions(p=5, n=8):
    invertibles = {r for r in product(range(p), repeat=4) if (r[0]*r[3]-r[1]*r[2])%p}
    for t in range(p):
        for g in matrices(t,p):
            assert {matrix_mul(g,r,p) for r in invertibles} == invertibles
    print(f"F_{p}: all {len(invertibles)} invertible matrices permuted for every native parameter and target class")
    s, t, R = 0b10110111, 2, (1,1,2,3)
    assert pow(t,6,p)!=1
    count = 0
    for i in (1,2):
        L = local(s,R,p,n)
        Q = matrix_mul(matrices(t,p)[i],R,p)
        U = local(s ^ (1<<i),Q,p,n)
        actual = []
        for coeffs in product(range(p), repeat=4):
            if all(sum(c*x for c,x in zip(coeffs,col))%p==int(j==i)
                   for j,col in enumerate(zip(*L,*U))):
                actual.append(coeffs)
            count += 1
        sign = 1-2*((s>>i)&1)
        right = (0,sign) if i==1 else (sign,0)
        expected = tuple(v%p for v in (-right[0],-right[1],*right))
        assert actual == [expected]
    print(f"F_{p}: {count} covector pairs on two incident ordinary targets; the two different required directions are unique")


if __name__ == "__main__":
    for prime in (2,3,5):
        poly_words(prime)
    honest()
    test_laws_and_directions()
