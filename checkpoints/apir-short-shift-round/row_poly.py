"""Verify the continuous potential and the reverse transfer without row certificates."""
from fractions import Fraction as Q
from itertools import product
from collections import Counter


class Quadratic:
    """a + b sqrt(2), with rational a,b."""
    def __init__(self, a, b=0):
        self.a, self.b = Q(a), Q(b)
    def __add__(self, r):
        if not isinstance(r, Quadratic):
            r = Quadratic(r)
        return Quadratic(self.a+r.a, self.b+r.b)
    __radd__ = __add__
    def __neg__(self):
        return Quadratic(-self.a, -self.b)
    def __sub__(self, r):
        return self + (-r)
    def __rsub__(self, r):
        return (-self) + r
    def __mul__(self, r):
        if not isinstance(r, Quadratic):
            r = Quadratic(r)
        return Quadratic(self.a*r.a + 2*self.b*r.b, self.a*r.b + self.b*r.a)
    __rmul__ = __mul__
    def pos(self):
        if self.b == 0:
            return self.a > 0
        if self.b > 0:
            return self.a >= 0 or self.a**2 < 2*self.b**2
        return self.a > 0 and self.a**2 > 2*self.b**2


def check_potential():
    z = Quadratic(0, 1)
    G = Q(3, 2)+z
    def psi(x):
        v = Q(1)
        while x < 1:
            x *= 2
            v /= 2
        while x > 2:
            x /= 2
            v *= 2
        return v * ((2+z)*x-Q(1, 2)-max(Q(0), x-Q(3, 2)))
    assert (z * G - (Q(1, 3)+Q(2, 3)*z*(2+z))).pos()
    assert (z * G - (Q(1, 3)+Q(2, 3)*z*(G+Q(1,6)))).pos()
    assert (G-1-z*Q(1,6)).pos()
    for a in [Q(1),Q(3,2),Q(2)]:
        assert not (G*a-psi(a)).pos()
        assert not (psi(a)-(G+Q(1,6))*a).pos()
    slacks = Counter()
    for x, y in [(4,0),(4,1),(4,2),(5,0),(6,0),(7,2),(8,0),(8,2),(8,4)]:
        a,b = Q(x,4), Q(y,4)
        c = min(1,a-Q(1,2))+b
        assert c <= 2*(a+b)/3
        slack = psi(a) + z*G*b - a-b+c-z*psi(c)
        assert slack.a == 0 and slack.b in [0,Q(1,8),Q(1,4),Q(1,2)]
        slacks[str(slack.b)] += 1
    print('slacks / sqrt(2)', sorted(slacks.items()))


def submasks(x):
    s = x
    while True:
        yield s
        if not s:
            break
        s = (s-1) & x


def invariant(m,D,h):
    """Solve for an arbitrary Boolean invariant constant on each row coset."""
    size = 1 << m
    entries = 1 << (m*D)
    V = range(size)
    Y = range(entries)
    def address(t,y):
        key = (t,tuple(min(v,v^t) for v in unpack[y]))
        return indices.setdefault(key,len(indices)+1)
    unpack = [tuple((y >> (i*m)) & (size-1) for i in range(D)) for y in Y]
    indices = {}
    rows = [[1 << address(t,y) for y in Y] for t in V]
    elim = {}
    def constrain(eq):
        while eq > 1:
            index = eq.bit_length()-1
            if index not in elim:
                elim[index] = eq
                return
            eq ^= elim[index]
        assert eq == 0
    for j in range(size):
        if j.bit_count() >= h:
            continue
        for y in Y:
            rhs = int((j & 1) == j and all(v & 1 for v in unpack[y]))
            for t in V:
                if j & t == j:
                    rhs ^= rows[t][y]
            constrain(rhs)
    for row in rows:
        for y in Y:
            if y.bit_count() > D+2*(h-1):
                eq = 0
                for v in submasks(y):
                    eq ^= row[v]
                constrain(eq)
    valid = 1
    for i in sorted(elim):
        valid |= ((elim[i] & valid).bit_count() & 1) << i
    sol = [[int(bool(valid & t)) for t in row] for row in rows]
    def degree(values):
        a = list(values)
        for i in range(len(a).bit_length()-1):
            for j in range(len(a)):
                if j & (1<<i):
                    a[j] ^= a[j^(1<<i)]
        return max([j.bit_count() for j in range(len(a)) if a[j]] or [-1])
    B = max(degree(a) for a in sol)
    assert B <= D+2*(h-1)
    for y in Y:
        leading = int(all(v & 1 for v in unpack[y]))
        assert degree([sol[t][y] ^ (leading if t==1 else 0) for t in V]) <= m-h
        for t in V:
            for i in range(D):
                assert sol[t][y] == sol[t][y^(t<<(i*m))]
    print('m D h unknowns rank B',m,D,h,len(indices),len(elim),B)
    return sol,B


def transfer(m,D,h,mod):
    vals,B = invariant(m,D,h)
    q = 1<<m
    K = range(q)
    def mult(x,y):
        a = 0
        while y:
            if y & 1:
                a ^= x
            x <<= 1
            y >>= 1
            if x & q:
                x ^= mod
        return a
    def power(x,n):
        v = 1
        for _ in range(n):
            v = mult(v,x)
        return v
    for x in K:
        if x:
            assert len({mult(x,y) for y in K}) == q
    coords = list(product(K, repeat=D))
    table = {}
    for point in coords:
        value = 0
        for t in K:
            index = sum(mult(t^1,x) << (j*m) for j,x in enumerate(point))
            value ^= vals[t][index]
        table[point] = value
    def coeff(a,v):
        return int(v==0) if a==0 else power(v,q-1-a)
    # Individual degree < q interpolation by point indicators.
    poly = {}
    for alpha in coords:
        c = 0
        for point, val in table.items():
            if not val:
                continue
            term = 1
            for a,v in zip(alpha,point):
                term = mult(term,coeff(a,v))
            c ^= term
        if c:
            poly[alpha] = c
    for point in coords:
        c = 0
        for alpha,v in poly.items():
            for j,a in enumerate(alpha):
                v = mult(v,power(point[j],a))
            c ^= v
        assert c == table[point]
    def formal_check(P):
        assert max(sum(i.bit_count() for i in alpha) for alpha in P) <= B
        for b in product(range(2), repeat=D):
            expansion = Counter()
            for alpha,c in P.items():
                for E in product(*(submasks(i) if v else [i] for i,v in zip(alpha,b))):
                    expansion[E] ^= c
            assert expansion[(0,)*D] == int(all(b))
            for beta,c in expansion.items():
                if 0 < sum(beta).bit_count() < h:
                    assert not c
    formal_check(poly)
    binary = {a:1 for a,c in poly.items() if c&1}
    formal_check(binary)
    print('K points terms-before terms-after degree entry-degree',
          q,len(coords),len(poly),len(binary),max(map(sum,binary)),
          max(sum(i.bit_count() for i in a) for a in binary))
    return set(binary)


if __name__ == '__main__':
    check_potential()
    transfer(3, 2, 1, 0b1011)
    transfer(4, 2, 2, 0b10011)
    transfer(6, 1, 3, 0b1000011)
