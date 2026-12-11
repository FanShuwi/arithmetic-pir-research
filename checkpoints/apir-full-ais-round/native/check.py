"""Exact native field-tower header, digit packing and every-seed PIR calibration."""
from collections import Counter


class Field:
    """Small concrete field for the verifier. Oracle clients use its field operations."""
    def __init__(self, p, modulus):
        self.p = p
        self.mod = modulus
        self.e = len(modulus) - 1
        self.size = p ** self.e
        assert all(self.power(x, self.size - 1) == 1 for x in range(1, self.size))

    def encode(self, a):
        return sum((x % self.p) * self.p**j for j, x in enumerate(a))

    def digits(self, x):
        return [(x // self.p**j) % self.p for j in range(self.e)]

    def add(self, x, y):
        return self.encode([a+b for a,b in zip(self.digits(x), self.digits(y))])

    def neg(self, x):
        return self.encode([-a for a in self.digits(x)])

    def mul(self, x, y):
        a = [0] * (2*self.e-1)
        for i,v in enumerate(self.digits(x)):
            for j,w in enumerate(self.digits(y)):
                a[i+j] += v*w
        for k in reversed(range(self.e, len(a))):
            for j in range(self.e):
                a[k-self.e+j] -= a[k] * self.mod[j]
        return self.encode(a[:self.e])

    def power(self, x, k):
        a = 1
        while k:
            if k%2:
                a = self.mul(a, x)
            x = self.mul(x,x)
            k //= 2
        return a


def solve(f, basis, value):
    """Solve Moore coordinates then use an extra equality to check span membership."""
    if not basis:
        return [] if value == 0 else None
    row = [*basis, value]
    mat = []
    for _ in basis:
        mat.append(row[:])
        row = [f.power(x, f.p) for x in row]
    d = len(basis)
    for c in range(d):
        pivot = next((s for s in range(c,d) if mat[s][c] != 0), None)
        assert pivot is not None  # basis argument is already independent
        mat[c], mat[pivot] = mat[pivot], mat[c]
        inv = f.power(mat[c][c], f.size-2)  # test field's inverse gate
        mat[c] = [f.mul(inv, x) for x in mat[c]]
        for i in range(d):
            if i == c:
                continue
            factor = f.neg(mat[i][c])
            mat[i] = [f.add(x,f.mul(factor,y)) for x,y in zip(mat[i],mat[c])]
    out = [mat[i][-1] for i in range(d)]
    return out if all(f.power(y, f.p) == y for y in out) else None


def grow(f, basis, g):
    """Construct left-to-right powers of g over the already built subfield."""
    old = basis
    result = old[:]
    power = g
    while solve(f, result, power) is None:
        result += [f.mul(x, power) for x in old]
        power = f.mul(power, g)
    return result


def tower(f, data):
    basis, generators = [1], []
    for x in data:
        enlarged = grow(f, basis, x)
        if len(basis) != len(enlarged):
            generators.append(x)
            basis = enlarged
    assert 2 ** len(generators) <= len(basis)
    return basis, generators


def pack(f, basis, vector):
    result = 0
    for b,x in zip(basis,vector):
        result = f.add(result, f.mul(b,x))
    return result


def check(f, degrees):
    generators = []
    for d in degrees:
        g = next(g for g in range(f.size)
                 if f.power(g, f.p**d) == g and
                 all(f.power(g, f.p**j) != g for j in range(1,d)))
        generators.append(g)
    data = (generators + [0,1,2 % f.p, f.size-1])[:6]
    if len(data) < 6:
        data += [data[0]]
    n = len(data)
    basis, header = tower(f, data)
    received = [1]
    for v in header + [0]*((f.e-1).bit_length()-len(header)):
        received = grow(f,received,v)
    assert received == basis and len(header) >= min(2, len(degrees))
    coords = [solve(f,basis,x) for x in data]
    assert all(v is not None and pack(f,basis,v)==x for x,v in zip(data,coords))
    ell = (f.p-1).bit_length()
    # Exact native output for the binary additive-mask dot-product control.
    responses = {}
    for r in range(1<<n):
        slots = [[sum(((row[k] >> j) & 1) for t,row in enumerate(coords) if r >> t & 1) % 2
                  for k in range(len(basis))] for j in range(ell)]
        capacity = f.p.bit_length()-1
        packets = []
        for block in range(2):
            native_digits = [sum(slots[j][k] << (j % capacity)
                                 for j in range(block*capacity,min((block+1)*capacity,ell)))
                             for k in range(len(basis))]
            assert all(0 <= digit < f.p for digit in native_digits)
            packed = pack(f,basis,native_digits)
            unpacked = solve(f,received,packed)
            assert native_digits == unpacked
            packets.append(unpacked)
        responses[r] = [[(packets[j//capacity][k] >> (j%capacity)) & 1
                         for k in range(len(basis))] for j in range(ell)]
        assert slots == responses[r]
    correct = 0
    masks = list(responses)
    for i in range(n):
        assert Counter(r^(1<<i) for r in masks) == Counter(masks)
        for r in masks:
            ans = [sum(((responses[r][j][k] ^ responses[r^(1<<i)][j][k])<<j)
                       for j in range(ell)) for k in range(len(basis))]
            assert pack(f,received,ans) == data[i]
            correct += 1
    print(f"F_{f.p}^{f.e}: family degrees {degrees}, data size {n}, "
          f"{len(header)} native generators, {len(basis)} basis coordinates packed per output; "
          f"{correct} actual target/seed checks")


if __name__=='__main__':
    check(Field(2,[1,1,0,0,0,0,1]),[2,3])
    check(Field(3,[2,1,0,0,1]),[2,4])
    check(Field(5,[2,0,1]),[2])
