"""Honest first-stage flat-product certificates over quadratic extensions."""
from functools import cache
from itertools import combinations, product
from math import comb, factorial, prod


class QuadraticField:
    def __init__(self, p):
        self.p = p
        self.size = p*p
        nonsquare = next(a for a in range(2, p) if pow(a, (p-1)//2, p) == p-1)
        self.add = [[((x%p + y%p) % p) + p*((x//p + y//p) % p)
                     for y in range(self.size)] for x in range(self.size)]
        self.mul = [[((x%p*(y%p) + nonsquare*(x//p)*(y//p)) % p)
                     + p*((x%p*(y//p) + x//p*(y%p)) % p)
                     for y in range(self.size)] for x in range(self.size)]
        self.neg = [self.mul[p-1][x] for x in range(self.size)]

    def sum(self, values):
        answer = 0
        for value in values:
            answer = self.add[answer][value]
        return answer

    @cache
    def pow(self, x, exponent):
        if exponent == 0:
            return 1
        return self.mul[x][self.pow(x, exponent-1)]


def flat_coeffs(d):
    degree = 2*d + 1
    poly = [0]*(d+1) + [(-1)**(k-d-1)*comb(degree,k)*comb(k-1,d)
                         for k in range(d+1, degree+1)]
    residues = []
    while len(poly) > 2:
        quotient = [0]*(len(poly)-2)
        for k in range(len(poly)-1, 1, -1):
            quotient[k-2] = poly[k]
            poly[k-1] += poly[k]
        residues.append(tuple(poly[:2]))
        poly = quotient
    residues.append(tuple(poly))
    return residues


class Instance:
    def __init__(self, p, s, d):
        self.f = QuadraticField(p)
        self.s, self.d = s, d
        self.signs = list(product((1, -1), repeat=s))
        weights = [1 + (i%p)*p + (i//p) for i in range(s)]
        self.a = [[self.f.mul[sgn % p][w] for sgn,w in zip(signs,weights)]
                  for signs in self.signs]
        self.z = [self.f.sum(a) for a in self.a]
        self.residues = flat_coeffs(d)
        self.Q = 1 << ((4*p+4).bit_length())
        assert all(1 <= b < self.Q-1 for b in range(p-1, 2*p))
        assert any(self.f.pow(z,p) != z for z in self.z)

    @cache
    def factors(self, z, y):
        f, p = self.f, self.f.p
        defect = f.add[f.mul[y][y]][f.neg[f.mul[z][y]]]
        return [f.mul[f.add[f.mul[a%p][z]][f.mul[b%p][y]]][f.pow(defect,e)]
                for e,(a,b) in enumerate(self.residues)]

    @cache
    def flat(self, z, ys):
        f, d = self.f, self.d
        budget = [1] + [0]*d
        for y in ys:
            local = self.factors(z, y)
            budget = [f.sum(f.mul[budget[e-j]][local[j]] for j in range(e+1))
                      for e in range(d+1)]
        return f.sum(f.mul[v][f.pow(z,2*(d-e))] for e,v in enumerate(budget))

    def lift(self, beta, bit, sign):
        raw = (beta + sign*bit) % self.Q
        # All words here are internal and the first honest cut is 0.
        assert raw == beta + sign*bit and 0 not in (beta, (beta+1) % self.Q)
        return raw


def small_prime(p, s, d):
    inst = Instance(p,s,d)
    f, count = inst.f, 2**s
    assert p <= 2*d+1
    # Explicit coefficient for each unfixed measure entry, on actual words.
    matrices = []
    for bit in (0,1):
        beta = p-bit
        projection = []
        for a,z in zip(inst.a, inst.z):
            vals = []
            for signs in inst.signs:
                words = [inst.lift(beta,bit,sgn) for sgn in signs]
                y = f.sum(f.mul[ai][(sgn*w) % p] for ai,sgn,w in zip(a,signs,words))
                vals.append(inst.flat(z,(y,)))
            spec = []
            for mask in range(count):
                parity = [prod(v[j] for j in range(s) if mask>>j&1) for v in inst.signs]
                coeff = f.sum(f.mul[val][(sgn*pow(count,-1,p))%p]
                              for val,sgn in zip(vals,parity))
                if mask.bit_count() > d:
                    assert coeff == 0
                spec.append(coeff)
            # Allowed constraints sum to the equation at all-positive v.
            assert f.sum(spec[mask] for mask in range(count) if mask.bit_count()<=d) == vals[0]
            projection.append(vals[0])
        matrices.append(projection)
    assert matrices[0] == matrices[1]
    assert 1 != (-1)%p
    print(f'p={p} GF(p²) d={d} s={s} single label: same allowed-row combination; targets +1,-1')


def large_prime(p,s,d):
    inst = Instance(p,s,d)
    f, m = inst.f, p-2*d
    assert 2 <= m <= s+1
    exponents = [2*d+1] + [1]*(m-1)
    assert sum(exponents)==p
    # On every zero-pad seed, direct coefficient for the isolated parent is z^p.
    norm = []
    for z in inst.z:
        columns = [0]*(m+1)
        for selected in range(m+1):
            mobius = (-1)**(m-selected)*comb(m,selected)
            columns[0] = f.add[columns[0]][mobius%p]
            for k in range(1,selected+1):
                coeff = inst.flat(z,(z,)*k)
                wt = (mobius*comb(selected,k)*(-2)**k)%p
                columns[k] = f.add[columns[k]][f.mul[wt][coeff]]
        assert all(value==0 for value in columns[:m])
        norm.append(f.mul[pow((-2)**m,-1,p)][columns[m]])
    assert norm == [f.pow(z,p) for z in inst.z]
    assert (sum((-1)**(m-r)*comb(m,r)*(-1)**r for r in range(m+1))
            == (-2)**m)
    # Individual honest singleton-projection equations are differenced on actual pads.
    # The total-difference order p extracts the indicated multi-index since
    # every surviving subset has total degree <=p.
    actual_by_row = []
    inv_two = pow(2,-1,p)
    for i in range(s):
        row = []
        for a,z in zip(inst.a,inst.z):
            ai = a[i]
            values = [0]*(m+1)
            for ts in product(*(range(e+1) for e in exponents)):
                wt = prod((-1)**(e-t)*comb(e,t) for e,t in zip(exponents,ts)) % p
                # Only the i-th sign matters for alpha=0 and these words.
                for v in (1,-1):
                    ys = [f.mul[ai][(v*inst.lift(p+t,0,v))%p] for t in ts]
                    for k in range(1,m+1):
                        for subset in combinations(range(m),k):
                            term = inst.flat(z, tuple(ys[j] for j in subset))
                            factor = (v*inv_two*wt*(-2)**k)%p
                            values[k] = f.add[values[k]][f.mul[factor][term]]
            assert all(value==0 for value in values[:m])
            unit = ((-2)**m * (-1)**d * comb(2*d,d) * prod(factorial(e) for e in exponents))%p
            assert unit != 0 and values[m] == f.mul[unit][f.pow(ai,p)]
            row.append(f.mul[pow(unit,-1,p)][values[m]])
        actual_by_row.append(row)
    assert [f.sum(vals) for vals in zip(*actual_by_row)] == norm
    print(f'p={p} GF(p²) d={d} s={s} m={m} powers={exponents}: normalized top RHS 1; sum of honest singleton constraints RHS 0')


def digit_budget_check():
    for p in (3,5,7):
        def digits(k):
            total = 0
            while k:
                total += k%p
                k //= p
            return total
        # Max achievable digit sum using exactly e total degree and r powers.
        cap = 70
        costs = [0] + [-cap]*cap
        for r in range(1,5):
            costs = [max(costs[e-k]+digits(k) for k in range(e+1))
                     for e in range(cap+1)]
            for target in range(1,max(costs)+1):
                h,b = divmod(target, r*(p-1))
                expected = r*(p**h-1)+b*p**h
                assert next(e for e,v in enumerate(costs) if v>=target) == expected
    print('Digit budget verified by exact dynamic programming for p=3,5,7; r=1..4; E<=70')


def check_majority_repair():
    d, blocks, Q = 2, 2, 32
    length = 2*d+1
    pads = [0,31,14,25,1, 31,0,21,8,25]
    cut = next(c for c in range(2*len(pads)+1)
               if all(c not in (b,(b+1)%Q) for b in pads))
    assert cut > 0

    def lift(x):
        return x+Q*(x<cut)

    def majority(xs):
        out = 0
        for bits in product((0,1), repeat=len(xs)):
            if sum(bits) > d:
                out += prod(x if bit else 1-x for x,bit in zip(xs,bits))
        return out

    for p in (3,5,7):
        for center in product((0,1),repeat=blocks):
            tables = []
            for block,c in enumerate(center):
                vals = {}
                for mask in range(1<<length):
                    hs = []
                    for j in range(length):
                        v = (-1)**(mask>>j&1)
                        beta = pads[block*length+j]
                        h = v*lift((beta+v*c)%Q)
                        assert h == c+v*lift(beta)
                        hs.append(h%p)
                    vals[mask] = majority(hs)%p
                tables.append(vals)
            n = length*blocks
            vals = [prod(tables[b][mask>>(length*b)&((1<<length)-1)]
                         for b in range(blocks))%p for mask in range(1<<n)]
            for bit in range(n):
                for mask in range(1<<n):
                    if not mask>>bit&1:
                        i,j = mask,mask|(1<<bit)
                        vals[i],vals[j] = (vals[i]+vals[j])%p,(vals[i]-vals[j])%p
            assert vals[0] == (2**n*prod(center))%p
            assert not any(vals[k] for k in range(1,1<<n) if k.bit_count()<=d)
    print(f'Majority repair: {blocks} disjoint labels, d={d}, 1024 targets for every center; wrap-inclusive honest cut {cut}, p=3,5,7')


if __name__ == '__main__':
    digit_budget_check()
    check_majority_repair()
    for params in [(3,4,1), (3,6,3), (5,4,2), (7,6,4)]:
        small_prime(*params)
    for params in [(5,4,1), (7,4,2), (11,4,4), (7,4,1)]:
        large_prime(*params)
