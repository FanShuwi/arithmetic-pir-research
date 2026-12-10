"""Exact finite tests accompanying the cubic arithmetic-PIR proof (stdlib only)."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb, prod

# Four rows with two isolating tests each. Bit 0 identifies group 0.
ROWS = ((1, 2), (4, 9), (5, 10), (6, 8))


def selected(mask, size):
    return [i for i in range(size) if mask >> i & 1]


def threshold_derivative_checks():
    def row_at(row, g):
        return prod(1 - sum(1 - g[h] for h in selected(test, 4)) for test in row)

    def threshold(v):
        return sum(prod(v[j] for j in t) for t in combinations(range(4), 3)) - 3 * prod(v)

    counts = []
    checks = 0
    for g in product((0, 1), repeat=4):
        v = [row_at(row, g) for row in ROWS]
        if not all(g):
            counts.append(sum(x == 0 for x in v))
        assert threshold(v) == prod(g)
        for j in range(4):
            for y in (-11, 2, 17):
                changed = v.copy()
                changed[j] = y
                assert threshold(changed) == prod(g)
                checks += 1
    return min(counts), checks


def choose_cut(words, modulus):
    bad = set(words) | {(w + 1) % modulus for w in words}
    return next(c for c in range(2 * len(words) + 1) if c not in bad)


def privacy_and_flags():
    counts = []
    different = 0
    first_lift_flags = set()
    modulus = 8
    for i in (0, 1):
        distribution = Counter()
        for alpha, b0, b1, b2 in product(range(2), range(8), range(8), range(8)):
            u = i ^ alpha
            c0, c1 = choose_cut((b0, b1), modulus), choose_cut((b2,), modulus)
            f = int(b0 < c0)
            first_lift_flags.add(f)
            different += c0 != c1
            words = ((b0, c0, alpha * (1-2*u)), (b1, c0, -alpha * (1-2*u)),
                     (b2, c1, f * (1-2*u)))
            raw = []
            for beta, cut, step in words:
                y = (beta + step) % modulus
                assert y + modulus*(y < cut) == beta + modulus*(beta < cut) + step
                raw.append(y)
            distribution[(u, *raw)] += 1
        counts.append(distribution)
    assert counts[0] == counts[1] and set(counts[0].values()) == {1}
    assert first_lift_flags == {0, 1} and different > 0
    return len(counts[0]), different


class Quad:
    """Z[i] or Z[z]/(1+z+z^2) with no numerical approximations."""
    zero = (0, 0)
    one = (1, 0)

    def __init__(self, ell):
        self.ell = ell
        self.roots = ((1, 0), (0, 1), (-1, 0), (0, -1)) if ell == 2 else ((1, 0), (0, 1), (-1, -1))

    def root(self, j):
        return self.roots[j % len(self.roots)]

    @staticmethod
    def add(x, y):
        return x[0]+y[0], x[1]+y[1]

    @staticmethod
    def scale(x, integer):
        return x[0]*integer, x[1]*integer

    def mul(self, x, y):
        a, b = x
        c, d = y
        return a*c-b*d, a*d+b*c - (b*d if self.ell == 3 else 0)

    def times(self, xs):
        ans = self.one
        for x in xs:
            ans = self.mul(ans, x)
        return ans

    def plus(self, xs):
        ans = self.zero
        for x in xs:
            ans = self.add(ans, x)
        return ans

    def fourier(self, values):
        ell = self.ell
        powers = len(self.roots) // ell
        out = dict(values)
        for j in range(len(next(iter(out)))):
            out = {t: self.plus(self.mul(self.root(-powers*t[j]*u),
                                        out[t[:j] + (u,) + t[j+1:]]) for u in range(ell))
                   for t in out}
        return out


def four_block_fourier(ell):
    ring = Quad(ell)
    patterns = [(1, 1), (1, ell-1), (ell-1, 1), (ell-1, ell-1)]
    full = sum(patterns, ())
    maxima = []
    for bits in ((1, 1, 1, 1), (0, 1, 1, 1), (0, 0, 0, 0)):
        modulus = 128
        raw = [0, 127, 1, 126] + [(29*i + 7) % modulus for i in range(28)]
        cut = choose_cut(raw, modulus)
        def lift(x):
            return x + modulus * (x < cut)

        local_public, local_formal = [], []
        for b, (row, pattern) in enumerate(zip(ROWS, patterns)):
            public_at, formal_at = {}, {}
            for u in product(range(ell), repeat=2):
                exponent = u[0]+2*u[1] if ell == 2 else (pattern[0]*u[0] - pattern[1]*u[1]) % 3
                theta, inv = ring.root(exponent), ring.root(-exponent)
                public, formal = [], []
                for j, bit in enumerate(bits):
                    start = 2*(4*b+j)
                    beta = raw[start:start+2]
                    y = [(coord + bit*step) % modulus for coord, step in zip(beta, theta)]
                    public.append(ring.mul(inv, tuple(map(lift, y))))
                    formal.append(ring.add((bit, 0), ring.mul(inv, tuple(map(lift, beta)))))
                assert public == formal

                def row_value(estimates):
                    factors = []
                    for test in row:
                        indices = selected(test, 4)
                        factors.append(ring.add((1-len(indices), 0),
                                                ring.plus(estimates[j] for j in indices)))
                    return ring.times(factors)

                public_at[u], formal_at[u] = row_value(public), row_value(formal)
            local_public.append(public_at)
            local_formal.append(formal_at)
        residual, approximation, target = {}, {}, {}
        for u in product(range(ell), repeat=8):
            exponent = (len(ring.roots)//ell) * sum(t*x for t, x in zip(full, u))
            character = ring.root(exponent)
            def row_threshold(tables):
                values = [tables[b][u[2*b:2*b+2]] for b in range(4)]
                e3 = ring.plus(ring.times(values[j] for j in t) for t in combinations(range(4), 3))
                return ring.mul(character, ring.add(e3, ring.scale(ring.times(values), -3)))
            approximation[u] = row_threshold(local_public)
            target[u] = ring.scale(character, prod(bits))
            residual[u] = ring.add(target[u], ring.scale(row_threshold(local_formal), -1))
        spectrum = ring.fourier(residual)
        highest = max(sum(x != 0 for x in t) for t,v in spectrum.items() if v != ring.zero)
        # This tester has at least three zero rows on every false input.
        # Each term needs at least two block errors, with >=1 cancelled position each.
        assert highest <= 6
        retained = {t: (value if sum(x != 0 for x in t) <= 6 else ring.zero)
                    for t, value in spectrum.items()}
        back = ring.fourier(retained)
        for u in approximation:
            neg_u = tuple((-x) % ell for x in u)
            recovered = ring.add(ring.scale(approximation[u],ell**8), back[neg_u])
            assert recovered == ring.scale(target[u],ell**8)
        for coeff in retained.values():
            x, y = coeff
            if ell == 3:
                assert [ring.mul(ring.root(j),coeff)[0] for j in range(3)] == [x,-y,y-x]
            else:
                assert [ring.mul(ring.root(j),coeff)[0] for j in (0,2)] == [x,-x]
        maxima.append(highest)
    return maxima


ONE = (1, 0, 0, 1)
ZERO = (0, 0, 0, 0)


def mm(x, y):
    a,b,c,d=x
    e,f,g,h=y
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def addm(x, y):
    return tuple(a+b for a,b in zip(x,y))


def scalem(x, k):
    return tuple(a*k for a in x)


def transition(pos, label):
    return ((pos+2*label)%7-2, (2*pos+label)%5-1,
            (3*pos-label)%7-3, (pos+3*label)%5-2)


def subst(pos, block, old):
    if old == 0:  # The constant-true letter; arbitrary upper matrix allowed.
        return transition(pos, 0)
    return addm(transition(pos, old), scalem(transition(pos, 7+3*block+old), block+2))


def automaton_contraction():
    checks = 0
    for word in ((1,2,1,0,2,1,1,2), (2,1,1,2,2,0,1,1)):
        for which in ((0,1), (0,2,3), (0,1,2,3)):
            slots = [(b, test) for b in which for test in ROWS[b]]
            v = len(slots)
            padded_length = 2*v+2
            literal = ZERO
            for alloc in product(*[[-1] + selected(mask,4) for _,mask in slots]):
                coeff = prod(1-mask.bit_count() for j,(_,mask) in enumerate(slots) if alloc[j] == -1)
                if not coeff:
                    continue
                value, pos = ONE, 0
                for p, letter in enumerate(word):
                    for j,(b,_) in enumerate(slots):
                        if alloc[j] == p//2:
                            value = mm(value, subst(pos,b,letter)); pos += 1
                for p in range(pos,padded_length):
                    value = mm(value,transition(p,0))
                literal = addm(literal,scalem(value,coeff))

            layer = {((1<<v)-1,0):ONE}
            for group in range(4):
                following = defaultdict(lambda:ZERO)
                for (available, pos), prefix in layer.items():
                    allowed = sum(1<<j for j,(_,mask) in enumerate(slots)
                                  if (available>>j)&1 and (mask>>group)&1)
                    take = allowed
                    while True:
                        out, ptr = prefix, pos
                        for letter in word[2*group:2*group+2]:
                            for j in selected(take,v):
                                out = mm(out,subst(ptr, slots[j][0],letter)); ptr += 1
                        key = available ^ take, ptr
                        following[key] = addm(following[key],out)
                        if not take:
                            break
                        take = (take-1)&allowed
                layer = following
            merged = ZERO
            for (unused,pos), value in layer.items():
                coeff = prod(1-slots[j][1].bit_count() for j in selected(unused,v))
                for p in range(pos,padded_length):
                    value = mm(value,transition(p,0))
                merged = addm(merged,scalem(value,coeff))
            assert merged == literal
            checks += 1
    return checks


def walsh(values):
    out = list(values)
    j = 1
    while j < len(out):
        for start in range(0,len(out),2*j):
            for h in range(j):
                i = start+h
                a,b = out[i],out[i+j]
                out[i],out[i+j] = a+b,a-b
        j *= 2
    return out


def check_ragavan():
    ranks = []
    for D in (7, 11, 15):
        vals = [int(x.bit_count()%4==3) for x in range(1<<D)]
        tr = walsh(vals)
        assert all(abs(a) == 1<<((D-3)//2) for a in tr[1:-1])
        rank = sum(a != 0 for a in tr)
        assert rank == 1<<D
        ranks.append(rank)
    for D,t in ((7,1),(7,2),(11,1),(15,3)):
        half=(D-1)//2
        left=[sum(1<<((p+j)%D) for j in range(1,half+1)) for p in range(D)]
        right=[((1<<D)-1) ^ m ^ (1<<p) for p,m in enumerate(left)]
        for x in range(1<<D):
            got=0
            for p in selected(x,D):
                l,r=(left[p]&x).bit_count(),(right[p]&x).bit_count()
                got ^= (comb(l,t)&comb(r,t)&1)
            assert got == comb(x.bit_count(),2*t+1)%2
    js = []
    for p in range(8,12):
        lo = (6*(1<<p)+4)//5
        J = lo + (2-lo)%(2*p+1)
        assert J <= 5*(1<<p)//4
        # The published A=24, c0=0 schedule. The proof covers every A>=10.
        A,M,B = 24, 3*J+24+16, J*J
        cap=degree=0
        for j in range(1,J+1):
            cap,degree=2*cap+1,2*degree+1
            while cap>B or (j==J and cap>M):
                cap=max(M,cap-(cap-M+A-1)//A)
                if degree>cap:
                    degree=0
        assert degree==3
        js.append(J)
    return ranks,js


if __name__=="__main__":
    hits,checks=threshold_derivative_checks()
    print("Zero rows guaranteed by the toy tester:", hits, "/ 4; single-block substitutions:", checks)
    print("Equiprobable prefixes per target; occurrences of unequal stage cuts:", privacy_and_flags())
    for ell in (2,3):
        print(f"Eight public positions, ell={ell}, maximum residual weights:", four_block_fourier(ell))
        print("Checked the scaled identity at", 3*ell**8, "public-input/hidden-word pairs")
    print("Noncommuting positional-matrix contractions against literal expansion:", automaton_contraction())
    ranks,js=check_ragavan()
    print("Exact rational convolution ranks for 7, 11, 15 positions:", ranks)
    print("Explicit final degree-three stage counts in the A=24 schedule:", js)
