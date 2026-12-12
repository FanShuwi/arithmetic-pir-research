"""Small exact checks for the refinement, the schedule and the two samplers."""
from collections import Counter
from fractions import Fraction
from itertools import product, combinations
from math import comb
from random import Random


def sign(i):
    return 1 - 2*(i.bit_count() & 1)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def signs(word, masks):
    return tuple(sign(word & r) for r in masks)


def two_steps(p):
    # One Fourier parent on three two-bit blocks. Treat its hidden sign
    # as an extra single bit in this small test. The protocol in the proof
    # uses the product of the separate block signs instead.
    blocks = (3, 12, 48)
    a3 = list(product((1, -1), repeat=3))
    a2 = list(product((1, -1), repeat=2))
    mu1 = pow(48, -1, p)  # mu = chi_[3] / (2^3 3!)
    inv8, inv4 = pow(8, -1, p), pow(4, -1, p)
    rng = Random(p)
    def times(x, y):
        return tuple(a*b for a, b in zip(x, y))
    def parity(x):
        return x[0]*x[1]*x[2]

    # pub = chi_[3] - 2 * chi_[3] times the twisted homogeneous flat gate.
    def pieces(v, y):
        second, third = 0, 0
        for tau in a3:
            z = dot(tau, v)
            h = dot(tau, y)
            # chi(v) * chi(v*tau) = chi(tau)
            second += parity(tau)*3*z*h*h
            third -= parity(tau)*2*h**3
        return (-2*mu1*second % p, -2*mu1*third % p)

    # Formal homogeneous coefficients of the negative low projection.
    def child(rows):
        out = [[0, 0] for _ in range(4)]
        x, pads = rows[0], rows[1:]
        for v in a3:
            y = [a*x+b for a,b in zip(v, pads)]
            val = pieces(v, y)
            for j, c in enumerate((1,)+v):
                for k in range(2):
                    out[j][k] -= inv8*c*val[k]
        return [[x % p for x in pair] for pair in out]

    # Second gate, d=0. Choose a separate coefficient extractor for m=2,3.
    zs = [v[0]+2*v[1] for v in a2]
    assert len({x % p for x in zs}) == 4
    mu = {}
    for v,z in zip(a2,zs):
        coeffs = [1]
        for h in zs:
            if z == h:
                continue
            inv = pow(z-h, -1, p)
            coeffs = [inv*((coeffs[j-1] if j else 0) - h*(coeffs[j] if j < len(coeffs) else 0)) % p
                      for j in range(len(coeffs)+1)]
        for k in (2,3):
            mu[k,v] = coeffs[k]
    assert all(sum(mu[k,v]*z**j for v,z in zip(a2,zs)) % p == (j==k)
               for k in (2,3) for j in range(4))

    # Precompute C_{A,m} on arbitrary native values, not only Boolean ones.
    table = {x:child(x) for x in product(range(p), repeat=4)}
    def pub2(j, v, y):
        value = 0
        for t in a2:
            u = times(t, v)
            l = tuple((a*t[0]+2*b*t[1]) % p for a,b in zip(*y))
            value += sum(mu[k,u]*table[l][j+1][k-2] for k in (2,3))
        return v[0]*v[1]*value % p

    checked = 0
    for bit, trial in product((0,1),range(4)):
        # The small test uses native pads for both stages, and a no-flat
        # second gate. It thereby permits raw F_p entries in the second step.
        data = (bit,) + tuple(rng.randrange(p) for _ in range(3))
        c = [sum(pair) % p for pair in table[data]]
        final = [c[0]]
        for j in range(3):
            b = [[rng.randrange(p) for _ in data] for _ in range(2)]
            local = []
            for v in a2:
                y = [[(b[i][l]+v[i]*data[l]) % p for l in range(4)] for i in range(2)]
                local.append(pub2(j, v, y))
            assert sum(x[0]*x[1]*y for x,y in zip(a2,local))*inv4 % p == c[j+1]
            final.append((local,[-inv4*sum((1 if t<0 else x[t])*y for x,y in zip(a2,local)) % p
                                 for t in (-1, 0, 1)]))
        for u in range(64):
            v = signs(u, blocks)
            y = [(x*bit+b) % p for x,b in zip(v,data[1:])]
            subtotal = parity(v)+sum(pieces(v,y))
            goal = sign(u)*(1-2*bit) % p
            assert (subtotal+c[0]+dot(v,c[1:])) % p == goal
            subtotal += final[0]
            for j,(local, coeffs) in enumerate(final[1:]):
                x = signs(u, (1<<(2*j), 2<<(2*j)))
                subtotal += local[a2.index(x)] + dot((1,)+x,coeffs)
            assert subtotal % p == goal
            checked += 1
    print(f"F{p}: {len(table)} formal inputs, {checked} two-stage decodes on all 64 public bit strings")


def schedule():
    for a in (10, 16, 24, 40, 64, 100):
        n = 2**a-2
        L = (a*a).bit_length()-1
        m = (n+2**L-1) >> L
        T = 8*(a+2)
        cap = 5*m+8*L*T
        t, hidden, cost = m, m, 0
        trace, bsum = 0, 0
        for level in range(L+1):
            b = 2**(L-level)
            rounds = 24 if level<L else 12*a
            for _ in range(rounds):
                cost += b
                if t>=T:
                    d = t//16
                    hidden += 2*d
                    trace += t
                    assert hidden <= cap and t <= cap
                    t -= d+1
            if level<L:
                bsum += t
                t *= 2
        assert t<T and m+2*(m+bsum)<=cap
        assert cost < 48*2**L+12*a
        print(f"a={a} m={m} cap={cap} simulated max-path degree={hidden} terminal={t} sum(widths)={cost}")


def tv(l, r):
    assert l.total() == r.total()
    return Fraction(sum(abs(l[v]-r[v]) for v in l.keys() | r.keys()), 2*l.total())


def samplers():
    # Left receives the public address and both words. Second word uses
    # an old raw pad bit, so this tests the joint law across layers.
    p = 5
    for l in (3, 5, 7):
        cnt = Counter(j%p for j in range(2**l))
        left, right = [], []
        for i in range(4):
            a, b = Counter(), Counter()
            for mask,x,y in product(range(4),range(p),range(p)):
                v = mask^i
                h = (mask & 1, (x>>1)&1)
                obs = (v, (x+sign(v&2)*h[0])%p, (y+sign(v&1)*h[1])%p)
                a[obs] += cnt[x]*cnt[y]
                b[mask,x,y] += cnt[x]*cnt[y]
                assert (obs[1]-x)%p == sign(v&2)*h[0]%p
                assert (obs[2]-y)%p == sign(v&1)*h[1]%p
            left.append(a)
            right.append(b)
        delta = max(tv(a,b) for a,b in combinations(left,2))
        exact = Fraction(2*(2**l%p)*(p-2**l%p),p*2**l)
        assert 0 < delta <= 2*exact
        assert all(row==right[0] for row in right)
        print(f"mod 5, {l} bits per pad: left TV={delta}, right TV=0, bound={2*exact}")
    # Two public even cuts, one level of three dyadic pads, direct fallback.
    K, cuts, H = 16, (0, 2), 3
    results = []
    for i in range(4):
        seen, red, simple = Counter(), 0, Counter()
        for mask in range(4):
            u = mask ^ i
            for pads in product(range(K), repeat=H):
                shifts = tuple(sign(u&r)*((mask&r).bit_count()%2) for r in (1,2,3))
                values = tuple((x+b)%K for x,b in zip(pads, shifts))
                simple[u,values] += 1
                c = next((c for c in cuts if all(c not in (x,(x+1)%K) for x in pads)),None)
                if c is None:
                    seen[1,i] += 1
                    red += 1
                else:
                    lift = lambda x:x+K*(x<c)
                    assert all(lift(y)==lift(x)+b for x,y,b in zip(pads,values,shifts))
                    seen[0,u,values] += 1
        assert len(simple)==4*K**H and max(simple.values())==1
        results.append(seen)
    rho = Fraction(red,4*K**H)
    delta = max(tv(a,b) for a,b in combinations(results,2))
    assert 0 < rho <= Fraction(2*H,K)**len(cuts) and rho<=delta<=2*rho
    print(f"even cuts: override probability={rho}, left TV={delta}, right TV=0, failure=0")


if __name__ == '__main__':
    two_steps(7)
    schedule()
    samplers()
