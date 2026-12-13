"""Integer tests of the common-eigenvector identity. No spectral numerics."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product

n = 3
N = 1 << n
G = range(N)
sign = lambda bit: (-1)**(bit & 1)
par = lambda x, t: sign((x & t).bit_count())

# Plan (r,tau,random selector k,pad). B repeats one parity in two slots.
# Decoder can select either slot after seeing the plan, not encoded at B.
# Correctness is the same if k=tau (leaky selector), but (2) need not hold.
def phase_tests(leak):
    runs = 0
    kernels = None
    broken = 0
    for x in range(1 << N):
        gram = Counter()
        z = 0  # root block, averaging all targets
        priv = [Counter() for _ in G]
        proj = Counter()
        # RHS and LHS of the prewhitened eigen-equations
        # sum E[w_z w_y^T] r_y = A(y) G_z r_z. Use the Walsh basis
        # for the two possible sign readings of B, omitting common factors.
        eq = defaultdict(int)
        for tau, r, k0 in product(G, range(1 << N), range(1 if leak else 2)):
            k = (tau & 1) if leak else k0
            p = par(x, r)
            tags = [r ^ (1 << (tau ^ y)) for y in G]
            f = [p * par(x, t) for t in tags]
            t = tags[z]
            proj[tau, t, k] += 1
            for y, (t1, bit) in enumerate(zip(tags, f)):
                priv[tau ^ y][y, t1] += 1
                assert bit == sign(x >> (tau ^ y))
                gram[y, t, k, t1, k] += p * p
                eq[y, t, k] += p * bit
                runs += 1
        assert all(row == priv[0] for row in priv)
        if kernels is None:
            kernels = gram
        assert kernels == gram
        # At fixed t, tau is uniform given k unless we intentionally leak.
        mass = Counter()
        for (tau, t, k), w in proj.items():
            mass[t, k] += w
        tv = Fraction(sum(abs(N*proj[tau,t,k]-w)
                          for (t,k),w in mass.items() for tau in G),
                      2*N*sum(proj.values()))
        assert tv == Fraction(int(leak),2)
        corr = [sum(sign((x>>a)^(x>>(a^y))) for a in G) for y in G]
        fails = sum(N*w != corr[y]*par(x,t)*mass[t,k]
                    for (y,t,k),w in eq.items())
        if fails:
            broken += 1
    # A selector of one low bit of tau only distinguishes the two halves.
    print("selector leak", leak, "true decodes", runs,
          "pair law independent of X", "tag TV 0", "extra TV", tv,
          "databases with failed eigen-equation", broken)
    assert (broken > 0) == leak

def bent():
    B = lambda m, x: sign(((x >> m) & x & ((1 << m)-1)).bit_count())
    tot = 0
    for m in (0, 1, 2):
        d = 1 << (2*m)
        b = [B(m, x) for x in range(d)]
        assert all(sum(b[t]*b[t ^ y] for t in range(d)) == d*(not y)
                   for y in range(d))
        for mask in range(1<<d) if d<=4 else range(64):
            r = [sign(mask >> x) for x in range(d)]
            X = r + b
            vals = [sum(r[t]*b[t ^ y] for t in range(d)) for y in range(d)]
            assert sum(u*u for u in vals) == d*d
            for y in range(d):
                assert sum(X[t]*X[t^(y+d)] for t in range(2*d)) == 2*vals[y]
                # Multiply scalar clipping inequality by 27*d^2.
                v = abs(vals[y])
                assert 27*d*v*min(v,1<<m) >= 27*d*v*v-4*v**4
                tot += 1
    print("bent marker and clipping identities", tot)

def transitive():
    # Permutations t -> c t + b on F8, modulus x^3+x+1
    def mul(a,t):
        y = 0
        while a:
            if a&1:
                y ^= t
            a >>= 1
            t = (t<<1) ^ (11 if t & 4 else 0)
        return y
    perms = [[mul(a,t) ^ b for t in G] for a in range(1,N) for b in G]
    assert all(sorted(p) == list(G) for p in perms)
    assert all(len({(p[i],p[j]) for p in perms}) == N*(N-1)
               for i,j in product(G,G) if i!=j)
    for x in range(1<<N):
        X = [sign(x>>j) for j in G]
        assert all(sum(X[p[0]]*X[p[j]] for p in perms) == sum(X)**2-N
                   for j in range(1,N))
    print("affine permutations",len(perms),"databases",1<<N)

if __name__ == "__main__":
    phase_tests(False)
    phase_tests(True)
    bent()
    transitive()
