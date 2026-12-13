"""Two-threshold identity as Laurent polynomials and small full-law tests."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product, permutations, combinations
from math import factorial


def functions():
    # Key n is the monomial exp(1/4)^n. Integrate
    # (a*z+b)*(u-z)*exp(z) between the specified limits.
    def piece(t, a, b, u, l, r, shift=0, sign=1):
        x, y, z = -a, a*u-b, b*u
        for s, coeff in [(l, -sign), (min(u, r), sign)]:
            if l >= min(u, r): continue
            assert int(s*4) == s*4
            t[int(s*4)+shift] += coeff*(x*s**2+(y-2*x)*s+z-y+2*x)

    def direct(u, corrected):
        t = defaultdict(Q)
        for offset, sign in ([(1, 1), (0, -1)] if corrected else [(0, 1)]):
            piece(t, 1, 2+offset, u, -2-offset, -1-offset, 4*offset, sign)
            piece(t, -1, -offset, u, -1-offset, -offset, 4*offset, sign)
        return t

    def interval(t):
        # Outward enclosure by positive Taylor terms for exp(1/4).
        lo = sum(Q(1, 4**j*factorial(j)) for j in range(26))
        hi = lo+2*Q(1, 4**26*factorial(26))
        a = b = 0
        for n, c in t.items():
            ends = c*lo**n, c*hi**n
            a += min(ends)
            b += max(ends)
        return a, b

    vals = []
    clean = lambda t: {n:c for n, c in t.items() if c}
    for j in range(-18, 21):
        u = Q(j, 4)
        t = clean(direct(u, True))
        x, y = direct(u+1, False), direct(u, False)
        assert t == clean({n:x[n]-y[n] for n in x.keys()|y.keys()})
        if u <= -3: assert not t
        if u >= 0: assert t == {0:1, -4:-2, -8:1}
        vals.append(interval(t))
    assert all(a == b or a[1] < b[0] for a, b in zip(vals, vals[1:]))
    assert interval(direct(5, False))[0] > 5*vals[-1][1]
    print("two thresholds:", len(vals), "log ratios, Laurent identities, monotone and flat on [0,5]")


def induced():
    # Scalar signs, N=M=3, one cell. All choices of three matchings.
    # Each predetermined triple has a single fixed readout.
    m = 3
    ii = tuple(range(m))
    ss = [s for k in range(1, m+1) for s in combinations(ii, k)]
    pp = tuple(permutations(ii))
    signs = tuple(product((-1, 1), repeat=m))
    maps = [(i, a, p[a]) for i in ii for a in ii for p in pp]
    weights = {(i, a, b): (-1 if (a==b==0 or i==a==b) else 1)
               for i, a, b in maps}
    def score(l, r, entries, maxima=None):
        # Average over words, optimizing both local sign tables separately
        # for each word. But l,r are fixed. Optimize the right signs in closed form.
        val = 0
        for index, y in enumerate(signs):
            columns = [[(a, y[i]*weights[i,a,b]) for i,a,b in entries
                        if a in l and b==bb] for bb in r]
            optimum = max(sum(abs(sum(x[a]*w for a,w in c)) for c in columns)
                       for x in signs)
            val += optimum
            if maxima is not None:
                maxima[index] = max(maxima[index], Q(optimum, m*(len(l)+len(r))))
        return Q(val, len(signs)*m*(len(l)+len(r)))
    means = {(l, r):Q() for l in ss for r in ss}
    gaps = changes = 0
    high = Q()
    smallest = Q(1)
    for p in product(pp, repeat=m):
        entries = [(i, a, p[i][a]) for i in ii for a in ii]
        perword = [Q() for _ in signs]
        v = {(l, r):score(l,r,entries,perword) for l,r in means}
        for key in means: means[key] += v[key]/len(pp)**m
        best = max(v.values())
        adaptive = sum(perword)/len(signs)
        assert adaptive >= best
        changes += int(adaptive > best)
        gaps += int(best > v[ii,ii])
        high = max(high, best)
        smallest = min(smallest, best)
    base = {k:score(*k,maps)/len(pp) for k in means}
    assert all(means[key] >= base[key] for key in means)
    assert max(base.values()) < high <= Q(1, 2)
    print("coupled sign tests:", len(pp)**m, "graphs,", len(means),
          "pairs of nonempty subsets, H range", smallest, high,
          "product-law H", max(base.values()), "strict induced gains", gaps, "word-dependent gaps", changes)


if __name__ == "__main__":
    functions()
    induced()
