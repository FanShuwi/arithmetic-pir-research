"""Cut a shared cycle, insert optional prefixes, and check the formulas over F2."""
from itertools import combinations
from math import comb, log2

def powerset(s, lower=0):
    for j in range(lower, len(s)+1):
        yield from combinations(s, j)

def formula(core, outer):
    """The distinguished vertex is core[0]."""
    m = len(core)
    for cut_tuple in powerset(range(m), 1):
        cuts = list(cut_tuple)
        if cuts[0]:
            cuts = cuts[-1:] + cuts[:-1]
        blocks = [tuple(core[(a+j) % m] for j in range((b-a) % m or m))
                  for a, b in zip(cuts, cuts[1:] + cuts[:1])]
        assert core[0] in blocks[0]
        for j in range(min(len(outer)+1, len(blocks))):
            for tags in combinations(outer, j):
                term = blocks[:1] + [(i,) + w for i, w in zip(tags, blocks[1:])]
                term += blocks[1+j:] + [(i,) for i in outer if i not in tags]
                yield tuple(term)

def dictionary(core, letters):
    m = len(core)
    words = {(i,) for i in letters}
    for a in range(m):
        for size in range(1, m+1):
            w = tuple(core[(a+j) % m] for j in range(size))
            words.add(w)
            if core[0] not in w:
                words.update((i,)+w for i in letters if i not in core)
    return words

def verify(h, d):
    core = tuple(range(h))
    letters = tuple(range(h+d))
    out = letters[h:]
    used, high = set(), set()
    count = total = 0
    for c in formula(core, out):
        assert tuple(sorted(sum(c, ()))) == letters
        used.update(c)
        count += 1
        for X in powerset(range(len(c)), d+1):
            # The surviving R list determines the x set by complementation.
            rem = tuple(sorted(w[:-1] if i in X else w
                               for i, w in enumerate(c) if i not in X or len(w)>1))
            total += 1
            high.symmetric_difference_update((rem,))
    assert used == dictionary(core, letters)
    assert high == {()}
    return count, total

def greedy(n, r):
    letters = tuple(range(n))
    words = {(i,) for i in letters}
    expr = {}
    sizes = []
    for k in range(r+1, n+1):
        pending = set(combinations(letters, k))
        pool = {c:{s for s in pending if set(c) <= set(s)}
                for c in combinations(letters, k-r)}
        size = 0
        while pending:
            core = max(pool, key=lambda c: len(pool[c] & pending))
            hits = pool[core] & pending
            assert hits
            words.update(dictionary(core, letters))
            size += 1
            for s in hits:
                outer = [i for i in s if i not in core]
                expr[s] = list(formula(core, outer))
            pending.difference_update(hits)
        assert size * comb(k, k-r) <= (n+2)*comb(n, k-r)
        sizes.append(size)
    return sorted(words, key=lambda w:(len(w), w)), expr, sizes

def test(n, r):
    words, expr, sizes = greedy(n, r)
    u = len(words)
    num = {w:j for j, w in enumerate(words)}
    for w in words:
        assert len(w)==1 or num[w[:-1]] < num[w]
    # Bit-sliced computation on all 2^n addresses for each chosen seed.
    full = (1 << (1 << n)) - 1
    x = [sum(((j>>i)&1) << j for j in range(1 << n)) for i in range(n)]
    checks = 0
    for R in (0, (1<<u)-1, ((1<<u)-1)//5, pow(37, 2*u, 1<<u)):
        Y = {}
        for w in words:
            Y[w] = (full if (R>>num[w])&1 else 0)
            if len(w)==1 or (R>>num[w[:-1]])&1:
                Y[w] ^= x[w[-1]]
        for s in powerset(range(n)):
            B = 0
            for c in expr.get(s, ()):
                val = full
                for w in c:
                    val &= Y[w]
                B ^= val
            mask = sum(1<<i for i in s)
            f = sum((j & mask == mask)<<j for j in range(1 << n))
            P = f ^ B
            # Subset transform to get the residual coefficients.
            for i in range(n):
                P ^= ((P & (full ^ x[i])) << (1<<i))
            assert not any(P>>i & 1 for i in range(1<<n) if i.bit_count()>r)
            for i in range(n):
                P ^= ((P & (full ^ x[i])) << (1<<i))
            assert f == P ^ B
            checks += 1<<n
    v = sum(comb(n,i) for i in range(r+1))
    print("public greedy", n, r, sizes, "widths", (u,u,v,1),
          "total", 2*u+v+1, "basis checks", checks)

def H(x):
    if x in (0,1):
        return 0.0
    return -x*log2(x)-(1-x)*log2(1-x)

def zero(f, lo, hi):
    for _ in range(48):
        x = (lo+hi)/2
        if f(x)>0:
            lo=x
        else:
            hi=x
    return (lo+hi)/2

def g(rho):
    return 1+rho-(1+rho)*log2(1+rho)+rho*log2(rho)

def g0(rho):
    s = zero(lambda x:rho*H(x)+x*(x-rho)*log2((1-x)/x), .5, 1)
    return (1-rho/s)*H(s)

if __name__ == "__main__":
    trials = terms = parts = 0
    for n in range(1, 14):
        for h in range(1, n+1):
            a, b = verify(h, n-h)
            terms += a
            parts += b
            trials += 1
    print("formal tests", trials, "terms", terms, "high expansions", parts)
    for p in [(6, 1), (8, 2), (10, 2)]:
        test(*p)
    for F in g, g0:
        r = zero(lambda t: F(t)-H(t), 0, .5)
        print(F.__name__, "rho %.10f exponent %.10f" % (r, H(r)))
