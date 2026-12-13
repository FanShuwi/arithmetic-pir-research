"""Finite likelihood, posterior and communication checks for INFORMATION.md.
Standard library only. Integer counts and exact fractions except printed estimates.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, prod, log, log2, ceil


def words(q, t, k, m=1, factor=False):
    """Evaluate a length-k message of m-vector coefficients. Multiply by s if asked."""
    for c in product(range(q**m), repeat=k):
        yield tuple(sum(q**j * (sum((x // q**j) % q * s**(i+factor)
                                   for i, x in enumerate(c)) % q)
                        for j in range(m)) for s in range(1, t+1))


def check_count():
    for q, t, k, m in [(5, 4, 1, 2), (5, 4, 2, 2), (7, 6, 3, 1),
                       (7, 6, 5, 1), (11, 9, 2, 1)]:
        h = q**m
        c = [F(i+1, t+2) for i in range(t)]
        e = [h*(1-p) for p in c]
        vals = [(c[i], c[i]+e[i]) for i in range(t)]
        actual = sum(prod(vals[i][x == 0] for i, x in enumerate(w))
                     for w in words(q, t, k, m, True) if any(w))
        formula = sum((h**(k-sum(S))-1)*prod((e[i] if b else c[i])
                                              for i, b in enumerate(S))
                      for S in product((0, 1), repeat=t) if sum(S) < k)
        assert actual == formula <= h**k
        print("MDS", (q, t, k, m), "off-diagonal/size", actual/h**k)


def view_check(q=5, t=4, r=2):
    # Simulated affine polynomial P*. B receives only [P*(G y)=0].
    # Constant flags coalesced as a single public class with zero TV.
    # q possible exceptional inputs have multiplicity q-1, constants q.
    # The whole public seed is present: TV averages conditional distances.
    code = list(words(q, t, r, factor=True))
    scale = q**r
    cutoff = F(25, 2)
    tv = loss = sq = sq_full = F(0)
    for seed in product(range(-1, q), repeat=t):
        ps = F(prod(q if h == -1 else q-1 for h in seed), q**(2*t))
        real = Counter(tuple(int(v == h) for v, h in zip(w, seed)) for w in code)
        for o in product((0, 1), repeat=t):
            if any(b and h < 0 for h, b in zip(seed, o)):
                continue
            ref = F(prod(1 if b else q-1 for h, b in zip(seed, o) if h >= 0),
                    q**sum(h >= 0 for h in seed))
            mass = F(real[o], scale)
            tv += ps * abs(mass-ref) / 2
            sq_full += ps * mass**2 / ref
            # For each contributing sharing, likelihood equals 1/ref.
            if 1 > cutoff * ref:
                loss += ps * mass
            else:
                sq += ps * mass**2 / ref
    B = F(2*q-1, q)
    assert sq_full <= 1+B**t/scale
    assert sq <= 1+cutoff/scale
    assert max(0, 2*tv-loss)**2 <= 2*loss+cutoff/scale
    print("B view", (q, t, r), "TV", tv, "lost", loss, "truncated second", sq,
          "full second", sq_full)
    # Counterexample to the use of single-copy chi-square as a necessary test.
    # With q=257, reveal Y with probability 1/4 and give an erasure otherwise.
    q0 = 257
    p = F(1, 4)
    B0 = 1+p*(q0-1)
    assert p < F(1, 2) and B0**2 > q0
    print("revelation", "normalized MI", p, "Gram", B0, "B^2/M", B0**2/q0)


def decode_check(q=5, t=4, k=2):
    # In a randomized symbol experiment take the true candidate to be 0.
    code = list(words(q, t, k))
    assert not any(code[0])
    for label in ["partition", "symmetric"]:
        chan = Counter()
        for true, a in product(range(q), range(1, q)):
            def score(s):
                return tuple(s[(true + a*v) % q] for v in range(q))
            if label == "partition":
                bucket = next(b for b in [(0, 1), (2,), (3, 4)] if true in b)
                out = score([F(q*(v in bucket), len(bucket)) for v in range(q)])
                chan[out] += F(1, q*(q-1))
            else:
                for z in range(q):
                    probs = [F(9, 10) if z == v else F(1, 10*(q-1)) for v in range(q)]
                    chan[score([q*p for p in probs])] += probs[true]/(q*(q-1))
        assert sum(chan.values()) == 1
        fail = wrong = F(0)
        scores = Counter()
        for observations in product(chan, repeat=t):
            mass = prod(chan[x] for x in observations)
            values = [prod(observations[i][v] for i, v in enumerate(w)) for w in code]
            scores[values[0]] += mass
            fail += mass*(values[0] <= max(values[1:]))
            wrong += mass*sum(values[1:])
        c = (q-sum(x[0]*p for x, p in chan.items()))/(q-1)
        direct = sum(prod(c if b else q-(q-1)*c for b in w) for w in code[1:])
        bound = min(sum(p for s, p in scores.items() if s < g)+q**k/g for g in scores)
        assert direct == wrong <= q**k and fail <= bound
        print("client", label, "tie or loss", fail, "threshold bound", bound,
              "expected wrong sum", wrong)


def adaptive():
    # All two-variable quadratics over F_3, independent shares a,b.
    q = 3
    pts = list(product(range(q), repeat=2))
    n = 0
    for c, d, f, l, h, j in product(range(q), repeat=6):
        def quadratic(x, y):
            return (l*x*x + h*x*y + j*y*y) % q
        def full(x, y):
            return (c+d*x+f*y+quadratic(x, y)) % q
        for (x, y), (v, w) in product(pts, repeat=2):
            observed = (full(x, y)+(d+2*l*x+h*y)*v+(f+h*x+2*j*y)*w+quadratic(v, w)) % q
            assert observed == full(x+v, y+w)
            n += 1
    print("quadratic identities", n)
    # Actual finite traffic for the zero-error illustration.
    q, m, T, r = 5, 16, 3, 1
    D = comb(m+2, 2)
    zeta = F(1, 1 << 16)
    s = ceil(log2((log(3)+(D+m)*log(q)+1)/(2*float(zeta)**2)))
    uploads = (s + T*m*3, s + T*(m+1)*3)
    downloads = (T*(m+1)*3, T*3)
    assert q**(m*r-T) >= 2**28
    print("illustration", "D", D, "s", s, "uploads", uploads,
          "downloads", downloads, "total", sum(uploads+downloads),
          "pair TV bound", q**((T-m*r)/2)+2*float(zeta))


if __name__ == "__main__":
    check_count()
    view_check()
    decode_check()
    adaptive()
