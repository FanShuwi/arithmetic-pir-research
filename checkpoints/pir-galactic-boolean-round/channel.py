"""Finite checks of CHANNEL and COLLIDE. Standard library, Python 3.10+."""
from fractions import Fraction as F
from itertools import product
from math import exp, prod, sqrt, pi, sin, asin, isclose

N = 4
words = list(product((-1, 1), repeat=N))
Z = len(words)


def distribution(weights):
    return [F(w, sum(weights)) for w in weights]


def means(P):
    out = []
    for y in words:
        row = []
        for t in range(N):
            law = [(q, z[t]) for z, q in zip(words, P) if z[:t] == y[:t]]
            den = sum(q for q, _ in law)
            row.append(sum(q * b for q, b in law) / den if den else F(0))
        out.append(row)
    return out


def tilt(P, mu, x, tau):
    return [p * prod(1 + tau * xt * (yt - u) for xt, yt, u in zip(x, y, row))
            for p, y, row in zip(P, words, mu)]


def check_channel():
    laws = [distribution(v) for v in
            ([1]*Z, [0, 1, 8, 13]*4, [3, 0, 0, 5, 2, 1, 2, 0]*2,
             [(5*i*i+1) % 11 for i in range(Z)], [0]*15+[1])]
    centers = [means(p) for p in laws]
    count = 0
    for P, mu in zip(laws, centers):
        for tau in map(F, ('-1/2', '-1/32', '0', '1/32', '1/2')):
            qs = [tilt(P, mu, x, tau) for x in words]
            assert all(min(q) >= 0 and sum(q) == 1 for q in qs)
            assert [sum(q[i] for q in qs)/Z for i in range(Z)] == P
            count += Z
        assert sum(sqrt(p/Z)*exp(sum(u*u for u in row)/8)
                   for p, row in zip(P, mu)) <= 1+1e-12
    print("exact conditional probabilities:", count)
    for order, gamma in (([1, 2], [F(1, 2)]*2),
                         ([0, 1, 3], [F(1, 2), F(1, 3), F(1, 6)]),
                         ([0, 1, 2, 3], [F(1, 4)]*4)):
        k = len(order)
        assert sum(gamma) == 1
        gs = list(map(float, gamma))
        P = [laws[a] for a in order]
        mu = [centers[a] for a in order]
        v = [prod(float(p)**g for p, g in zip(ps, gs)) for ps in zip(*P)]
        overlap = slope = 0.
        slopes = []
        for n, y in enumerate(words):
            bar = [sum(g*m[n][i] for g, m in zip(gamma, mu)) for i in range(N)]
            var = sum(g*(m[n][i]-bar[i])**2 for g, m in zip(gamma, mu)
                      for i in range(N))
            overlap += v[n]*exp(float(var)/4)
            # A word-dependent bounded score, common to both methods.
            D = [y[i] * (-1 if (n+5*i) % 11 == 0 else 1) for i in range(N)]
            slopes.append(D)
            # Average the derivative before collapsing the X coordinates.
            for i in range(N):
                direct = sum(x[i]*sum(x[t]*(y[t]-bar[t]) for t in range(N))
                             for x in words) / Z
                assert direct == y[i]-bar[i]
                slope += float(direct)*v[n]*D[i]/N
        assert overlap <= 1+1e-12

        def score(tau):
            total = 0
            for x in words:
                qs = [tilt(list(map(float, p)), [list(map(float, r)) for r in m],
                           x, tau) for p, m in zip(P, mu)]
                for ps, D in zip(zip(*qs), slopes):
                    total += prod(p**g for p, g in zip(ps, gs))*sum(
                        a*b for a, b in zip(x, D))
            return total/(N*Z)
        for tau in (1/32, 1j/16, (3+4j)/80):
            val = score(tau)
            assert abs(val) <= 1+1e-12 and abs(val+score(-tau)) < 1e-12
        assert abs(score(1e-6)/1e-6-slope) < 1e-8
        print("roles", k, "weighted path sum %.8f slope %.8f" % (overlap, slope))


def bucket(p):
    assert 0 < p <= 1
    j = 0
    while p*2**(j+1) <= 1:
        j += 1
    return j


def check_collisions():
    laws = [distribution(w) for w in product(range(3), repeat=4) if any(w)]
    checks = 0
    for p, q in product(laws, repeat=2):
        for off in range(-3, 4):
            left, right = (p, q) if off >= 0 else (q, p)
            d = abs(off)
            f = g = C = signed = target = 0.
            for i, (s, t) in enumerate(zip(left, right)):
                z = (-1)**i
                if s*t and bucket(t)-bucket(s) == d:
                    target += z*sqrt(s*t)
                for l in range(4):
                    a = sqrt(2**l*s)/2 if s and bucket(s)==l else 0.
                    b = sqrt(2**(l+d)*t)/2**(d+1) if t and bucket(t)==l+d else 0.
                    f += 2**(-l)*a
                    g += 2**(-l)*b
                    C += 2**(-l)*a*b
                    signed += z*2**(-l)*a*b
            assert max(f, g, C) <= 1+1e-12
            hyperplane = 2*asin(sin(C/2))/pi
            multiplier = (2-pi*hyperplane)/(2+pi)
            got = signed/(2-C)*multiplier
            assert isclose(got, target/(4*2**(d/2)*(2+pi)), abs_tol=1e-13)
            checks += 1
    print("signed profile comparisons:", checks)
    # First pair: identical uniform two-point laws. Second: share one point.
    # Both offsets zero. The first pair contributes with negative sign.
    pairs = [(F(-8, 25), F(1, 4)), (F(17, 25), F(1, 8))]
    ideal = sum(w*c for w, c in pairs)
    raw = sum(w*c/(2-c) for w, c in pairs)
    corrected = sum(w*c/(2-c)*(2-c) for w, c in pairs)
    assert raw < 0 < ideal == corrected
    print("before denominator", ideal, "uncorrected", raw,
          "corrected times (2+pi)", corrected)


if __name__ == "__main__":
    check_channel()
    check_collisions()
