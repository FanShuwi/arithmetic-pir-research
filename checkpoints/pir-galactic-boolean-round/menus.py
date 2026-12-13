"""Two local evaluation menus. All checks are finite-field or integer checks."""
from itertools import product, combinations
from math import comb
from random import Random
from cartesian import insert, cap


def span(values, p):
    basis = ()
    for v in values:
        basis = insert(basis, v, p)
    return basis


def indicators(m, h):
    return [x for x in range(1 << m) if x.bit_count() <= h]


def product_test(p, m, d, split, h, width):
    # For every pair of small menus and every target already in their joint span.
    points = list(product(range(p), repeat=m))

    def vector(x, g):
        out = [1]
        for a in x:
            out += [t*a % p for t in out]
        return tuple(out[j] for j in indicators(len(x), g))

    allv = [vector(x, d) for x in points]
    lv = [vector(x[:split], h) for x in points]
    rv = [vector(x[split:], d-h) for x in points]
    sets = []
    for indices in combinations(range(len(points)), width):
        def closure(v):
            B = span([v[i] for i in indices], p)
            return set(j for j, z in enumerate(v) if insert(B, z, p) == B)
        A, B = closure(lv), closure(rv)
        assert len(A) <= cap((p,)*split, h, width) * p**(m-split)
        assert len(B) <= cap((p,)*(m-split), d-h, width) * p**split
        sets.append((indices, A, B))
    hits, indirect = 0, 0
    for li, LA, _ in sets:
        for ri, _, RB in sets:
            base = span([allv[i] for i in li+ri], p)
            for j, v in enumerate(allv):
                if insert(base, v, p) == base:
                    assert j in LA or j in RB
                    hits += 1
                    indirect += int(j not in li+ri)
    print("product test", (p,m,d,split,h,width), "events", len(sets)**2*len(points),
          "in joint span", hits, "indirect", indirect)


def mul(x, y):
    a = (x if y & 1 else 0) ^ (x << 1 if y & 2 else 0)
    return a ^ (7 if a & 4 else 0)


def v4(x, d):
    out = [1]
    for a in x:
        out += [mul(t, a) for t in out]
    return [out[j] for j in indicators(len(x), d)]


def add(u, z, v):
    return tuple(x ^ mul(z,y) for x,y in zip(u,v))


def evaluate(a, x):
    z = 0
    for v in reversed(a):
        z = mul(z, x) ^ v
    return z


def interp(h):
    # Find weights reconstructing the value at 2 from the two Hasse jets.
    d = 2*h+1
    cols = [tuple(int(i >= k and not (k & ~i) and (v or i == k))
                  for i in range(d+1)) for v in range(2) for k in range(h+1)]
    E = [[cols[i][j] for i in range(d+1)] + [evaluate([0]*j+[1], 2)]
         for j in range(d+1)]
    for i in range(d+1):
        p = next(j for j in range(i,d+1) if E[j][i])
        E[i], E[p] = E[p], E[i]
        assert E[i][i] == 1
        for j in range(d+1):
            if j != i and E[j][i]:
                E[j] = list(add(E[j], 1, E[i]))
    return [row[-1] for row in E]


def jets(a, direction, d):
    # Compute the contracted derivatives using ONLY the paid point evaluations.
    h, m = d//2, len(a)
    supports = indicators(m,h)
    table = {s:v4([z ^ ((s >> j) & 1) for j,z in enumerate(a)],d) for s in supports}
    for j in range(m):
        for s in supports:
            if s >> j & 1:
                table[s] = add(table[s], 1, table[s ^ (1 << j)])
    out = [[0]*len(table[0]) for _ in range(h+1)]
    for s, w in zip(supports, v4(direction,h)):
        out[s.bit_count()] = add(out[s.bit_count()], w, table[s])
    return out


def protocol(m, h, trials):
    d = 2*h+1
    assert m >= d
    coef = interp(h)
    rng = Random(3541)
    cnt = 0
    if trials is None:
        pairs = product(product(range(4), repeat=m), repeat=2)
    else:
        pairs = [(rng.choices(range(4), k=m), rng.choices(range(4),k=m))
                 for _ in range(trials)]
    for y, a in pairs:
        # p(2)=y, p(0)=a, p(1)=b, p(t)=a+t*v. 1/2=3 in GF(4).
        v = add([0]*m, 3, add(a, 1, y))
        b = add(a, 1, v)
        target = v4(y,d)
        acc = [0]*len(target)
        for c,z in zip(coef, jets(a,v,d)+jets(b,v,d)):
            acc = add(acc,c,z)
        assert list(acc) == target
        cnt += 1
    width = len(indicators(m,h))
    print("GF4 (m,h)", (m,h), "jet weights", coef, "pairs", cnt,
          "unit polys", cnt*len(target), "four lengths", (2*m,2*m,2*width,2*width))


def adaptive():
    # A partially randomized path. Compare all conditional fibers, including B's
    # private evaluation history, and the target bit without a fixed success set.
    m,d = 3,2
    pts = list(product(range(2), repeat=m))
    v = [sum(z << j for j,z in enumerate(v4(p,d))) for p in pts]
    answers = lambda P,i:(P & v[i]).bit_count() & 1
    forced = uniform = 0
    for i in range(len(pts)):
        for u in range(len(pts)):
            paths = {}
            for P in range(1 << len(indicators(m,d))):
                pl = u
                a = answers(P,pl)
                pr = (i ^ u) ^ (7*a)
                b = answers(P,pr)
                # Internal choice at B and nonlinear coarsening of the pair.
                rr = pr ^ (1 << b)
                c = answers(P,rr)
                msg = b | c
                pp = pl ^ (2 << msg)
                e = answers(P,pp)
                key = (pl,pr,rr,pp,a,b,c,msg,e)
                paths.setdefault(key,[0,0])[answers(P,i)] += 1
            for k, (z,o) in paths.items():
                S = {0}
                for j in k[:4]:
                    S |= {x ^ v[j] for x in S}
                if v[i] in S:
                    assert z*o == 0
                    forced += z+o
                else:
                    assert z == o
                    uniform += z+o
    print("adaptive replay at fixed tapes, determined", forced, "balanced", uniform)
    assert forced and uniform


def basis_bounds():
    # Check the explicit sufficient inequality for a good basis, in base 4.
    for m,h in [(2**16,1), (2**25,2), (2**35,3)]:
        delta = 0.5
        D = sum(comb(m,i) for i in range(2*h+2))
        W = sum(comb(m,i) for i in range(h+1))
        s = int(delta*m/(16*h))
        L, t = W//2, s//2
        assert L < sum(comb(m-s-t,i) for i in range(h+1))
        assert 2*W < sum(comb(s-t,i) for i in range(h+2))
        K = (16*m*W + t-1)//t
        assert K <= D and t >= 2*(2*h+1)
        # D^K * 4^(-t*K/2) * 4^(2*m*W) < 1. No logarithmic rounding.
        assert K*D.bit_length()+4*m*W < K*t
        print("existence check", (m,h), "small cap", L, "other cap", 2*W,
              "each projection <", K, "of", D)


if __name__ == "__main__":
    product_test(2,4,2,2,1,2)
    product_test(3,2,2,1,1,2)
    protocol(3,1,None)
    protocol(6,2,300)
    adaptive()
    basis_bounds()
