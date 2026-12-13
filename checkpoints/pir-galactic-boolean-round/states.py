"""A stationary update and an interleaved likelihood calculation. Python 3.10+."""
from itertools import combinations, permutations, product
from collections import defaultdict
from fractions import Fraction as F
from math import log2, log, sqrt, exp


def parity(x):
    return x.bit_count() & 1


def check_stationary(n):
    d = 1 << n
    Q = set(range(d)) - {0, d-1}
    pairs = 0
    for j in range(n):
        h = 1 << j
        t = {q: q ^ h if q ^ h in Q else q ^ (d-1) for q in Q}
        assert set(t.values()) == Q
        for q, r in t.items():
            assert t[r] == q
            for x in range(d):
                a, b = parity(x & q), parity(x & r)
                prediction = a if q == h else b if r == h else a ^ b
                assert prediction == bool(x & h)
                pairs += 1
    # Sign Gram entries at the uniform law, without 1/M.
    for diff in range(1, d):
        c = sum((-1)**parity(diff & q) for q in Q)
        assert c == (-2 if not parity(diff) else 0)
    # Two positive circuits: even and odd weight words.
    assert all(sum((-1)**parity(q & x) for x in range(d) if parity(x) == z) == 0
               for z in (0, 1) for q in Q)
    print("N", n, "common addresses", len(Q), "exact steps", pairs,
          "Gram components 2, rank", len(Q))


def possible_by_cells(code, m):
    # Code is an ordered tuple mapping three-bit messages to m-bit words.
    # Each target and positive state (q,s) must have a common successor.
    # For all messages having this state, a bit at the successor decides
    # the target bit. The necessary test allows any randomized transition.
    for j in range(3):
        for q, s in product(range(m), (0, 1)):
            select = [x for x, w in enumerate(code) if (w >> q) & 1 == s]
            good = []
            for r in range(m):
                allowed = [set(), set()]
                for x in select:
                    allowed[(code[x] >> r) & 1].add((x >> j) & 1)
                if all(len(group) <= 1 for group in allowed):
                    good.append(r)
            if not good:
                return False
            # Saturation: if two messages have opposite target bit and
            # distance m/2, their agreement must flip under ANY real step.
            for x in select:
                for y in range(8):
                    diff = code[x] ^ code[y]
                    if ((x ^ y) >> j) & 1 and 2*diff.bit_count() == m:
                        good = [r for r in good if ((diff >> q) ^ (diff >> r)) & 1]
                        if not good:
                            return False
    return True


def small_uniform(m):
    # Translate every column so the word at 000 is zero. Update rules
    # can absorb the known sign at either address, preserving feasibility.
    others = [x for x in range(1, 1 << m) if 2*x.bit_count() >= m]
    unordered = total = surviving = 0
    for c in combinations(others, 7):
        if any(2*(x ^ y).bit_count() < m for x, y in combinations(c, 2)):
            continue
        unordered += 1
        for seq in permutations(c):
            total += 1
            surviving += possible_by_cells((0,)+seq, m)
    assert not surviving
    print("N 3 uniform M", m, "normalized codes", unordered,
          "assignments", total, "surviving necessary conditions", surviving)


def masks(n, i, leak, noisy):
    for q in range(1 << n):
        for a, d, b, z in product(range(2), repeat=4):
            # Client sends q to A. A replies a.
            # Client picks independent t and h and asks B (q+e_i,d=a+t).
            # B replies b. Client sends z=b+t+h back to A, which echoes z+a.
            t = d ^ a
            h = z ^ b ^ t
            a_record = (q, a, z, z ^ a)
            b_record = (q ^ (1 << i), d, b)
            chance = F(1, (1 << n)*2) * (F(3 if h else 5, 8) if leak else F(1, 2))
            yield a_record, b_record, chance, (-1)**(b ^ t)


def prob_a(A, x, noisy):
    q, a, z, last = A
    error = a ^ parity(x & q)
    if not noisy:
        return int(not error)
    # May use a very different private coin law at different words.
    return F(1 if error else 7, 8) if parity(x) else F(1 if error else 3, 4)


def prob_b(B, x):
    r, d, b = B
    return int(b == (d ^ parity(x & r)))


def dialogue(n, leak, noisy, advice):
    den = (1 << n)*n
    joint, pa, pb = (defaultdict(F) for _ in range(3))
    mu, nu, pra, prb, prior = (defaultdict(F) for _ in range(5))
    details = {}
    for i in range(n):
        for x in range(1 << n):
            z = x & advice
            for a, b, r, sign in masks(n, i, leak, noisy):
                ta, tb = prob_a(a, x, noisy), prob_b(b, x)
                p = r*ta*tb
                if not p:
                    continue
                joint[x, i, a, b] += p
                pa[x, i, a] += p
                pb[x, i, b] += p
                mu[x, a] += p/n
                nu[x, b] += p/n
                prior[i, z, a, b] += p
                pra[i, z, a] += p
                prb[i, z, b] += p
                details[x, i, a, b] = r, ta, tb, sign*(-1)**((x >> i) & 1)
    assert sum(joint.values()) == den
    tv = sum(max(F(0), p-mu[x, a]) for (x, i, a), p in pa.items())/den
    tv += sum(max(F(0), p-nu[x, b]) for (x, i, b), p in pb.items())/den
    err = sum((p for key, p in joint.items() if details[key][-1] < 0), F(0))/den
    scales = (F(1, 4), F(1), F(3), F(16))
    score = [F(0)]*len(scales)
    cut = score[:]
    likelihood = defaultdict(F)
    for key, p in joint.items():
        x, i, a, b = key
        z = x & advice
        r, ta, tb, signed = details[key]
        assert r*ta*tb == p
        k2 = prior[i, z, a, b]**2/(pra[i, z, a]*prb[i, z, b])
        ratio = p*p/(pa[x, i, a]*pb[x, i, b]*k2)
        likelihood[ratio] += p/den
        for j, D in enumerate(scales):
            cut[j] += p*min(1, D/ratio)/den
            L2 = D*k2*mu[x, a]*nu[x, b]
            # Characteristic-function argument split into three factors.
            arg = log(float(r/sqrt(D*k2))) + log(float(ta/sqrt(mu[x, a])))
            arg += log(float(tb/sqrt(nu[x, b])))
            clipped = p*min(1, L2/(p*p))
            assert abs(sqrt(L2)*exp(-abs(arg))-float(clipped)) < 1e-12
            score[j] += signed*clipped/den
    assert sum(likelihood.values()) == 1
    assert all(v <= s+2*err+tv for v, s in zip(cut, score))
    info = sum(float(p)*log2(float(w)) for w, p in likelihood.items())
    assert -1e-8 <= info <= 3+1e-8
    if not noisy and not leak and not advice:
        assert likelihood == {F(2): F(2, 1 << n), F(4): 1-F(2, 1 << n)}
    print("interactive", int(leak), int(noisy), advice, "paths", len(joint),
          "TV", tv, "err", err, "ratios", len(likelihood),
          "I %.7f" % info, "D=1 cut", cut[1], "signed", score[1])


if __name__ == '__main__':
    for n in range(2, 9):
        check_stationary(n)
    for m in (4, 5):
        small_uniform(m)
    for flags in ((0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 1, 1)):
        dialogue(3, *flags)
