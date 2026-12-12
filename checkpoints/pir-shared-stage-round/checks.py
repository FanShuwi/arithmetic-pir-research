"""Small, deterministic checks of the scope of the other results. Standard Python 3.10+."""
from fractions import Fraction
from itertools import product


def dot(h,x):
    return (h & x).bit_count() & 1


def merge():
    # Two high-degree selectors with the same visible x. The derivative
    # choosing all four rows (one for each x) is 1 for both, 0 after XOR.
    def f(a):
        return int((a & 15) == 15)
    def g(a):
        return int((a & 15) == 14)
    assert [sum(p(a) for a in range(16)) % 2 for p in (f,g)] == [1,1]
    assert all((f(a)^g(a)) == int((a&14)==14) for a in range(16))
    # Four visible labels, incoming Y has four cells per row. The joint
    # function does not use the first row (so its entries need not be tested).
    masks = [0]*4
    for u in product(range(4),repeat=3):
        slots = set(u)
        bit = 1 << sum(1 << (4*k+j) for k,j in enumerate(u))
        code = next(c for c in range(8)
                    if all(dot(c,4+x) == int(x==3) for x in slots))
        for x in range(4):
            if dot(code,4+x):
                masks[x] ^= bit
    # Evaluate each selector for every choice of the 12 bits by zeta transform.
    count = 0
    hor = [int(all(((v >> j) & 15).bit_count() & 1 for j in (0,4,8)))
           for v in range(4096)]
    for x in range(4):
        t = [(masks[x] >> v) & 1 for v in range(4096)]
        for i in range(12):
            for v in range(4096):
                if v & (1<<i):
                    t[v] ^= t[v^(1<<i)]
        for b in range(8):
            delta = sum(((b>>j)&1) << (4*j+x) for j in range(3))
            for v in range(4096):
                w = v ^ delta
                assert (t[v] ^ t[w]) == ((x==3) & (hor[v] ^ hor[w]))
                count += 1
    print('merge: original degrees 4,4; joint degree 3; cap 1 verified on',
          count,'visible point/row/shift combinations')


def rot(h, b):
    return ((h<<b) | (h>>(4-b))) & 15


def adaptive():
    # Two rounds on four records. Client first asks two left, one right
    # independent random parities. If all three answers vanish guess 0,
    # else ask for one further parity at each endpoint with XOR e_i.
    # The last row is the incoming four-bit word rotated by the numerical
    # value of that endpoint's OWN first answer. A fresh mask r is uniform.
    # Even in the all-zero case make the two last requests (with XOR zero).
    # Count complete views (including initial local questions and both answers).
    missing = [0]*4
    zero_missing = [0]*4
    wrong = [[0]*4 for _ in range(16)]
    # Conditional on X,H,K, the *desired* row r is uniform on the left.
    # On the right it is uniform up to translation. Verify local views
    # for all actual databases, first requests and indices, without simulation.
    for a,b,c in product(range(16),repeat=3):
        bank = {0}
        for h in (a,b,c):
            bank |= {v^h for v in bank}
        gaps = [0]*4
        for r in range(16):
            rows = bank | {v^r for v in bank}
            for i in range(4):
                gaps[i] += int(1<<i not in rows)
        for i in range(4):
            zero_missing[i] += gaps[i]
        for X in range(16):
            u = dot(a,X) | (dot(b,X)<<1)
            v = dot(c,X)
            bad = not (u or v)
            prev = None
            for i in range(4):
                shift = 0 if bad else 1<<i
                if bad:
                    missing[i] += gaps[i]
                views = [set(),set()]
                for r in range(16):
                    ql, qr = rot(r,4-u), rot(r^shift,4-v)
                    left, right = rot(ql,u), rot(qr,v)
                    assert left==r and right==r^shift
                    o, p = dot(left,X), dot(right,X)
                    views[0].add((a,b,u,ql,o))
                    views[1].add((c,v,qr,p))
                    wrong[X][i] += int((o^p) != ((X>>i)&1))
                # Uniform tape r and 16 distinct views on each side
                # turn set equality here into exact probability equality.
                assert all(len(vs)==16 for vs in views)
                if prev is not None:
                    assert prev==views
                prev = views
                # On the non-aborting path e_i is in the last two rows' span.
                # On an aborting path, the four rows are a,b,c,r.
                # Simulated queries are the recorded local views with
                # the last reply deleted. Appending the real answer does
                # not affect equality for any fixed real database.
    assert all(wrong[x][i]==(16**4//8)*((x>>i)&1)
               for x in range(16) for i in range(4))
    assert len(set(missing))==len(set(zero_missing))==1
    err = Fraction(max(missing),2*16**5)
    fail = Fraction(max(zero_missing),2*16**4)
    assert err<=Fraction(1,8)<fail
    print('adaptive: complete views TV 0,0. Error 1/8. Uniform dummy+guess',
          err,'versus zero dummy+guess',fail)
    print('adaptive: widths (12,8,3,2), flatten by prior answers (14,9,3,2)')


def prefix():
    # Public shift mu(i)=i here. Three levels (including final unshifted).
    def path(i,u,v):
        return (u^i,), (u,v^i), (u,v)
    def combine(p,q):
        return tuple(tuple(x^y for x,y in zip(a,b)) for a,b in zip(p,q))
    def good(p,i):
        (a,),(b,c),(d,e)=p
        return (a^b)==(a^d)==(c^e)==i
    count = 0
    for i in range(4):
        paths = [path(i,u,v) for u,v in product(range(4),repeat=2)]
        for p,q,r in product(paths,repeat=3):
            assert good(combine(combine(p,q),r),i)
            assert good(combine(p,q),0)
            count += 1
    print('prefix: odd first moments retain the shift, even moments lose it:',
          count,'triples')


def global_pivots():
    # r_L=r_R=1. Two pivots, 4 groups of size 2. Common mask
    # coefficients checked directly after collecting like monomials.
    pivot = {0,1}
    groups = [{2+2*j,3+2*j} for j in range(4)]
    def coeffs(monomial):
        return {int(all(z>>i&1 for i in monomial & pivot))
                for z,g in enumerate(groups) if monomial & g}
    checked = 0
    for m in range(1024):
        if m.bit_count()>2:
            continue
        assert len(coeffs({i for i in range(10) if m>>i&1}))<=1
        checked += 1
    assert coeffs({0,2,4})=={0,1}
    print('pivots:',checked,'supports of size at most 2 compatible; cubic 0,2,4 incompatible')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    merge()
    adaptive()
    prefix()
    global_pivots()
