"""Exact finite checks accompanying THRESHOLDS.md. Standard Python 3."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product, combinations


def cube(n):
    return list(product(range(2), repeat=n))


def cell(p, x):
    first = sum(x) % p
    second = sum((j + 1 + (first * (j + 1)) ** 2) * (x[2*j] + x[2*j+1])
                 for j in range(4)) % p
    return first, second


def answer(p, x):
    a, b = cell(p, x)
    y = x[a:] + x[:a]
    z = x[b+2:] + x[:b+2]
    return (a, b, 2 * sum(y[:5]) >= 5 + b - a,
            sum((j+1) * z[2*j] * (1 - y[2*j+1]) for j in range(4)) >= 3 + a)


def replace(x, j, y):
    return x[:2*j] + y + x[2*j+2:]


def check_switches(p):
    # First experiment. Resample only one physical block in its actual leaf.
    pairs = Counter()
    mode_err = Q(0)
    for x in cube(8):
        c = cell(p, x)
        for j in range(4):
            choices = [replace(x, j, b) for b in cube(2)
                       if cell(p, replace(x, j, b)) == c]
            obs = Counter(answer(p, w) for w in choices)
            mode_err += (1 - Q(max(obs.values()), len(choices))) / (256*4)
            for w in choices:
                pairs[j, x, w] += Q(1, 256*4*len(choices))
    # Second experiment. A product under each leaf's own blockwise contributions.
    # Enumerate the whole switch cube inside each product and compare *joint* laws.
    groups = defaultdict(list)
    for x in cube(8):
        groups[cell(p, x), tuple(sum(x[2*j:2*j+2]) % p for j in range(4))].append(x)
    switches = Counter()
    for (c, _), support in groups.items():
        mass = Q(1, 256 * len(support) * 16 * 4)
        for x, w in product(support, repeat=2):
            mixed = {}
            for u in cube(4):
                mixed[u] = tuple(t for j, bit in enumerate(u)
                                 for t in (x, w)[bit][2*j:2*j+2])
                assert cell(p, mixed[u]) == c
            for u in mixed:
                for j in range(4):
                    v = u[:j] + (1-u[j],) + u[j+1:]
                    switches[j, mixed[u], mixed[v]] += mass
    assert switches == pairs and sum(pairs.values()) == 1
    err = sum(mass for (_, x, w), mass in pairs.items() if answer(p,x) != answer(p,w))
    assert 0 < mode_err <= err
    print('p =',p,'product classes',len(groups),'ordered triples',len(pairs),
          'mode error',mode_err,'collision disagreement',err)


def witness():
    # Over F3, learning a binary coordinate does not imply that its unit row
    # belongs to the measurement span. A common multiplier can isolate it.
    assert [x for x in cube(2) if (x[0]+x[1]) % 3 == 0] == [(0,0)]
    assert (1,0) not in [(i,i) for i in range(3)]
    fail = 0
    for mat in product(list(product(range(3), repeat=2)), repeat=4):
        fail += not any((a*d-b*c) % 3 for (a,b),(c,d) in combinations(mat,2))
    assert fail == 1 + 4 * (3**4-1)
    assert Q(fail,3**8) < Q(1,9)
    print('p = 3, 4 by 2 multipliers, rank failure',Q(fail,3**8))
    for p in (3,5,7):
        cells = []
        for y in cube(p-1):
            c = [x for x in cube(p-1)
                 if sum(a + (1-2*a)*b for a,b in zip(y,x)) % p == 0]
            assert c == [y]
            cells.append(c)
        assert len(cells) > p
        print('p =', p, 'one-equation cells',len(cells))


def limitations():
    # Exact counts on the weight distribution for a majority on 9 bits.
    # Any two parity rows specify one of these four-point dual spans or less.
    # Parseval computes the best squared bias. Check also directly on the best pair.
    maj = [1 if x.bit_count() >= 5 else -1 for x in range(512)]
    coef = [sum((-1)**((x & a).bit_count()) * v for x,v in enumerate(maj))
            for a in range(512)]
    w, a, b = max((coef[a]**2 + coef[b]**2 + coef[a^b]**2, a, b)
                  for a,b in combinations(range(1,512),2))
    votes = Counter()
    for x,v in enumerate(maj):
        votes[(x & a).bit_count()%2,(x & b).bit_count()%2] += v
    assert sum(z*z for z in votes.values())*4 == w
    print('majority on 9 bits, two parity rows, max mean squared bias',Q(w,512**2))
    # q singleton switches. Binary search the q+1 possible weights, then output parity.
    q = 2**22
    d = q.bit_length()
    assert 2**(d-1) < q+1 <= 2**d
    assert 8*d*2 < 2**11
    print('adaptive threshold path length',d,'would predict',Q(8*d,2**11),
          'but a fair singleton resample flips parity with probability 1/2')


if __name__ == '__main__':
    for field in [2,3]:
        check_switches(field)
    witness()
    limitations()
