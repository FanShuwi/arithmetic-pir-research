"""Separate-slot identities. Pure Python, independent finite elimination and PIR."""
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from random import Random


def xor(it):
    r = 0
    for x in it:
        r ^= x
    return r


def bits(w):
    return tuple(i for i in range(w.bit_length()) if w >> i & 1)


def certificate(cols, goal):
    pivots = {}
    answer = 0
    labels = []
    for label, col in cols:
        sol = 1 << len(labels)
        labels.append(label)
        while col:
            p = col.bit_length()-1
            if p not in pivots:
                pivots[p] = col, sol
                break
            a, b = pivots[p]
            col ^= a
            sol ^= b
        while goal and goal.bit_length()-1 in pivots:
            a, b = pivots[goal.bit_length()-1]
            goal ^= a
            answer ^= b
        if not goal:
            sol = answer
            print('rank columns terms', len(pivots), len(labels), sol.bit_count())
            return [labels[i] for i in bits(sol)]
    raise AssertionError('unreachable')


def ternary(k):
    m = 2*k+1
    tests = [(I, t) for I in combinations(range(m), k) for t in product(range(3), repeat=k)]
    lut = {test: 1 << i for i, test in enumerate(tests)}
    subsets = list(combinations(range(m), k))
    def cols():
        for s in product(range(3), repeat=m):
            if max(map(s.count, range(3))) <= k:
                yield s, sum(lut[I, tuple(s[j] for j in I)] for I in subsets)
    words = certificate(cols(), (1 << len(tests))-1)
    for d in range(k+1):
        for I in combinations(range(m), d):
            parity = set()
            for s in words:
                parity ^= {tuple(s[j] for j in I)}
            assert len(parity) == 3**d
    terms = set()
    for s in words:
        for w in product(*[(i,) if i else (0, 1, 2) for i in s]):
            terms ^= {w}
    return terms


def seven():
    # Request seven slots, three bits per center, distance from center <= 3.
    rows = {}
    def cols():
        for d in range(4, 8):
            for S in combinations(range(7), d):
                for w in product((1, 2, 3), repeat=d):
                    if len(set(w)) < 3:
                        continue
                    label = tuple(w[S.index(i)] if i in S else 0 for i in range(7))
                    col = 1
                    for l in range(1, 4):
                        for J in combinations(range(d), l):
                            kept = tuple((S[i], w[i]) for i in J)
                            rem = tuple(sorted(set(w[i] for i in range(d) if i not in J)))
                            col ^= 1 << rows.setdefault((kept, rem), len(rows)+1)
                    yield label, col
    return set(certificate(cols(), 1))


@cache
def edges(j):
    m = 2*j+1
    vertices = {x for x in range(1 << m) if x.bit_count() in (j, j+1)}
    root = (1 << j)-1
    par = {root: None}
    order = [root]
    for v in order:
        for i in range(m):
            w = v ^ (1 << i)
            if w in vertices and w not in par:
                par[w] = v
                order.append(w)
    assert len(par) == len(vertices)
    def maj(x, t):
        return (x & ((1 << (2*t+1))-1)).bit_count() > t
    need = {x for x in range(1 << m) if maj(x,j) != maj(x,j-1)}
    used = []
    for x in reversed(order[1:]):
        if x in need:
            y = par[x]
            need ^= {x, y}
            a, b = x & y, ((1 << m)-1) ^ (x | y)
            assert a.bit_count() == b.bit_count() == j
            used.append((a, b))
    assert not need
    return used


@cache
def slot(D, k):
    if not k:
        return {tuple(range(1, D+1))}
    if D == 2:
        return ternary(k)
    m = D+2*k-1
    out = set()
    for j in range(k+1):
        for a, b in (edges(j) if j else [(1, 0)]):
            free = bits(((1 << m)-1) ^ (a | b))
            for w in slot(D-1, k-j):
                assert len(w) <= len(free)
                z = [int(a >> i & 1) for i in range(m)]
                for i, v in zip(free, w):
                    if v:
                        z[i] = v+1
                for mask in range(1 << b.bit_count()):
                    for l, i in enumerate(bits(b)):
                        z[i] = mask >> l & 1
                    out ^= {tuple(z)}
    return out


def check(D, k, terms):
    m = len(next(iter(terms)))
    assert all(len(w) == m and min(w) >= 0 and max(w) <= D for w in terms)
    for center in range(1 << D):
        small = set()
        for w in terms:
            req = [i for i, v in enumerate(w) if v and not center >> (v-1) & 1]
            free = [i for i, v in enumerate(w) if v and center >> (v-1) & 1]
            for l in range(k+1-len(req)):
                for S in combinations(free, l):
                    J = tuple(sorted(req + list(S)))
                    small ^= {tuple((i, w[i]) for i in J)}
        assert small == ({()} if center == (1 << D)-1 else set())
    # Distinct row exponents reconstruct the slots exactly, no carries.
    degree = max(sum(1 << i for i, v in enumerate(w) if v) for w in terms)
    digest = sha256(bytes(v for w in sorted(terms) for v in w)).hexdigest()
    print('D k m terms degree digest', D, k, m, len(terms), degree, digest, flush=True)


if __name__ == "__main__":
    for params in [(2,1), (2,2), (2,3), (2,4), (3,1), (3,2), (4,2), (4,3), (5,1)]:
        check(*params, slot(*params))
    check(3, 3, seven())

# One bit lane for each of the 256 multilinear database basis functions.
def mul(a,b,d):
    c = 0
    while b:
        if b & 1:
            c ^= a
        b >>= 1
        a <<= 1
        if a >> d:
            a ^= (1 << d) | 3
    return c


def mult(row,d):
    v = 1
    for x in row:
        v = mul(v,x,d)
    return v


def pack(v, inds):
    return sum(((v >> i) & 1) << j for j, i in enumerate(inds))


def right_value(a,b,D,P,Q):
    # Q is the entire list of columns, P contains just the genuine row indices.
    q = len(Q)
    if q <= 2:
        return 0
    if q >= 7:
        return int(all(a >> i & 1 for i in P) and all(b >> j & 1 for j in Q))
    rows = tuple(i for i in range(8) if i not in Q)
    u = [a >> i & 1 if i in P else 1 for i in rows]
    mat = [D[i] if i in P else b for i in rows]
    if q == 3:
        z = pack(b,Q)
        # sum z^2 P(z) extracts degree 5 over F8.
        return mult([z,z]+[pack(x,Q) for x in mat],3) & 1
    if q == 6:
        # Transposed edge: sum (P(z)+z P'(z)) extracts degree 6 over F4.
        z = u[0] | (u[1] << 1)
        c = [(mat[i] ^ u[i]*b) for i in range(2)]
        C = [(c[0] >> j & 1) | ((c[1] >> j & 1) << 1) for j in Q]
        val = mult(C,2)
        for i,j in enumerate(Q):
            if b >> j & 1:
                val ^= mult(C[:i]+[z]+C[i+1:],2)
        return (val & 1) ^ int(all(u) and all(b >> j & 1 for j in Q))
    if not u[0]:
        return 0
    return xor(int(all((mat[w[i]] if w[i] else b) >> j & 1 for i,j in enumerate(Q)))
               for w in slot(len(rows)-1, q-3))


def mobius(v):
    v = list(v)
    for j in range(8):
        for m in range(256):
            if m >> j & 1:
                v[m] ^= v[m ^ (1 << j)]
    return v


def db(x):
    return sum(1 << j for j in range(256) if j & x == j)


def flip(a,b,C):
    return tuple((row ^ ((a >> i & 1)*b)) & ~(1 << i) for i,row in enumerate(C))


def pir():
    desc = [(bits(P),bits(Q),1 << (P | Q)) for Q in range(256) if Q.bit_count()>=3
            for P in range(256) if not P & Q]
    def G(a,b,D):
        return xor(tag for P,Q,tag in desc if right_value(a,b,D,P,Q))
    def send_left(a,C):
        v = mobius(db(a^b) ^ G(a,b,flip(a,b,C)) for b in range(256))
        assert not any(v[m] for m in range(256) if m.bit_count() > 2)
        return [(m,v[m]) for m in range(256) if m.bit_count() <= 2]
    def send_right(b,D,check_all):
        z = G(0,b,D)
        ans = [(0,z)] + [(1<<i,z ^ G(1<<i,b,D)) for i in range(8)]
        if check_all:
            for t in range(256):
                assert receive(ans,t) == G(t,b,D)
        return ans
    def receive(data,u):
        return xor(v for i,v in data if i & u == i)
    rand = Random(2917)
    a = rand.randrange(256)
    C = tuple(rand.randrange(256) & ~(1 << j) for j in range(8))
    L = send_left(a,C)
    for trial, x in enumerate(rand.sample(range(256), 16)):
        b = a ^ x
        D = flip(a,b,C)
        R = send_right(b,D, trial == 0)
        assert (len(L),len(R)) == (37,9)
        assert receive(L,b) ^ receive(R,a) == db(x)
    print('PIR lanes, basis tests', 256, 16*256, 'up', 64,64, 'down', len(L),len(R))
    for e in (1,3):
        print('word width, raw bits, padded words',e,128+e*46,2*((64+e-1)//e)+46)


if __name__ == '__main__':
    pir()
