"""Exact small code steps, pure-shift protocols, rational parameters. Stdlib."""
from collections import Counter
from functools import lru_cache


def bits(s):
    while s:
        i = s & -s
        yield i.bit_length()-1
        s ^= i


def xor(xs):
    out = 0
    for x in xs:
        out ^= x
    return out


def lists(n, r):
    return tuple(s for s in range(1, 1 << n) if s.bit_count() <= r)


def mul(x, y, poly):
    n = poly.bit_length()-1
    z = 0
    while y:
        if y & 1:
            z ^= x
        y >>= 1
        x <<= 1
        if x >> n:
            x ^= poly
    return z


def code(h, b, v):
    if (h, b) == (2, 1):
        return [v & 1, v >> 1, (v & 1) ^ (v >> 1)]
    if (h, b) == (3, 1):
        return [(v & z).bit_count() % 2 for z in range(1, 7)]
    if (h, b) == (3, 2):
        # Five bits into the 4-ary extended RS code of dimension three.
        u, b1, c = v & 3, (v >> 2) & 3, v >> 4
        return [u ^ mul(a, b1 ^ mul(a, c, 7), 7) for a in range(4)] + [c]
    raise ValueError((h, b))


def anf(values):
    out = list(values)
    step = 1
    while step < len(out):
        for i in range(len(out)):
            if i & step:
                out[i] ^= out[i ^ step]
        step *= 2
    return out


def subsets(s):
    z = s
    while True:
        yield z
        if not z:
            break
        z = (z-1) & s


def put(local, positions):
    return sum(1 << positions[i] for i in bits(local))


@lru_cache(None)
def template(w, h, b, t):
    L = b*(h-1)+1
    poly = {2: 7, 3: 11, 5: 37}[L]
    assert w-h < t <= w
    hp = t-(w-h)
    terms = set()
    for S in range(1 << t):
        c = S.bit_count()
        if c >= hp:
            continue
        # Count actual supersets in the final cancellation.
        copies = sum(1 for T in range(1 << t) if T & S == S and T.bit_count() < hp)
        if not copies % 2:
            continue
        center = list(bits(S))
        outside = list(bits(((1 << t)-1) ^ S))
        for v in range(1, 1 << L):
            blocks = [code(h, b, mul(v, ((1 << c)-1) ^ z, poly)) +
                      [0]*(len(outside)-(w-h+1)) for z in range(1 << c)]
            word = []
            for i, q in enumerate(outside):
                flags = [int(vec[i] == 0) for vec in blocks]
                mask = sum(1 << (put(a, center) | (1 << q))
                           for a, coeff in enumerate(anf(flags)) if coeff)
                assert all(0 < j.bit_count() <= b+1 for j in bits(mask))
                word.append(mask)
            key = tuple(word)
            if key in terms:
                terms.remove(key)
            else:
                terms.add(key)
    return sorted(terms)


@lru_cache(None)
def place(n, w, h, b, T):
    support = list(bits(T))
    keys = lists(n, b+1)
    where = {name: i for i, name in enumerate(keys)}
    return [tuple(sum(1 << where[put(j, support)] for j in bits(p)) for p in word)
            for word in template(w, h, b, len(support))]


def evaluate(words, y):
    return xor(int(all((y & factor).bit_count() & 1 for factor in word))
               for word in words)


def offset(x, keys):
    return sum(1 << j for j, s in enumerate(keys) if s & x == s)


def check_code(w, h, b):
    L = b*(h-1)+1
    poly = {2: 7, 3: 11, 5: 37}[L]
    enc = [code(h, b, v) for v in range(1 << L)]
    assert all(len(a) == w-h+1 and all(i < 1 << b for i in a) for a in enc)
    for v in range(1, 1 << L):
        assert len({mul(u, v, poly) for u in range(1 << L)}) == 1 << L
        for u in range(1 << L):
            assert [x ^ y for x, y in zip(enc[v], enc[u])] == enc[v ^ u]
    distance = min(sum(int(k != 0) for k in a) for a in enc[1:])
    assert distance >= h
    print("code w,h,b,L,m,distance", w, h, b, L, len(enc[0]), distance)


def check_template(w, h, b):
    check_code(w, h, b)
    for t in range(w-h+1, w+1):
        keys = lists(t, b+1)
        words = place(t, w, h, b, (1 << t)-1)
        # Symbolic expansion as a Boolean polynomial in all the mask inputs.
        # At each point x, store an XOR set of mask monomials.
        points = []
        for x in range(1 << t):
            shift = offset(x, keys)
            value = {0} if x+1 == 1 << t else set()
            for word in words:
                p = {0}
                for factor in word:
                    new = set(p) if (shift & factor).bit_count() % 2 else set()
                    for j in bits(factor):
                        for mon in p:
                            new ^= {mon | (1 << j)}
                    p = new
                value ^= p
            points.append(value)
        result = anf(points)
        degree = max((u.bit_count() for u, a in enumerate(result) if a), default=0)
        assert degree <= w-h
        print("  t,keys,words,residual terms,max degree", t, len(keys), len(words),
              sum(map(len, result)), degree)


def three_sites():
    # A single round, actual key vectors at 3 sites. All 2^20 global seeds.
    n = 4
    keys = lists(n, 2)
    width = len(keys)
    num = 1 << width
    dx = [offset(x, keys) for x in range(1 << n)]
    # Coefficients of the Kronecker vector of unit databases at each point.
    cn = anf([1 << i for i in range(1 << n)])
    used = [(place(n, 4, 2, 1, s), a) for s, a in enumerate(cn) if s.bit_count() > 2]
    # First server for every possible local name.
    first = [xor(a for words, a in used if evaluate(words, z)) for z in range(num)]
    # For each raw mask y1 compute the exact residual, independent of the label.
    cases = 0
    all_labels = Counter(range(num))
    for x in range(1 << n):
        assert Counter(y ^ dx[x] for y in range(num)) == all_labels
    for y in range(num):
        coeff = anf([(1 << x) ^ first[y ^ dx[x]] for x in range(1 << n)])
        assert all(a == 0 or s.bit_count() <= 2 for s, a in enumerate(coeff))
        # Second server uses y1 and its received word z. Final site uses y1 and raw y2.
        second = [xor(coeff[keys[i]] for i in bits(z)) for z in range(num)]
        third = [coeff[0] ^ b for b in second]
        for x, shift in enumerate(dx):
            wanted = 1 << x
            a = first[y ^ shift]
            assert all(a ^ second[z ^ shift] ^ third[z] == wanted for z in range(num))
            cases += num
    assert cases == 1 << (2*width+n)
    print("three sites U", [width, 2*width, 2*width], "D", [1]*3, "total bits",
          5*width+3, "seeds per target", num*num, "edges", cases,
          "unit columns", cases << n, "TV 0,0,0")


def parameters():
    for b, Y, A in [(1,4404,3388),(2,3236,2575),(4,2602,2132),(8,2282,1908)]:
        Q = 1000
        # Clear denominator and raise 2 to the resulting integer-log inequality.
        assert (1 << (b*(Y-Q))) * (Y-Q)**(Y-Q) * Q**Q > Y**Y * ((1 << b)-1)**Q
        assert (Y+Q)**A > (1 << Q) * Y**A
        print("b,1000*y,1000*coefficient", b, Y, A)


if __name__ == "__main__":
    parameters()
    check_template(4, 2, 1)
    check_template(7, 3, 2)
    check_template(8, 3, 1)
    three_sites()
