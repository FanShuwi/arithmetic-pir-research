"""A real matrix-PIR graph, with cyclic and repeated labels distinguished."""
from itertools import combinations


def multiply(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        if a & 16:
            a ^= 0x13
        b >>= 1
    return out


def xor(values):
    result = 0
    for v in values:
        result ^= v
    return result


def main():
    n, d = 15, 4
    tag = [(a << 4) ^ multiply(a, multiply(a, a)) for a in range(1, n + 1)]
    count = 0
    for t in range(1, 5):
        for subset in combinations(range(n), t):
            assert xor(tag[i] for i in subset)
            count += 1
    step = [((1 << (i // d)) << 8) | tag[i] for i in range(n)]
    names = list(range(1 << 12))
    for i in range(n):
        assert sorted(x ^ step[i] for x in names) == names
    checked = 0
    for i in range(n):
        r, c = divmod(i, d)
        for b in range(1 << d):
            bp = b ^ (1 << r)
            sign = 1 - 2 * ((b >> r) & 1)
            for j in range(n):
                a, t = divmod(j, d)
                coeff = sign * (t == c) * (((bp >> a) & 1) - ((b >> a) & 1))
                assert coeff == (i == j)
                checked += 1
    six = next(S for S in combinations(range(n), 6) if not xor(step[i] for i in S))
    x = 0
    cycle = []
    for role, i in enumerate(six):
        cycle.append((role % 2, x))
        x ^= step[i]
    assert x == 0 and len(set(cycle)) == 6
    left, right = {x for s,x in cycle if not s}, {x for s,x in cycle if s}
    caught = [i for i in range(n) if any(l ^ step[i] in right for l in left)]
    assert all(i in caught for i in six)
    tinyL={0, step[0]^step[1]}
    tinyR={step[0],step[1]}
    labels=[i for i in range(n) if any(l^step[i] in tinyR for l in tinyL)]
    assert labels == [0,1]
    print('N=15, m=4, h=2; kernel checks on all',count,'nonempty supports of size at most four')
    print('full named uniform right and left sites per target',len(names),'; independent target/seed combinations',n*len(names))
    print('integer target coefficients',checked,'(tag-independent replies; every tag seed has same recovery)')
    print('actual six-cycle target indices',six,'; 3+3 named endpoints cover',caught)
    print('actual four-cycle counts only two labels',labels)


if __name__ == '__main__':
    main()
