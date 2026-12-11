"""Exact dyadic replay of the two-bit native ternary design and alphabet packing."""

from collections import Counter
from itertools import product


def cells(x, cut):
    total, first, second = ((a + cut) % 4 for a in x)
    return tuple(t % 3 for t in (total, total - first, first,
                                 total - second, second))


def rows(table, database):
    answer = [0] * 5
    for (z, t), value in zip(product(range(2), repeat=2), database):
        correction = 2 * table[0] - table[1 + z] - table[3 + t]
        for coordinate, coefficient in ((0, table[0] - 2 * correction),
                                        (1 + z, correction), (3 + t, correction)):
            answer[coordinate] += coefficient * value
    return [v % 3 for v in answer]


def digits(number, base, length):
    answer = []
    for _ in range(length):
        number, digit = divmod(number, base)
        answer.append(digit)
    assert number == 0
    return answer


def pack(values, base):
    number = 0
    for v in reversed(values):
        assert 0 <= v < base
        number = base * number + v
    return number


def answer(q, db, size):
    # Width is obtained by integer comparisons, including base 2 and base 5.
    t = 1
    while 3**t < size:
        t += 1
    word = []
    ternary = [digits(number, 3, t) for number in db]
    for trit in zip(*ternary):
        for cut in range(4):
            word.extend(rows(cells(q, cut), trit))
    width = 0
    while size**width < 3**len(word):
        width += 1
    assert width <= 40
    return digits(pack(word, 3), size, width), len(word)


def recover(left, right, i, cut, size):
    words = [digits(pack(symbols, size), 3, length) for symbols, length in (left, right)]
    bits = []
    for block in range(0, len(words[0]), 20):
        start = block + 5 * cut
        offsets = (start, start + 1 + i[0], start + 3 + i[1])
        bits.append(sum(words[1][u] - words[0][u] for u in offsets) % 3)
    return pack(bits, 3)


def main():
    sites = list(product(range(4), repeat=3))
    checks = 0
    for i in product(range(2), repeat=2):
        reference = Counter(sites)
        histogram = Counter()
        direction = (1, *i)
        shift = (1, 1-i[0], i[0], 1-i[1], i[1])
        for x in sites:
            y = tuple((v + step) % 4 for v, step in zip(x, direction))
            histogram[y] += 1
            cut = next(c for c in range(4)
                       if all(not d or (v+c) % 4 != 3 for v,d in zip(x,direction)))
            assert tuple((b-a) % 3 for a,b in zip(cells(x,cut),cells(y,cut))) == shift
            for size in (2, 3, 5):
                dbs = [tuple((size-1) * (z == j) for z in range(4)) for j in range(4)]
                dbs.append(tuple((2*j+1) % size for j in range(4)))
                for db in dbs:
                    got = recover(answer(x,db,size), answer(y,db,size), i, cut, size)
                    assert got == db[2*i[0]+i[1]]
                    checks += 1
        assert histogram == reference
    print("64 true sites per target; all four complete right marginals uniform")
    print("256 selected cuts validated, including wraparound; 3 alphabet sizes")
    print(f"{checks} exact packed edge decodes on coordinate and mixed databases")


if __name__ == "__main__":
    main()
