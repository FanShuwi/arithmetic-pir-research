"""Finite exact checks of the information-set converse; standard library only."""
from itertools import combinations, product
from fractions import Fraction
from math import comb


def rank_mod(rows, p):
    basis = {}
    for row in rows:
        v = list(row)
        for i in sorted(basis):
            c = v[i]
            v = [(x-c*y) % p for x, y in zip(v, basis[i])]
        if any(v):
            j = next(i for i, c in enumerate(v) if c)
            inv = pow(v[j], -1, p)
            basis[j] = [(c * inv) % p for c in v]
    return len(basis)


def low_words(n, cutoff):
    return [sum(1 << i for i in s) for j in range(cutoff+1)
            for s in combinations(range(n), j)]


def walsh(s, x):
    return (-1) ** (int.bit_count(s & x) % 2)


def check_information_sets():
    for n, t in [(4, 1), (6, 2), (7, 3)]:
        pts = low_words(n, t)
        matrix = [[walsh(s, x) for s in pts] for x in pts]
        D = sum(comb(n, j) for j in range(t+1))
        ranks = [rank_mod(matrix, p) for p in (3, 5, 7, 11)]
        assert ranks == [D] * 4
        # Multiplication by an anchored Walsh character moves all
        # supports above the tail-only band and contributes +1 on i_P=0.
        num_anchors = 2
        anchor = (1 << num_anchors) - 1
        for x in pts:
            for s in pts:
                assert walsh(anchor | (s << num_anchors), x << num_anchors) == walsh(s, x)
        print(f"n={n}, degree<={t}, independent target evaluations={D}, ranks={ranks}")


def check_lossy_native_message():
    # Recover two independent ternary cells with a single ternary answer.
    # Exhaust every possible deterministic encoder; optimal coordinate
    # decoders and optimal joint decoder follow by majority in each fiber.
    alphabet = range(3)
    data = list(product(alphabet, repeat=2))
    encoders = 0
    best_joint = 0
    for code in product(alphabet, repeat=len(data)):
        encoders += 1
        joint_hits = len(set(code))
        best_joint = max(best_joint, joint_hits)
        bad = 0
        for m in alphabet:
            bucket = [x for x, c in zip(data, code) if c == m]
            for j in range(2):
                bad += len(bucket) - max(sum(x[j] == z for x in bucket) for z in alphabet)
        assert bad >= len(data)-joint_hits
    assert Fraction(best_joint, len(data)) == Fraction(1, 3)
    print(f"{encoders} ternary encoders examined; optimum joint success={Fraction(best_joint,len(data))}")


def check_slice_mass():
    # Same binary initial mask alpha used for the surviving odd-field high branch.
    # Every right seed, including two extra offset bits, is included.
    n = 5
    anchors = 2
    anchor_mask = (1 << anchors) - 1
    tail = low_words(n-anchors, 2)
    target_data = [[walsh(s, x) for s in tail] for x in tail]
    assert rank_mod(target_data, 3) == len(tail)
    relevant = 0
    for i in tail:
        target = i << anchors
        hits = 0
        for alpha in range(1 << n):
            for _offset in range(4):
                u = alpha ^ target
                assert ((u & anchor_mask) == 0) == ((alpha & anchor_mask) == 0)
                hits += (u & anchor_mask) == 0
        assert hits == (1 << (n-anchors)) * 4
        relevant += hits
    print(f"anchored slice: {len(tail)} independent ternary targets, {relevant} target/seed incidences, conditional mass=1/{1<<anchors}")


if __name__ == "__main__":
    check_information_sets()
    check_lossy_native_message()
    check_slice_mass()
