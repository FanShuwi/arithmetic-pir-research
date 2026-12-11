"""Finite truth tables for a redundant tag and an active dot-product bit."""
from itertools import product
from collections import Counter

def dot(r, x):
    return (r & x).bit_count() % 2

def main():
    n, dropped = 3, 0
    words = range(1 << n)
    mask = (1 << n) - 1 - (1 << dropped)
    for i in range(n):
        left, right = Counter(), Counter()
        for r, t, v in product(words, range(2), range(2)):
            s = r ^ (1 << i)
            left[r, t] += 1
            right[s, v] += 1
            for x in words:
                assert dot(r, x) ^ dot(s, x) == (x >> i & 1)
        assert len(left) == len(right) == 2 * len(words)
        assert set(left.values()) == set(right.values()) == {2}
    # Every possible nonlinear one-bit recoding at the single merged left query.
    k = 1
    surviving = 0
    for table in range(1 << len(words)):
        def tells(target, right_query):
            pairs = {}
            for x in words:
                answers = (table >> x & 1, dot(right_query, x))
                value = x >> target & 1
                if answers in pairs and pairs[answers] != value:
                    return False
                pairs[answers] = value
            return True
        if tells(k, 0) and tells(dropped, 1 << k):
            surviving += 1
    assert surviving == 0
    for i,r,x in product(range(n), words, words):
        s = r ^ (1 << i)
        xj = x >> dropped & 1
        # Tight 2-bit local repair with the old opposite answer.
        a = dot(r & mask, x)
        assert a ^ ((r >> dropped & 1)*xj) ^ dot(s, x) == (x >> i & 1)
        # A simultaneous change of the two response functions.
        transformed = x ^ (mask if xj else 0)
        assert dot(r & mask, transformed) ^ dot(s & mask, transformed) ^ xj == (x >> i & 1)
    print("3-bit databases: both tagged query marginals uniform; ignoring tags preserves the original dot products")
    print("256 candidate one-bit truth tables at the merged left endpoint; with the frozen peer none works")
    print("2-bit left repair and simultaneous one-bit-per-side redesign: all 192 target/seed/database triples pass")

if __name__ == "__main__":
    main()
