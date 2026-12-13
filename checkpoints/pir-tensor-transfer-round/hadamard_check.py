"""Selected-letter compression tests. Python 3 and numpy, no floating point.
Internal nodes are ('*', L, R), ('+', L, R). Leaf "-" is fixed in a test.
At the root we evaluate the literal masked decoder, not its polynomial
restricted to the unmasked marks.
"""
from itertools import product, count
import numpy as np


def mult(a, b):
    """Product of arrays, in the square-zero algebra, over F_2."""
    c = np.zeros_like(a)
    for j, k in product(range(len(a)), repeat=2):
        if not j & k:
            c[j | k] ^= a[j] & b[k]
    return c


def prep(tree):
    n = count()
    by_side = {0: [], 1: []}
    leaves = {}
    charged = []
    def visit(t, path, depth):
        if type(t) != tuple:
            leaves[path] = [next(n) for _ in range(1 << depth)]
            return {} if t == '-' else {t:path}
        op, l, r = t
        a = visit(l, path+'L', depth+(op == '*'))
        b = visit(r, path+'R', depth+(op == '*'))
        for i in range(2):
            if op == '*' and i in a and 1-i in b:
                for side, key in ((i, a[i]), (1-i, b[1-i])):
                    nums = leaves[key]
                    start = len(nums) - (2 << depth)
                    by_side[side].extend(nums[start:start+(1 << depth)])
                charged.append(1 << depth)
                break
        return {**a, **b}
    visit(tree,'',0)
    size = next(n)
    kept = by_side[0]+by_side[1]
    assert len(set(kept)) == len(kept) == 2*sum(charged)
    bg = sorted(set(range(size))-set(kept))
    return leaves, by_side, bg, charged


def evaluate(tree, leaves, bits, path=''):
    if type(tree) != tuple:
        return bits[leaves[path]]
    op, l, r = tree
    a = evaluate(l, leaves, bits, path+'L')
    b = evaluate(r, leaves, bits, path+'R')
    if op == '+':
        return a ^ b
    h = len(a)//2
    return mult(a[:h], b[:h]) ^ a[h:] ^ b[h:]


def check(tree, name):
    leaves, sides, bg, charged = prep(tree)
    k = sum(charged)
    size = 1 << k
    letters = 2*k+len(bg)
    if len(bg) <= 8:
        contexts = range(1 << len(bg))
        scope = "all"
    else:
        contexts = [0,(1 << len(bg))-1]
        contexts.extend(int(x) for x in np.random.default_rng(117).integers(
                        0, 1 << len(bg), 17))
        scope = "sample"
    total = 0
    for pattern in contexts:
        data = np.zeros((letters,size,size),dtype=np.int8)
        for j,u in enumerate(bg):
            data[u] = (pattern >> j) & 1
        for i in (0,1):
            for j,u in enumerate(sides[i]):
                seq = (np.arange(size) >> j) & 1
                data[u] = seq if i else seq[:,None]
        phase, = evaluate(tree, leaves, data)
        signs = 1-2*phase.astype(np.int32)
        assert np.array_equal(signs @ signs.T, size*np.eye(size,dtype=np.int32))
        total += phase.size
    print(f"{name}: bits={letters} weights={charged} K={k} "
          f"contexts={len(contexts)} ({scope}) matrix={size}x{size} "
          f"decoder evaluations={total} Gram=exact")


if __name__ == '__main__':
    g = ('*',0,1)
    check(('*',g,('*',1,0)), "balanced, reversed")
    check(('*',('*',g,0),1), "chain, repeated owner")
    check(('*','-',('+',g,('*',0,1))), "fixed mixed-parent operand")
    check(('*',('+',0,g),('+',1,('*',1,0))), "sums in both children")
    check(('*',('*',0,0),('*',1,1)), "pure subtrees")
    check(('+',g,('*',1,0)), "two products")
    check(('*',1,('*','-',g)), "nested fixed")
