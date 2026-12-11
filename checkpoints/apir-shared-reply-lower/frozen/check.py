"""Exact replay on the public v0.1.5 small-prime queries and their native F2 replies."""
from itertools import combinations, product
from math import comb


def span(rows, initial=()):
    pivots = dict(initial)
    for row in rows:
        while row:
            head = row.bit_length()
            if head not in pivots:
                pivots[head] = row
                break
            row ^= pivots[head]
    return pivots


def slots_on_line(m, ternary_seed, active):
    powers = [3**i for i in range(comb(m, 2))]
    G = 3**len(powers)
    M = 1 << (G - 1).bit_length()
    address = ternary_seed % G
    digits = [(address // power) % 3 for power in powers]
    moves = [address + sum(powers[k] * (((digits[k]+step) % 3) - digits[k])
                           for k in active) for step in range(3)]
    least = moves.index(min(moves))
    circle = moves[least:] + moves[:least]
    groups = [[r] + ([r+G] if r+G < M else []) for r in circle]
    flat = [slot for group in groups for slot in group]
    at, jump = flat.index(ternary_seed), max(map(len,groups))
    return G, flat, at, jump


class PhysicalReplies:
    def __init__(self, m):
        self.m = m
        self.labels = self.subsets(5)
        self.pairs = self.subsets(2)
        self.active = [[i for i, E in enumerate(self.pairs) if E & S == E]
                       for S in self.labels]
        features = [0] + self.subsets(1) + self.pairs
        self.masks = [sum(1 << i for i, S in enumerate(self.labels) if E & S == E)
                      for E in features]

    def subsets(self, size):
        return [sum(1 << i for i in indices) for indices in combinations(range(self.m),size)]

    def rows(self, binary, ternary):
        digits = [(ternary // (3**k)) % 3 for k in range(len(self.pairs))]
        binary_mask = sum(((binary & S).bit_count() % 2) << i
                          for i, S in enumerate(self.labels))
        colors = [sum(digits[k] for k in active) % 3 for active in self.active]
        rows = [binary_mask & mask for mask in self.masks]
        for bit in range(2):
            selected = sum(((c >> bit) & 1) << i for i, c in enumerate(colors))
            rows.extend(selected & mask for mask in self.masks[:1+self.m])
        return rows

    def partner(self, target, incoming):
        G, flat, at, jump = slots_on_line(self.m,303,self.active[target])
        # The first physical query is the projection of the seed. We can also fix
        # its post-rotation slot, and move backwards to get an incoming witness.
        step = -jump if incoming else jump
        slot = flat[(at+step) % len(flat)]
        if incoming:
            assert flat[(flat.index(slot)+jump) % len(flat)] == 303
        else:
            assert flat[(at+jump) % len(flat)] == slot
        return 23 ^ self.labels[target], slot % G

    def certificate(self, targets, incoming=False):
        rows = []
        for i in targets:
            b,t = self.partner(i,incoming)
            rows.extend(self.rows(b,t))
        space = span(rows)
        full = span((1<<i for i in targets), space)
        return len(space), len(full)


def frozen_star():
    for m, targets in ((10,[3,12,15,18,21]),(12,[20,30,40,50,70,100,130,300])):
        instance = PhysicalReplies(m)
        u,v = instance.certificate(targets)
        assert v-u == len(targets)
        print(f'm={m}, N={len(instance.labels)}, physical seed (23,303), '
              f'zero-based targets {targets}: peer rank {u}, with target units {v}, '
              f'one-sided lower bound {v-u} bits')
    # The same node-space method can check incoming fair slots with no new sampler.
    instance = PhysicalReplies(10)
    targets = [0,3,12,18,21]
    a,b = instance.certificate(targets,incoming=True)
    print(f'm=10, incoming star ending at (23,303), targets {targets}: '
          f'peer rank {a}, with target units {b}, one-sided lower bound {b-a} bits')


def dot_tests():
    n,k,j = 3,0,1
    dot = lambda u,x: (u & x).bit_count() % 2
    for r,i,x,tag in product(range(1<<n),range(n),range(1<<n),range(2)):
        s = r ^ (1<<i)
        assert dot(r,x)^dot(s,x) == (x>>i)&1
        assert dot(r,x) == dot((r,tag)[0],x)
        # If both reply functions may be redesigned, both can in fact omit k.
        y = sum((((x>>h)^(x>>k))&1)<<h for h in range(n) if h!=k)
        assert dot(r,y)^dot(s,y)^((x>>k)&1) == (x>>i)&1
    # At fixed projected r=e_j, try every one-bit endpoint map (arbitrary
    # nonlinear) on the two free message bits, keeping the opposite dot product.
    feasible = 0
    for table in range(16):
        def valid(r,i):
            groups = {}
            for x in range(4):
                key = (table>>x)&1, dot(r ^ (1<<i), x)
                target = (x>>i)&1
                if key in groups and groups[key]!=target:
                    return False
                groups[key] = target
            return True
        feasible += valid(1<<j,j) and valid((1<<j)^(1<<k),k)
    assert not feasible
    print('Dot-product control: unused bit quotients exactly; 0/16 local one-bit '
          'recodings survive an erased active bit with original peer; '
          'two-sided recoding verified on all 3-bit inputs and queries.')


if __name__=='__main__':
    frozen_star()
    dot_tests()
