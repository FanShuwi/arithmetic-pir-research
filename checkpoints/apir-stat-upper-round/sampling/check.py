"""Exact local checks for the two existing query supports. No dependencies."""
from collections import Counter
from itertools import product
from random import Random


def bit1(x):
    return (x >> 1) & 1


class Tree:
    """A closed subtree of the dyadic sampler, indexed by tuples of actual rows."""
    def __init__(self, depth, fan, width):
        self.depth = depth
        self.n = (depth + 1) * fan
        self.K = 1 << width
        self.blocks = [list(range(j*fan, (j+1)*fan)) for j in range(depth+1)]
        self.nodes = [z for k in range(1, depth+1)
                      for z in product(*self.blocks[:k+1])]
        self.index = {z:j for j,z in enumerate(self.nodes)}
        self.leaves = list(product(*self.blocks))

    def perm(self, target, state, inverse):
        # Forward maps raw alpha,beta to left u,y. Inverse is triangular.
        x, words = state
        flipped = x ^ target
        alpha, u = (flipped, x) if inverse else (x, flipped)
        out = []
        for z, b in zip(self.nodes, words):
            if len(z) == 2:
                parent = (alpha >> z[0]) & 1
            else:
                parent = bit1((out if inverse else words)[self.index[z[:-1]]])
            sign = 1 - 2 * ((u >> z[-1]) & 1)
            out.append((b + (-1 if inverse else 1)*sign*parent) % self.K)
        return flipped, tuple(out)

    def walk(self, z, state):
        t = state
        for settings in product((0,1), repeat=self.depth-1):
            base = sum(bit << row for bit,row in zip(settings,z[1:-1]))
            for j in [base, base ^ (1 << z[-1])]:
                y = self.perm(j,t,False)
                t = self.perm(j ^ (1 << z[0]), y, True)
        return t

    def test(self, state):
        for chosen in self.leaves:
            changed = self.walk(chosen,state)
            assert changed[0] == state[0]
            for j, z in enumerate(self.nodes):
                b,c = state[1][j],changed[1][j]
                if len(z) <= self.depth:
                    assert c == b
                else:
                    assert bit1(b)^bit1(c) == int(z == chosen)


def dyadic_check():
    rng = Random(17017)
    for depth,fan,w,exhaust in [(1,1,2,True),(2,1,2,True),(3,1,2,True),
                                (2,2,2,False),(3,2,5,False),(4,2,7,False)]:
        tr = Tree(depth,fan,w)
        if exhaust:
            states = product(range(1<<tr.n),product(range(tr.K),repeat=len(tr.nodes)))
        else:
            states = [(x,(y,)*len(tr.nodes)) for x in (0,(1<<tr.n)-1)
                      for y in (0,1,tr.K-2,tr.K-1)]
            states += [(rng.randrange(1<<tr.n),tuple(rng.randrange(tr.K)
                       for _ in tr.nodes)) for _ in range(16)]
        count = 0
        for t in states:
            tr.test(t)
            count += 1
        print(f"R={depth}, fan={fan}, K={tr.K}: {len(tr.leaves)} leaf choices,"
              f" {count} {'exhaustive' if exhaust else 'fixed'} states,"
              f" {count*len(tr.leaves)} isolated flips")
    # Check the TV accumulation on a nonuniform raw seed law. Histograms
    # below have the same total, so twice TV times total is integral.
    t = Tree(2,1,2)
    raw = Counter({(x,v):10000+rng.randrange(5) for x in range(1<<t.n)
                   for v in product(range(t.K), repeat=len(t.nodes))})
    def push(law,f):
        out = Counter()
        for z,c in law.items():
            out[f(z)] += c
        return out
    def distance(a,b):
        return sum(abs(a[x]-b[x]) for x in (a.keys() | b.keys()))
    left = [push(raw,lambda z: t.perm(i,z,False)) for i in range(1<<t.n)]
    delta = max(distance(a,b) for a in left for b in left)
    projected = push(raw,lambda z: bit1(z[1][-1]))
    flip = distance(projected, push(projected,lambda b: b^1))
    assert 0 < flip <= (1<<t.depth)*delta
    print(f"TV check (denominator {2*sum(raw.values())}): projected flip {flip},"
          f" maximum left discrepancy {delta}, right discrepancy 0")


def rank(rows,p):
    pivots = {}
    for row in rows:
        for j in range(len(row)):
            x = row[j]
            if not x:
                continue
            if j not in pivots:
                pivots[j] = [v*pow(x,-1,p)%p for v in row]
                break
            row = [(a-x*b)%p for a,b in zip(row,pivots[j])]
    return len(pivots)


def tables_check():
    # Every possible nonempty choice of table sets on three coordinates.
    n = 3
    for p in (2,3,5):
        for mask in range(1,1<<(1<<n)):
            sets = [s for s in range(1<<n) if mask & (1<<s)]
            down = {a for a in range(1<<n) if any((a&s)==a for s in sets)}
            slots = [(s,c) for s in sets for c in range(1<<n) if c&s==c]
            shifts = [[int(i&s==c) for s,c in slots] for i in range(1<<n)]
            assert rank(shifts,p) == len(down)
        print(f"F{p}: downward-closure rank verified for 255 table families")


if __name__ == "__main__":
    dyadic_check()
    tables_check()
