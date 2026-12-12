"""Small tests for FIBERS.md. No protocol or large-parameter inference."""
from collections import Counter, defaultdict
from itertools import product


def exceptional():
    # Coordinates Z=(x,y), W=t. The first two outputs are x,xy.
    # At x=0, these outputs do not specify the extra output y at all.
    p = 7
    hits = Counter()
    flavors = defaultdict(set)
    basis_degree = 0
    for x,y,t in product(range(p),repeat=3):
        fibers = [(a,b) for a,b in product(range(p),repeat=2)
                  if a == x and a*b % p == x*y % p]
        assert len(fibers) == (1 if x else p)
        assert bool(x) == (len(fibers) == 1)
        flavors[x,x*y%p].add(y)
        if t == y:
            hits[bool(x)] += 1
    # degree payment of the good vertical lines, plus the plane x=0
    basis_degree = p*(p-1)+1
    assert len(flavors[0,0]) == p
    assert hits == {False:p,True:p*(p-1)}
    assert basis_degree <= 2*p*p
    print("F7 exceptional fiber", len(flavors[0,0]), "third values, good and bad successes",
          hits[True], hits[False], "degree sum", basis_degree)


def traces():
    # K=F9=F3[i] with i^2=-1. z^3-z is pure imaginary.
    def add(z,w):
        return (z%3+w%3)%3 + 3*((z//3+w//3)%3)
    def mul(z,w):
        x,y = z%3,z//3
        v,u = w%3,w//3
        return (x*v-y*u)%3 + 3*((x*u+y*v)%3)
    def artin(z):
        return add(mul(z,mul(z,z)),mul(2,z))
    blocks=Counter()
    for t,x,y in product(range(9),repeat=3):
        A = add(artin(x),t)
        B = add(artin(y),mul(3,t))
        assert (A%3 + 3*((-B)%3)) == t
        blocks[A,B] += 1
    assert len(blocks)==81 and set(blocks.values())=={9}
    print("F9 two degree-3 measurements",len(blocks),"outputs,",
          sum(blocks.values()),"successes, D^r/q = 1")


def cyclic():
    # f=(tx^14,ty^15) over the prime field F211. For nonzero x,y
    # read t^15 and t^14 and divide. Both vanish iff t does.
    p=211
    X = Counter(pow(x,14,p) for x in range(1,p))
    Y = Counter(pow(x,15,p) for x in range(1,p))
    assert len(X)==15 and len(Y)==14
    counts=Counter()
    for t in range(p):
        for x,y in product(X,Y):
            a,b=t*x%p,t*y%p
            t_hat=pow(a,15,p)*pow(pow(b,14,p),p-2,p)%p
            assert t_hat==t
            counts[t]+=X[x]*Y[y]
    assert set(counts.values())=={(p-1)**2}
    print("F211 two measurements, all",sum(counts.values()),
          "inputs with nonzero masks correct")


if __name__ == '__main__':
    exceptional()
    traces()
    cyclic()
