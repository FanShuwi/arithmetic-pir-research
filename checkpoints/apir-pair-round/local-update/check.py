"""Exact avoiding-event sums with target-dependent couplings."""
from fractions import Fraction as F
from itertools import product
from collections import Counter

def verify(n, roots, getpair, theta):
    base=None
    formula=F()
    direct=F()
    for i in range(n):
        pairs=[getpair(root,i) for root in roots]
        law=tuple(Counter(p[k] for p in pairs) for k in range(2))
        assert base is None or base==law
        base=law
        for x,y in pairs:
            changed={j for j in range(n) if x[j]!=y[j]}
            if i not in changed: continue
            term=theta*(1-theta)**(len(changed)-1)
            actual=F()
            for mask in range(1<<n):
                if mask>>i&1 and not any(mask>>j&1 for j in changed-{i}):
                    actual+=theta**mask.bit_count()*(1-theta)**(n-mask.bit_count())
            assert actual==term
            formula+=term/len(roots)
            direct+=actual/len(roots)
    assert formula==direct
    print("rows",n,"roots",len(roots),"theta",theta,"certificate bits",formula,
          "distinct named states",len(base[0]),len(base[1]))

def grouped(x,i):
    first=tuple(x[j//2] for j in range(6))
    second=tuple(v^int(j//2==i//2) for j,v in enumerate(first))
    return first,second

def uneven(s,i):
    a=((s>>0)&1,(s>>1)&1,(s>>2)&1)
    def table(bits):
        x,y,z=bits
        return x,y,z,x*y,y*z
    return table(a),table(tuple(v^int(k==(i%3)) for k,v in enumerate(a)))

if __name__=="__main__":
    verify(6,list(product(range(2),repeat=3)),grouped,F(1,2))
    # Add a target-independent duplicated zero state component to make the
    # distribution nonuniform without changing the original complete marginals.
    verify(5,list(range(12)),lambda s,i: uneven(s,i) if s<8 else ((0,)*5,(0,)*5),F(1,3))
