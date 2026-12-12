"""One-edge tests for the generic characteristic and image/count arguments."""
from collections import Counter,defaultdict
from itertools import product


def charts(p):
    # Target X_0. Other inputs X_1,X_2. Ignore the exceptional denominator.
    # P=(X_0 + 1/(X_1+1), P_1^2) -> rank one, e0 outside.
    outputs=defaultdict(Counter)
    for i,j in product(range(p),repeat=2):
        if (j+1)%p==0: continue
        y=(i+pow(j+1,-1,p))%p
        assert pow(j+1,-2,p)!=0
        outputs[y,(y*y)%p][i]+=1
    assert len(outputs)==p
    successful=sum(max(row.values()) for row in outputs.values())
    assert successful==p
    print('q',p,'dependent chart, outputs',len(outputs),'best successes',successful,'defined',p*(p-1))
    # Two genuinely independent measurements with a nontrivial binary
    # singularity in X_1. Nonsingular success bound per output is 2.
    outputs=defaultdict(Counter)
    for i,j,k in product(range(p),repeat=3):
        if j:
            outputs[(i+j*j)%p,(j+k)%p][i]+=1
    assert all(max(row.values())==2 for row in outputs.values())
    print('q',p,'independent chart, nonsingular outputs',len(outputs),'max success count per output',2)
    assert all(pow(x,p,p)==x for x in range(p))


def inseparable():
    # Both degrees < p. Exponents have determinant p. The two
    # gradients are generically dependent even though the functions
    # are algebraically independent. On the torus the pair is bijective.
    p=5
    graph={}
    for x,y in product(range(1,p),repeat=2):
        f=x*x*y%p
        g=x*y**3%p
        assert (2*x*y*3*x*y*y - x*x*y**3)%p==0
        assert x*x%p
        assert (f,g) not in graph
        graph[f,g]=(x,y)
    assert len(graph)==16
    print('F5 low individual degrees 3,4; monomial torus outputs',len(graph),'joint Jacobian rank 1')


if __name__=='__main__':
    charts(11)
    charts(101)
    inseparable()
