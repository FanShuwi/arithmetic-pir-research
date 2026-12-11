"""Check the integral carry and conditional decoder matrices on honest seeds."""
from fractions import Fraction
from itertools import product
from collections import Counter

u, v = 3, 2
n = u*v
names = list(product(range(2), repeat=u))
targets = list(product(range(u),range(v)))


def rank(rows):
    pivots = {}
    for src in rows:
        row = list(map(Fraction,src))
        for j in range(len(row)):
            a = row[j]
            if not a:
                continue
            if j not in pivots:
                pivots[j] = [y/a for y in row]
                break
            row = [x-a*y for x,y in zip(row,pivots[j])]
    return len(pivots)


def matmul(a,b):
    cols=list(zip(*b))
    return [[sum(x*y for x,y in zip(row,col)) for col in cols] for row in a]


def jac(q,k):
    return [q[i]*int(c==k) for i,c in targets]


def run(literal):
    gamma,defect,eye=[],[],[]
    M=[jac(q,b) for _ in range(2) for q in names for b in range(v)]
    for i,k in targets:
        want=tuple(int((i,k)==j) for j in targets)
        eye.append(want)
        counters=[Counter(),Counter()]
        defects=[0]*n
        for q in names:
            actual=list(q)
            actual[i]^=1
            actual=tuple(actual)
            lift=list(q)
            lift[i] = actual[i] if literal else q[i]+1
            lift=tuple(lift)
            assert tuple(y%2 for y in lift)==actual
            sign=1-2*q[i] if literal else 1
            counters[0][q,k]-=sign
            counters[1][actual,k]+=sign
            for col,(a,b,c) in enumerate(zip(jac(q,k),jac(actual,k),jac(lift,k))):
                assert sign*(c-a) == want[col]
                defects[col]+=sign*(c-b)
        gamma.append([Fraction(tab[q,b],len(names)) for tab in counters for q in names for b in range(v)])
        defect.append([Fraction(x,len(names)) for x in defects])
    canonical=matmul(gamma,M)
    assert all(canonical[i][j]+defect[i][j]==eye[i][j] for i in range(n) for j in range(n))
    assert rank(gamma)==(n if literal else v)
    assert rank(defect)==(0 if literal else n)
    assert all(defect[i][j]==(0 if literal else eye[i][j]) for i in range(n) for j in range(n))
    print(f"{'literal' if literal else 'native'}: rank conditional coefficient table={rank(gamma)}, "
          f"rank canonical contribution={rank(canonical)}, rank mean carry={rank(defect)}")
    if not literal:
        num=[len(names)*defect[i][i] for i in range(n)]
        assert all(a==2**u and a % 2**(u+1) for a in num)
        print(f"native numerator = {2**u} I_{n}; previous power exact, next power fails")


def field_check(p):
    count=0
    for i,k in targets:
        for literal in (True,False):
            pool=names if literal else list(product(range(p), repeat=u))
            marginal=Counter()
            for q in pool:
                other=list(q)
                if literal: other[i]^=1
                else: other[i]=(other[i]+1)%p
                sign=1-2*q[i] if literal else 1
                marginal[tuple(other)]+=1
                for j,(b,a) in enumerate(zip(jac(other,k),jac(q,k))):
                    assert sign*(b-a)%p==int(targets[j]==(i,k))
                    count+=1
            assert marginal==Counter(pool)
    print(f"F_{p}: all targets, both complete marginals, {count} seed-column coefficients")


run(False)
run(True)
for prime in (2,3,5):
    field_check(prime)
