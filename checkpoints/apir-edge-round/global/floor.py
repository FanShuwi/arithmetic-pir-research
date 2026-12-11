"""Exercise a non-unimodular partition, so interpreting a rational dual in the native field would fail."""
from fractions import Fraction
from collections import Counter


def inverse(cols):
    size = len(cols)
    A = [[Fraction(col[k]) for col in cols] + [Fraction(j==k) for j in range(size)] for k in range(size)]
    for j in range(size):
        i = next(i for i in range(j,size) if A[i][j])
        A[j], A[i] = A[i], A[j]
        a = A[j][j]
        A[j] = [x/a for x in A[j]]
        for i in range(size):
            if i != j:
                a = A[i][j]
                A[i] = [x-a*y for x,y in zip(A[i],A[j])]
    return [row[size:] for row in A]


def run():
    dirs = [(1, *((i>>j)&1 for j in range(3))) for i in range(8)]
    qs = [tuple(sum(d[k] for i,d in enumerate(dirs) if s & (1<<i)) for k in range(4)) for s in range(256)]
    groups = [[i for i in range(8) if i.bit_count()%2 == parity] for parity in range(2)]
    nonint = 0
    for C in groups:
        duals = inverse([dirs[i] for i in C]); assert any(x.denominator==2 for u in duals for x in u)
        values = {q: [sum(x*y for x,y in zip(u,q)) for u in duals] for q in set(qs)}
        nonint += sum(any(x.denominator!=1 for x in row) for row in values.values())
        for s,q in enumerate(qs):
            for j in C:
                r = qs[s^(1<<j)]
                sign = r[0]-q[0]
                for z,x,y in zip(C, values[q], values[r]):
                    assert sign*((y//1)-(x//1)) == (j==z)
    assert nonint > 0
    print('2 rational tetrahedron duals with denominator 2;', nonint, 'group/address pairs have nonintegral coordinates; all 2048 actual edges passed exact integral floor differences')

if __name__=='__main__':
    run()
