"""Fixed common query test for a compact transitive change of coordinates."""
from itertools import combinations, product


def unitmul(a, b, n):
    aa = (a << 1) | 1
    bb = (b << 1) | 1
    out = 0
    while bb:
        if bb & 1:
            out ^= aa
        bb >>= 1
        aa <<= 1
    return (out >> 1) & ((1 << n) - 1)


def digit_table(n):
    odds = range(1, n + 1, 2)
    digits = []
    for z in range(1 << n):
        u = z
        # Strip Euler factors (1+t^j) in increasing j.
        binary = 0
        for j in range(1, n + 1):
            if u >> (j-1) & 1:
                binary |= 1 << (j-1)
                poly = (u << 1) | 1
                undo = poly
                for i in range(j, n+1, j):
                    undo ^= poly << i
                u = (undo >> 1) & ((1 << n)-1)
        assert u == 0
        row = []
        for j in odds:
            v = 0
            while j << v <= n:
                v += 1
            row.append(sum(((binary >> ((j << k)-1)) & 1) << k for k in range(v)))
        digits.append(row)
    return digits


def haar(vals):
    step = 1
    while step < len(vals):
        for i in range(0,len(vals),2*step):
            for j in range(i,i+step):
                a,b = vals[j], vals[j+step]
                vals[j],vals[j+step]=a+b,a-b
        step *= 2


def ternary(column):
    ones = sum(1 << j for j,v in enumerate(column) if v % 3 == 1)
    twos = sum(1 << j for j,v in enumerate(column) if v % 3 == 2)
    return ones, twos


def add(a,b):
    a1,a2=a
    b1,b2=b
    blank_a,blank_b=~(a1|a2),~(b1|b2)
    return ((a1 & blank_b)|(blank_a & b1)|(a2 & b2),
            (a2 & blank_b)|(blank_a & b2)|(a1 & b1))


def reduce_column(basis, column):
    while any(column):
        j = (column[0]|column[1]).bit_length()-1
        if column[1] >> j & 1:
            column=column[::-1]
        if j not in basis:
            return j,column
        column=add(column,basis[j][::-1])
    return None,column


def examine(n,degree):
    points=digit_table(n)
    mods=[1+max(c) for c in zip(*points)]
    for a,b in [(0,0),(12,72),(33,15),(63,63)]:
        a%=1<<n; b%=1<<n
        assert points[unitmul(a,b,n)]==[(x+y)%q for x,y,q in zip(points[a],points[b],mods)]
    high=[s for s in range(1<<n) if s.bit_count()>degree]
    basis={}
    ncols=0
    for k in range(degree+1):
        for S in combinations(range(len(mods)),k):
            for values in product(*(range(1,mods[j]) for j in S)):
                v=[int(all(row[j]==c for j,c in zip(S,values))) for row in points]
                ncols+=1
                haar(v)
                vec=ternary([v[s] for s in high])
                j,col=reduce_column(basis,vec)
                if j is not None:
                    basis[j]=col
    unit=(2**len(high)-1,0)
    pivot,_=reduce_column(basis,unit)
    print(f'n={n}, order={degree}, additive width={(1<<n)-len(high)}, circle width={ncols}, projected rank={len(basis)}, rank with target={len(basis)+(pivot is not None)}')
    return pivot is None


if __name__=='__main__':
    for n in (7,8,9,10):
        for d in (1,2):
            examine(n,d)
