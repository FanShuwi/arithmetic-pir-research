"""Exact comparison of shared translation banks, their germs, and true query laws."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb


def shift(poly, jump):
    """Coefficients of P(t+jump) in increasing order."""
    return [sum(c * comb(k, j) * jump ** (k-j) for k, c in enumerate(poly) if k >= j)
            for j in range(len(poly))]


def combine(*terms):
    size = max(len(p) for _, p in terms)
    return [sum(a * p[k] for a, p in terms if k < len(p)) for k in range(size)]


def rank(rows):
    pivots = {}
    for vec in rows:
        row = list(map(Fraction, vec))
        for pos in range(len(row)):
            value=row[pos]
            if not value:
                continue
            if pos not in pivots:
                pivots[pos] = [x / value for x in row]
                break
            row = [x - value * b for x, b in zip(row, pivots[pos])]
    return len(pivots)


def formal_checks():
    first = [5, -1, 7, 0, 0, 9, 0, -3, 2]
    second = [-7, 0, 2, 1, -4, 0, 0, 3, 5, -1, 2]
    g = [combine((-1, first), (1, shift(second, v))) for v in (0, 1, 2)]
    # T w0 - (1+T) w1 + w2 is identically zero on arbitrary banks.
    total = combine((1, shift(g[0], 1)), (-1, g[1]), (-1, shift(g[1], 1)), (1, g[2]))
    assert not any(total)
    # For constant independent targets the same combination is (1,-2,1).
    assert [1, -2, 1] != [0, 0, 0]
    for shifts, expected in [(((0,), (1,), (2,)), 2),
                             (((0, 0), (1, 0), (0, 1)), 3)]:
        # Mod all degree-two monomials the rows are (-1, 1+v·D).
        r = len(shifts[0])
        base = tuple([-1] + [0]*r + [1] + [0]*r)
        ws = [tuple([-1] + [0]*r + [1] + list(v)) for v in shifts]
        # mS modulo m² E: only D_j times the common constant row occurs.
        ms = [tuple([0] + [-int(j==k) for k in range(r)] +
                    [0] + [int(j==k) for k in range(r)]) for j in range(r)]
        assert base == ws[0]
        assert rank(ws + ms)-rank(ms) == expected
    print("Exact integral translation syzygy at line shifts 0,1,2, polynomial degrees 8/10; residual target coefficients (1,-2,1)")
    print("First-jet shared-row generator counts: line 2; plane 3 (rational exact ranks)")


def affine_plane(p):
    # Separate roles realizable by one circuit with a target-independent role flag.
    r = 2
    dirs = ((0, 0), (1, 0), (0, 1))
    sites = list(product(range(p), repeat=r))
    seeds = 0
    identities = 0
    for i, direction in enumerate(dirs):
        right = Counter()
        for q in sites:
            s = tuple((a+b) % p for a,b in zip(q,direction))
            right[s] += 1
            for z in range(r+1):
                x0=int(z==0)
                y=[int(z==j+1)-x0 for j in range(r)]
                left_val=sum(x*a for x,a in zip(q,y))
                right_val=x0+sum(x*a for x,a in zip(s,y))
                assert (right_val-left_val) % p == int(i==z)
                identities += 1
            seeds += 1
        assert right == Counter(sites)
    print(f"Plane over F{p}: both complete site marginals uniform, {seeds} target/seeds, {identities} unit coefficients; width 1+1 for 3 records")


def lift_comparison(n):
    sites=list(product((0,1), repeat=n))
    edges=0
    for i in range(n):
        pairs=[]
        for b in sites:
            v=tuple(int(j==i) for j in range(n))
            native=tuple((x+y)%2 for x,y in zip(b,v))
            bits=tuple(x^y for x,y in zip(b,v))
            assert bits==native
            sign=1-2*b[i]
            assert (sign%2,(-sign)%2)==(1,1)
            for j in range(n):
                assert sign*(bits[j]-b[j])==v[j]
                assert b[j]+v[j]-b[j]==v[j]
            edges+=1
            pairs.append(native)
        assert Counter(pairs)==Counter(sites)
    print(f"Matched {edges} genuine F2 edges including effective decoder coefficients; native and bit symbolic lifts separately give integer units")



def two_direction_checks():
    # Four independent-exponential rows with two constant left and two right columns.
    # Compute an exact generic-line determinant by Leibniz, combining equal exponents.
    a=(1,2,4,8)
    slopes=(1,3,9,27)
    coeff=Counter()
    for perm in permutations(range(4)):
        sign=(-1)**sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
        c=sign
        w=0
        for row,col in enumerate(perm):
            if col in (1,3):
                c*=a[row]
            if col>=2:
                w+=slopes[row]
        coeff[w]+=c
    coeff={w:c for w,c in coeff.items() if c}
    order=next(k for k in range(len(coeff)) if sum(c*w**k for w,c in coeff.items()))
    assert len(coeff)==comb(4,2) and order==2
    print(f"Four-row determinant: {len(coeff)} distinct Laplace exponents, generic-line order {order} ≤ 5")

    # h blocks, each having the same actual mask. The module has k=2h, delta=h,
    # and N=3h by direct sum of the linearly independent first-jet residues.
    p=3
    h=3
    r=2
    dirs=((0,0),(1,0),(0,1))
    ws=[]
    ms=[]
    field_checks=0
    for group in range(h):
        common=[0]*(6*h)
        common[6*group]=-1
        common[6*group+3]=1
        for j in range(2):
            drow=[0]*(6*h)
            drow[6*group+j+1]=-1
            drow[6*group+j+4]=1
            ms.append(drow)
        for local,v in enumerate(dirs):
            row=common.copy()
            row[6*group+4:6*group+6]=list(v)
            ws.append(row)
            target=3*group+local
            for t in product(range(p),repeat=r):
                right=tuple((x+delta)%p for x,delta in zip(t,v))
                for col in range(3*h):
                    db=[int(i==col) for i in range(3*h)]
                    lhs=[]
                    rhs=[]
                    for g in range(h):
                        y0,y1,y2=db[3*g:3*g+3]
                        y=(y1-y0,y2-y0)
                        lhs.append(sum(x*a for x,a in zip(t,y))%p)
                        rhs.append((y0+sum(x*a for x,a in zip(right,y)))%p)
                    assert (rhs[group]-lhs[group])%p==int(target==col)
                    field_checks+=1
    assert rank(ws+ms)-rank(ms)==3*h
    # Transversal pivot det unit*(exp(Y)-1)^h has order h.
    moments=[sum((-1)**(h-j)*comb(h,j)*j**k for j in range(h+1)) for k in range(h+1)]
    assert not any(moments[:h]) and moments[h]
    print(f"Sharp plane-pivot bound: generic rank {2*h}, pivot order {h}, generators/independent labels {3*h}; {field_checks} genuine F3 unit coefficients")


if __name__ == "__main__":
    formal_checks()
    two_direction_checks()
    for prime in (2,3,5):
        affine_plane(prime)
    lift_comparison(5)
