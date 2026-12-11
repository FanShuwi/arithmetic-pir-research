"""Direct honest-word test of ordinary homogenization, over the Eisenstein integers."""
from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "coded"))
from ternary_check import Z, ONE, ROOTS, add, sub, mul, scl, iprod, isum


def kernel(z, x, y):
    # Homogenized 2 - 3X + 5Y² + 7X²Y.
    return isum([scl(iprod((z,z,z)),2), scl(iprod((z,z,x)),-3),
                 scl(iprod((z,y,y)),5), scl(iprod((x,x,y)),7)])


def test(b):
    phases = ((1,0),(-1,0)) if b == 2 else ROOTS
    patterns = tuple(product(range(b), repeat=2))
    selected = patterns if b == 2 else [patterns[i] for i in [0,1,3,5]]
    points = {h:add(phases[h[0]],scl(phases[h[1]],7)) for h in patterns}
    V = iprod(sub(points[y],points[x]) for x,y in combinations(selected,2))
    assert V != Z
    weights = {h:scl(iprod(sub(points[y],points[x])
                           for x,y in combinations(selected,2) if h not in (x,y)),
                     (-1)**(3-j)) for j,h in enumerate(selected)}
    s = 3 if b == 2 else 6
    masks = ((1,0),(0,1),(1,1)) if b == 2 else ((1,0),(2,0),(0,1),(0,2),(1,1),(2,2))
    parent = (1,)*s
    for i,j in patterns:
        if (i,j) != (0,0):
            label = tuple((t + i*x + j*y) % b for t,(x,y) in zip(parent,masks))
            assert label.count(0) >= 2
    lifts = 0
    for key in range(32):
        # Four word pairs in slot-major order. In binary only their first
        # coordinate is used; the second component stays zero.
        pads = [((key+13*i)%32, (3*key+7*i)%32 if b == 3 else 0) for i in range(4)]
        scalars = [v for pad in pads for v in (pad if b == 3 else (pad[0],))]
        cut = next(c for c in range(2*len(scalars)+1)
                   if all(c not in (v, (v+1)%32) for v in scalars))
        def lifted(pad, shift):
            a = (pad + shift) % 32
            out = a + 32*(a < cut)
            assert out == pad + 32*(pad < cut) + shift
            return out
        for x,y in product(range(2), repeat=2):
            values = []
            for h in patterns:
                words = []
                for j,bit in enumerate((x,y)):
                    cols = []
                    for k in range(2):
                        pad,phase = pads[2*j+k],phases[h[k]]
                        cols.append((lifted(pad[0],bit*phase[0]),
                                     lifted(pad[1],bit*phase[1]) if b==3 else 0))
                    words.append(cols)
                value = Z
                for sig in patterns:
                    q = tuple((g+t)%b for g,t in zip(h,sig))
                    if q not in weights:
                        continue
                    Y = [add(mul(phases[sig[0]],v[0]),scl(mul(phases[sig[1]],v[1]),7))
                         for v in words]
                    value = add(value,mul(weights[q],kernel(points[q],*Y)))
                values.append(value)
                lifts += 1
            # Computing on syndrome fibers divides both sides by the same
            # physical multiplicity b^(s-2), before comparing the zero coefficient.
            assert isum(values) == scl(V, len(patterns)*(2-3*x+5*y*y+7*x*x*y))
            if key == 0 and (x,y)==(1,1):
                # Check all physical non-code frequencies including the near-top ones.
                cube = list(product(range(b),repeat=s))
                def dot(t,u): return sum(v*w for v,w in zip(t,u))%b
                table = []
                for u in cube:
                    h = tuple(sum(r*g[j] for r,g in zip(u,masks))%b for j in range(2))
                    table.append(mul(phases[dot(parent,u)], values[patterns.index(h)]))
                allowed = {tuple((1+i*a+j*c)%b for a,c in masks) for i,j in patterns}
                for t in cube:
                    if t not in allowed:
                        assert isum(mul(phases[-dot(t,u)%b],v) for u,v in zip(cube,table)) == Z
    print(f"Alphabet {b}: {lifts} word/syndrome evaluations, 32 pad fixtures, four centers, full forbidden spectrum checked")


if __name__ == "__main__":
    for b in (2,3):
        test(b)
