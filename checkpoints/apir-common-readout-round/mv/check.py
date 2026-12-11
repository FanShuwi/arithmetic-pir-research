"""Exact true-edge counterexample to scalar batching of MV root queries."""
from collections import Counter, deque
from itertools import combinations, product
from math import comb


def fair_step(q, v, p):
    dim = len(q)
    radix = p**dim
    slots = 1 << (radix - 1).bit_length()

    def number(address):
        return sum(val * p**idx for idx, val in enumerate(address))

    line = [tuple((a + t * b) % p for a, b in zip(q, v)) for t in range(p)]
    first = min(range(p), key=lambda t: number(line[t]))
    # All slots over this line grouped contiguously by state.
    ordered = []
    for t in range(p):
        x = line[(first + t) % p]
        ordered.extend((number(x) + off, x) for off in range(0, slots - number(x), radix))
    shift = max(Counter(x for _, x in ordered).values())
    start = [s for s, _ in ordered].index(number(q))
    return number(q), ordered[(start + shift) % len(ordered)][1]


def main():
    words = list(product(range(3), repeat=5))
    chars = [(j, t) for j in range(5) for t in (1, 2)]
    basis = [()] + [(c,) for c in chars] + [t for t in combinations(chars, 2) if t[0][0] != t[1][0]]
    cols = [tuple(int(all(z[j] == t for j, t in S)) for S in basis) for z in words]
    v = tuple((0, 1, 2)[len(S)] for S in basis)
    q = tuple((S[0][0] + 1) if len(S) == 1 and S[0][1] == 1 else 0 for S in basis)
    def dot(x, y):
        return sum(a * b for a, b in zip(x, y)) % 6
    for z, u in zip(words, cols):
        h = sum(t != 0 for t in z)
        assert dot(v, u) % 2 == int(h % 2 != 0)
        assert dot(v, u) % 3 == int(h % 3 != 0)
    actual = []
    for p in (2, 3):
        q0 = tuple(t % p for t in q)
        vp = tuple(t % p for t in v)
        raw, other = fair_step(q0, vp, p)
        lam = next(t for t in range(1, p) if all((a + t*b) % p == c for a,b,c in zip(q0,vp,other)))
        print(f"p={p}, left raw slot={raw}, shift scalar={lam}")
        actual.append(lam)
    lam = next(t for t in (1,5) if (t % 2, t % 3) == tuple(actual))
    r = tuple((a+lam*b) % 6 for a,b in zip(q,v))
    print(f"records={len(words)}, coordinates={len(basis)}, CRT shift={lam}")
    left = [dot(q,u) for u in cols]
    right = [dot(r,u) for u in cols]
    target = 0
    L = (0,left[target])
    R = (1,right[target])
    edges = {}
    for j,(l,h) in enumerate(zip(left,right)):
        if j != target:
            edges.setdefault((0,l),[]).append(((1,h),j))
            edges.setdefault((1,h),[]).append(((0,l),j))
    parent = {L:None}
    stack = deque([L])
    while R not in parent and stack:
        src = stack.popleft()
        for nxt,j in edges.get(src,[]):
            if nxt not in parent:
                parent[nxt] = (src,j)
                stack.append(nxt)
    assert R in parent
    path = []
    t = R
    while t != L:
        t,j = parent[t]
        path.append(j)
    path.reverse()
    db = {target:1}
    for t,j in enumerate(path):
        db[j] = (-1)**(t+1)
    for colors in (left,right):
        for c in range(6):
            bucket = [0]*6
            for j,val in db.items():
                bucket[(c*colors[j]) % 6] += val
            assert bucket == [0]*6
    for j,val in sorted(db.items()):
        print(f"{words[j]}  {val:+}  L={left[j]} R={right[j]}")
    print("integer zero histograms for both sites and every scalar, target=1")
    # A unimodular transvection-mask example: start with I and replace the
    # first nonempty-monomial row (coefficient 1 in q) by q + e_empty.
    # Its first projection has Qu_i=1; the second is the unchanged row for
    # the indicator of digit 2 at axis zero and has Qu_i=0.
    assert basis[0] == () and basis[1] == ((0,1),) and q[1] == 1
    assert basis[2] == ((0,2),)
    for unit in (1,5):
        for col in (1,2):
            for side in (0,1):
                bins = [0]*6
                for j, val in db.items():
                    u = cols[j]
                    base = (dot(q,u) + u[0]) if col == 1 else u[2]
                    target_proj = int(col == 1)
                    addr = (base + side*unit*dot(v,u)*target_proj) % 6
                    bins[addr] += val
                assert not any(bins)
    print("invertible transvection mask: two whole-database projections per side, both CRT units, integer collision")
    # Exhaust the full 2x2 matrix mask over Z/4. Use Gaussian integer
    # pairs for fourth roots so the sum of squared norms stays exact.
    roots4 = ((1,0),(0,1),(-1,0),(0,-1))
    support = ((1,0),(0,1),(1,1))
    frequencies = ((0,0),(1,0),(0,1),(2,1))
    norm_sum = 0
    for w,x,y,z in product(range(4), repeat=4):
        samples = [(w*u+x*v, y*u+z*v) for u,v in support]
        for f in frequencies:
            for g in frequencies:
                if f == g:
                    continue
                vals = [roots4[((f[0]-g[0])*A+(f[1]-g[1])*B) % 4] for A,B in samples]
                norm_sum += sum(r for r,_ in vals)**2 + sum(i for _,i in vals)**2
    assert norm_sum == 4**4 * len(support) * len(frequencies)*(len(frequencies)-1)
    print("exact Fourier Gram second moment for all 256 matrices over Z/4: 4")
    for D in range(2,80):
        from math import lcm
        J = lcm(*range(1,D+1))
        assert all(J % comb(D,t) == 0 for t in range(D+1))
    print("lcm divisibility sanity check: D=2..79")


if __name__ == "__main__":
    main()
