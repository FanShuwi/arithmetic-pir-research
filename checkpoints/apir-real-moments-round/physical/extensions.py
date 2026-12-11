"""Exhaustive small-seed checks of the two alternative-polynomial identities."""
from itertools import product
from math import prod


def chi(K, u):
    return (-1) ** ((K & u).bit_count())


def signed_combinations(n):
    for mask in range(1 << n):
        yield [int(bool(mask & (1 << j))) for j in range(n)], (-1) ** (n-mask.bit_count())


def symmetric():
    # Here m=t=3, d=2. D=7 permits real c1 and c2 terms. P agrees with the
    # Boolean product. The correction is a full cyclic orbit of length p.
    p, m, D = 3, 3, 7

    def homo(z, ys):
        v = prod(ys)
        orbit = sum((ys[j]**2-z*ys[j]) * prod(ys[k] for k in range(m) if k != j) for j in range(m))
        return (2*v*z**4 - v*v*z + orbit*z**3) % p

    def noise(u, weights, shifts):
        signs = [chi(1 << i, u) for i in range(m)]
        z = sum(a*s for a,s in zip(weights,signs)) % p
        # Each selected slot is toggled independently between two physical pad
        # vectors. Residues are always interior p-1,p,p+1. No mask is active.
        total = 0
        for active, sgn in signed_combinations(m):
            ys = [sum(w*(p+b*sh) for w,sh in zip(weights,shifts)) % p for b in active]
            total += sgn*homo(z,ys)
        return total % p

    checks = 0
    for u in range(1 << m):
        for weights in product(range(p), repeat=m):
            signs = [chi(1<<i,u) for i in range(m)]
            z = sum(a*s for a,s in zip(weights,signs)) % p
            def separated(sh, odd):
                return (noise(u,weights,sh) + (-1 if odd else 1)*noise(u,weights,[-x for x in sh])) * pow(2,-1,p) % p
            square = 0
            linear = 0
            dirs = [tuple(int(i==j) for i in range(m)) for j in range(m)]
            for i, vec in enumerate(dirs):
                linear += signs[i]*separated(vec,True)
                square += separated(vec,False)
                for j in range(i):
                    pair = [x+y for x,y in zip(vec,dirs[j])]
                    square += signs[i]*signs[j]*(separated(pair,False)-separated(vec,False)-separated(dirs[j],False))
            assert linear % p == 2*pow(z,D,p) % p
            assert square % p == -pow(z,D,p) % p
            assert (linear+square) % p == pow(z,D,p)
            checks += 1
    print(f"symmetric replacement: p=3 m=t=3 d=2, both powers active; {checks} public-vector/projection pairs, all toggles and polarizations verified")


def one_slot():
    # All 2^4 virtual sign vectors, 2^4 actual masked inputs, and all 2^3 other
    # physical mask configurations. The marked-slot projections differ from the
    # other slots; coefficients and projections can depend on public u.
    p,m,d = 3,4,3
    l = 1 << m

    def total(u, alpha, shift):
        out = 0
        for h in range(3):
            if h == 0:
                # This asymmetric first channel forces a nonzero diagonal test.
                if u != 0:
                    continue
                arrays = [[1,0,0,0] for j in range(m)]
                deg = 1
            else:
                arrays = [[(1+(j+2*h+u)*(i+1)+h*i*i) % p for i in range(m)] for j in range(m)]
                deg = [0,5,7][h]
            ys = []
            for j in range(m):
                physical = [p+(shift[i] if j == 0 else 0)+chi(1<<i,u)*alpha[j] for i in range(m)]
                ys.append(sum(a*w for a,w in zip(arrays[j],physical)) % p)
            out += (2 if h == 0 else 1)*pow(ys[0],deg,p)*prod(ys[1:])
        return out % p

    G = []
    mask_difference = []
    for u in range(l):
        line = []
        mask_difference.append(sum(wt*total(u,mask,[0]*m) for mask,wt in signed_combinations(m)) % p)
        for v in range(l):
            shift = [chi(1<<i,v) for i in range(m)]
            x = 0
            for mask,wt in signed_combinations(m-1):
                alpha = [0]+mask
                x += wt*(total(u,alpha,shift)-total(u,alpha,[0]*m))
            line.append(x % p)
        assert line[u] == mask_difference[-1]
        G.append(line)
    inv_l = pow(l,-1,p)
    high = list(range(l))
    norm = sum(mask_difference)*inv_l % p
    assert norm
    synth = 0
    for K in high:
        coeff = [sum(chi(K,v)*G[u][v] for v in range(l))*inv_l % p for u in range(l)]
        if K.bit_count()>d:
            assert not any(coeff)
        else:
            synth += sum(chi(K,u)*coeff[u] for u in range(l))*inv_l
    assert synth % p == norm
    print(f"one-slot signs: p=3 m=4 d=3; {l*l} physical mask/sign pairs and all Fourier coordinates; diagonal mean={norm}, synthesized mean={synth%p}")


if __name__ == '__main__':
    symmetric()
    one_slot()
