"""Finite checks for ONE-CYCLE. Only Python standard-library operations."""
from collections import deque
from fractions import Fraction
from itertools import product


def project(r, h):
    return r & 1 | ((r >> h) & 1) << 1 | ((r >> (2 * h)) & 1) << 2


def parity_walk(B):
    """Start at 0 on side 0. Translation lets any single cycle start there."""
    M = 2 * B * B
    steps = (1, B, B * B)
    queue = deque([(0, 0, 0, 0)])
    seen = {(0, 0, 0)}
    while queue:
        x, side, z, d = queue.popleft()
        if x == side == 0 and z:
            return d, z
        for j, h in enumerate(steps):
            s = ((x + (-h if side else h)) % M, side ^ 1, z ^ 1 << j)
            if s not in seen:
                seen.add(s)
                queue.append((*s, d+1))
    raise AssertionError("no detecting cycle")


def trial(h):
    B, M = 1 << h, 2 << (2*h)
    directions = (1, B, B*B)
    box = [r for r in range(M) if r & ((B//2) | (B//2)*B) == 0]
    assert len(box) == M//4
    for mode in ("cyclic", "box", "digits"):
        src = box if mode == "box" else range(M)
        dst = []
        errs = []
        for j, t in enumerate(directions):
            mask = (B-1)*t if j < 2 else t
            if mode == "digits":
                img = [(r & ~mask) | ((r+t) & mask) for r in src]
            else:
                img = [(r+t) % M for r in src]
            assert len(set(img)) == len(src)
            dst.append(set(img))
            # At fixed X, appending deterministic answer bits preserves TV.
            for X in range(8):
                errs.append(Fraction(sum(
                    ((project(r,h) & X).bit_count() ^
                     (project(u,h) & X).bit_count() ^ (X >> j)) & 1
                    for r, u in zip(src,img)), len(src)))
        TV = max(Fraction(len(I-J), len(src)) for I in dst for J in dst)
        assert max(errs) == (Fraction(1,B) if mode == "cyclic" else 0)
        assert TV == (1 - Fraction(B-2,B)**2 if mode == "box" else 0)
        print("B", B, mode, "right TV", TV, "max err", max(errs))
    dist, z = parity_walk(B)
    assert (dist, z) == (2*B+2, 6)
    print("B", B, "shortest nonzero syndrome length", dist, "syndrome", z)


def two_maps():
    # Two *different* local projections. Four shifts, affine dimension 3.
    h = 9
    B, M = 1 << h, 2 << (2*h)
    targets = [(0, 7), (1, 6), (B, 5), (B*B, 3)]
    def P(r):
        return project(r,h)
    def Q(r):
        return project(r,h) ^ 7
    eps = max(Fraction(sum((P(r)^Q((r+t)%M)) != v for r in range(M)), M)
              for t,v in targets)
    d = 3
    l = 0
    while 2*eps*d*((1 << (l+1))-1) < 1:
        l += 1
    counts = {}
    for i,j,k in product(range(1 << l), repeat=d):
        u = (i+B*j+B*B*k) % M
        z = i%2 + 2*(j%2) + 4*(k%2)
        parity,c = counts.get(u,(z,0))
        assert parity == z
        counts[u] = (z,c+1)
    mx = max(c for _,c in counts.values())
    assert mx <= (1 << (l-1)) and M >= 1 << (l*d-l+1)
    print("two projections", "B", B, "error", eps, "l", l, "max fibre", mx,
          "allowed", 1 << (l-1), "bits", M.bit_length()-1, "required", l*d-l+1)


for H in (2, 3, 5):
    trial(H)
two_maps()
