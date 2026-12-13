"""Regenerate the two tiny row identities in GROUPS. Only the standard library."""
from itertools import product
from pathlib import Path


def solve(q):
    b, d = 2*q+3, 2
    n = b+d
    M = (1<<n)-1
    lead = (M-3) | (1<<n) | (2<<(2*n))
    def rotate(r,k):
        out = 0
        for j in range(3):
            y = (r>>(n*j)) & M
            z = y >> 2
            t = ((z<<k) | (z>>(b-k))) & ((1<<b)-1)
            out |= ((y&3) | (t<<2)) << (j*n)
        return out
    def orbit(r):
        return [rotate(r,k) for k in range(b)]
    def candidates():
        yield lead
        for vs in product(range(1,8), repeat=2):
            if sum(m.bit_count() for m in vs)>3:
                continue
            base = sum(1<<(n*j+i) for i,mask in enumerate(vs) for j in range(3)
                       if mask>>j&1)
            for slots in product(range(3),repeat=b):
                if slots.count(0)+(base&M).bit_count()>=b-q:
                    continue
                r = base | sum(1<<(j*n+d+i) for i,j in enumerate(slots))
                if all(r>>(n*j)&M for j in (1,2)) and r==min(orbit(r)):
                    yield r
    names, basis, reps = {}, {}, []
    for i,m in enumerate(candidates()):
        reps.append(m)
        col = int(i==0)
        # Sum a column over its cyclic orbit. An odd group has odd
        # stabilizers. One parity coordinate per output orbit suffices.
        for j in (1,2):
            a = (m>>(j*n)) & M
            t = a
            while t:
                w = (m^(t<<(j*n))) | t
                key = min(orbit(w)), j
                col ^= 1 << names.setdefault(key,1+len(names))
                t = (t-1)&a
        path = 1<<i
        while col:
            k = col.bit_length()-1
            if k==0:
                ans = set()
                for l,rep in enumerate(reps):
                    if path>>l&1:
                        ans ^= set(orbit(rep))
                print("q",q,"columns",len(reps),"coordinates",len(names),
                      "basis",len(basis),"terms",len(ans))
                return ''.join(str(h)+'\n' for h in sorted(ans))
            if k not in basis:
                basis[k] = col,path
                break
            v,r = basis[k]
            col ^= v
            path ^= r
    raise ArithmeticError("No solution found")


if __name__ == '__main__':
    for j in (0,1):
        reconstructed = solve(j)
        assert reconstructed.encode('ascii') == Path(__file__).with_name(
            'row2'+str(j)+'.txt').read_bytes()
    print("PASS")
