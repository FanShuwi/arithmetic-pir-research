"""Regenerate two certificates by small binary linear systems, Python 3.10+."""
from itertools import product, combinations
from matrices import HERE, bits, orbit


def subsets(x):
    y = x
    while y:
        yield y
        y = (y-1) & x


def solve(p,q,degree,holes=0,symmetry=orbit):
    rows,cols = (1<<p)-1,(1<<q)-1
    group = []
    for rp,cp in symmetry(p,q):
        row = [sum(1<<rp[k] for k in bits(a)) for a in range(rows+1)]
        col = [sum(1<<cp[k] for k in bits(a)) for a in range(cols+1)]
        image = [[col[z] << (q*rp[k]) for z in range(cols+1)] for k in range(p)]
        group.append((row,col,image))

    def cover(e):
        a = b = 0
        for i in range(p):
            block = (e>>(q*i)) & cols
            if block:
                a |= 1<<i
            b |= block
        return a,b

    def choices(z,full):
        if z==full:
            return [0]+[1<<i for i in bits(z)]
        return [z^full] if (z^full).bit_count()==1 else []

    def moves(e):
        for r,c,images in group:
            m = sum(ls[(e>>(q*k)) & cols] for k,ls in enumerate(images))
            yield m,r,c

    cache = {}

    def canonical(e,a,b):
        if e not in cache:
            ms = list(moves(e))
            low = min(x for x,r,c in ms)
            cache[e] = low,[(r,c) for x,r,c in ms if x==low]
        low,ways = cache[e]
        aa,bb = min((r[a],c[b]) for r,c in ways)
        return low,aa,bb

    equations = {(0,rows,cols):0}
    basis = {}
    names = []
    for d in range(max(p,q)-1,degree+1):
        used = set()
        for edges in combinations([i for i in range(p*q) if not (holes>>i)&1],d):
            e = sum(1<<i for i in edges)
            if e in used:
                continue
            a,b = cover(e)
            if a.bit_count()<p-1 or b.bit_count()<q-1:
                continue
            used.update(t for t,r,c in moves(e))
            e = canonical(e,0,0)[0]
            a,b = cover(e)
            partial = [(e^j,*cover(j)) for j in subsets(e)]
            for A,B in product(choices(a,rows),choices(b,cols)):
                if canonical(e,A,B) != (e,A,B):
                    continue
                z = 0
                for M,R,C in partial:
                    # Surviving turns of (substitute, project, substitute).
                    k = C.bit_count()
                    if (A|R).bit_count()<=1 or B&C or k<=1-B.bit_count():
                        continue
                    if not B and k%2:
                        continue
                    v = canonical(M,A|R,B|C)
                    z ^= 1<<equations.setdefault(v,len(equations))
                names.append((e,A,B))
                label = 1<<(len(names)-1)
                while z:
                    i = z.bit_length()-1
                    if not i:
                        return [names[t] for t in bits(label)]
                    if i not in basis:
                        basis[i] = z,label
                        break
                    other,L = basis[i]
                    z ^= other
                    label ^= L
    raise ValueError('No certificate in search space')


if __name__=='__main__':
    for p,q,d in [(5,4,5),(6,3,6)]:
        ans = solve(p,q,d)
        payload = ''.join(f'{e} {a} {b}\n' for e,a,b in ans)
        assert payload.encode() == (HERE / f'matrix{p}{q}.txt').read_bytes()
        print('rectangle',p,q,'regenerated',len(ans),'rows, byte match')
    print('PASS')
