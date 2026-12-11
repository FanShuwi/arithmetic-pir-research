"""Growing graph-cut instance of the global integer erasure syndrome."""
from itertools import combinations
from check import universal_rows, decoder


def run(m):
    records = list(combinations(range(m), 2))
    n = len(records)
    cuts = [[i for i,e in enumerate(records) if len(set(e) & set(T)) == 1] for T in records]
    assert all(len(S) == 2*(m-2) for S in cuts)
    assert all(any(i in S and j in S for S in cuts) for i,j in combinations(range(n),2))
    matching = {}
    def augment(i, seen):
        for t,S in enumerate(cuts):
            if t in seen or i not in S:
                continue
            seen.add(t)
            if t not in matching or augment(matching[t], seen):
                matching[t] = i
                return True
        return False
    assert all(augment(i, set()) for i in range(n))
    C, primes = universal_rows(n, cuts)
    masks = range(1 << m)
    data = [((13*z + 2) % 19) - 9 for z in range(n)]
    colors = [[((r >> x) ^ (r >> y)) & 1 for x,y in records] for r in masks]
    replies = [[sum(entry*c*d for entry,c,d in zip(row,color,data)) for row in C] for color in colors]
    for t,(a,b) in enumerate(records):
        i,S = matching[t],cuts[t]
        D = decoder(C,S,S.index(i),primes)
        shift = (1 << a) + (1 << b)
        assert {r ^ shift for r in masks} == set(masks)
        for r in masks:
            rr = r ^ shift
            assert [j for j in range(n) if colors[r][j]!=colors[rr][j]] == S
            diff = sum(d*(l-h) for d,l,h in zip(D,replies[rr],replies[r]))
            assert diff*(colors[rr][i]-colors[r][i]) == data[i]
    print(f"K_{m}, N={n}, t={len(cuts[0])}, lengths {m},{m},{len(C)},{len(C)}; all {n*(1<<m)} true edges and integral target rows")
if __name__=='__main__':
    for m in (4,5,6,7):
        run(m)
