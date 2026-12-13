"""Full counting on permutation plans; no eigensolver."""
from collections import Counter, defaultdict
from itertools import permutations
from fractions import Fraction as Q

N = 6
plans = [(f, p) for f in permutations(range(N)) for p in (-1, 1)]
for weight in (1, 3):
    x = tuple((-1)**(i < weight) for i in range(N))
    pad = [p for f, p in plans]
    tags = [[p*x[f[z]] for f, p in plans] for z in range(N)]
    for z in range(N):
        counts = Counter((f[z], t) for (f, p), t in zip(plans, tags[z]))
        assert len(counts) == N*2 and len(set(counts.values())) == 1
        assert all(t*p == x[f[z]] for (f, p), t in zip(plans, tags[z]))
    def project(z, a):
        d = defaultdict(list)
        for s, t in zip(tags[z], a):
            d[s].append(t)
        means = {s: Q(sum(g), len(g)) for s, g in d.items()}
        return [means[s] for s in tags[z]]
    eig = Q(sum(x)**2, N)
    assert all(sum(v) == eig*p for v, p in zip(zip(*(project(z, pad) for z in range(N))), pad))
    lam = Q(eig-1, N-1)
    assert project(0, tags[1]) == [lam*d for d in tags[0]]
    assert project(1, project(0, tags[1])) != project(0, project(1, tags[1]))
    if weight == 3:
        for z in range(N):
            for y in range(N):
                if y != z:
                    counts = Counter((f[z], f[y], t) for (f, p), t in zip(plans, tags[z]))
                    assert len(counts) == N*(N-1)*2 and len(set(counts.values())) == 1
    print(f"n={N} weight={weight} plans={len(plans)} eigenvalue={eig} pair={lam} commuting=false")
