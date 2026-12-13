"""Color permutations on the Lansdown census, Zenodo 8025982 (CC BY 4.0).

Run with a path to an empty or prepopulated data cache. Only the first
matrix of each source line is parsed, as integers. No GAP input is run.
"""
from pathlib import Path
from hashlib import md5
import sys
import re
import subprocess
from igraph import Graph
from sympy.combinatorics import PermutationGroup, Permutation


def data(n, size, digest, path):
    name = "SchurianSchemes"+str(n)
    f = path/name
    if not f.exists():
        url = "https://zenodo.org/api/records/8025982/files/"+name+"/content"
        path.mkdir(parents=True, exist_ok=True)
        subprocess.run(["curl", "-fsSL", "--retry", "3", "--max-time", "900",
                        "-o", str(f), url], check=True)
    assert f.stat().st_size == size
    with f.open("rb") as fi:
        check = md5()
        for buf in iter(lambda: fi.read(1 << 20), b""):
            check.update(buf)
        assert check.hexdigest() == digest
    with f.open() as fi:
        for ln in fi:
            row = list(map(int, re.findall(r"\d+", ln[:7*n*n+40])[:n*n]))
            assert len(row) == n*n and all(row[i*n+i] == 0 for i in range(n))
            k = max(row)+1
            assert 1 < k <= n and set(row[:n]) == set(range(k))
            yield row


def color_group(n, row):
    t = 2*n
    k = 1+max(row)
    base = t+k
    graph = Graph(base+n*n, [(i, n+i) for i in range(n)] +
                  [(base+x, v) for x, s in enumerate(row) for v in (x//n, n+x % n, t+s)])
    classes = [0]*n+[1]*n+[2]*k+[3]*(n*n)
    gens = graph.automorphism_group(color=classes)
    image = set()
    for a in gens:
        p = tuple(z-t for z in a[t:base])
        assert all(p[s] == row[n*a[x//n]+a[x % n]] for x, s in enumerate(row))
        image.add(p)
    image.discard(tuple(range(k)))
    if not image:
        return (1, 0, [])
    image = sorted(image)
    gp = PermutationGroup(*[Permutation(a) for a in image])
    order = gp.order()
    bound = min((order & -order).bit_length()-1, sum(len(t)//2 for t in gp.orbits()))
    return order, bound, image


def max_clique(links):
    best = 0

    def go(P, X, size):
        nonlocal best
        if not P:
            best = max(best, size)
            return
        if size+P.bit_count() <= best:
            return
        v = P | X
        pivot = score = -1
        while v:
            j = (v & -v).bit_length()-1
            t = (P & links[j]).bit_count()
            if t > score:
                pivot, score = j, t
            v &= v-1
        cand = P & ~links[pivot]
        while cand:
            a = cand & -cand
            j = a.bit_length()-1
            go(P & links[j], X & links[j], size+1)
            cand -= a
            P -= a
            X |= a
            if size+P.bit_count() <= best:
                return
    go((1 << len(links))-1, 0, 0)
    return best


def rank_two(image, order):
    gp = PermutationGroup(*[Permutation(g) for g in image])
    syl = gp.sylow_subgroup(2)
    assert syl.order() == order & -order
    T = [x for x in syl.generate_schreier_sims(af=True) if all(x[j] == i for i, j in enumerate(x))]
    adj = [0]*len(T)
    for i, a in enumerate(T):
        for j in range(i):
            b = T[j]
            if all(a[y] == b[x] for x, y in zip(a, b)):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    ans = max_clique(adj)
    assert ans & (ans-1) == 0
    return ans.bit_length()-1


def run(n, tables):
    results = []
    for number, row in enumerate(tables, 1):
        order, bound, image = color_group(n, row)
        results.append((bound, order, number, image, max(row)+1))
    biggest = max(z[1] for z in results)
    first = min(z[2] for z in results if z[1] == biggest)
    best = -1
    at = []
    nonthin = 0
    for bound, order, number, image, k in sorted(results, reverse=True):
        if bound < best:
            break
        # The bound is zero exactly for odd order. Cauchy's theorem for 1.
        rank = rank_two(image, order) if bound > 1 else bound
        assert rank <= bound
        if rank > best:
            best, at, nonthin = rank, [], 0
        if rank == best:
            at.append(number)
            nonthin += int(k < n)
    print(n, len(results), biggest, first, best, len(at), nonthin, min(at), flush=True)
    return len(results)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("python3 -B schemes.py CACHE [degrees ...]")
    source = Path(sys.argv[1])
    want = {int(v) for v in sys.argv[2:]}
    manifest = Path(__file__).with_name("schemes-manifest.txt")
    total = 0
    print("degree count max_order first_order max_2rank attain nonthin first_rank")
    for line in manifest.read_text().splitlines():
        m, size, digest = line.split()
        if not want or int(m) in want:
            total += run(int(m), data(int(m), int(size), digest, source))
    print("total", total)
    if not want:
        assert total == 24678
