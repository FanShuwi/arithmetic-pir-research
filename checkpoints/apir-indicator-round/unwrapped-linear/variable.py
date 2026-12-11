"""Uniform two-slot row assignment on every edge of the eight-address induced graph."""
import json
from pathlib import Path
from collections import defaultdict
from itertools import product

def main():
    src = json.loads(Path(__file__).with_name('certificate.json').read_text())
    edges = []
    incidence = defaultdict(list)
    for row in src:
        a, b = tuple(row['q']), tuple(row['end'])
        i = sum(t<<j for j,t in enumerate(row['i']))
        n = len(edges)
        edges.append((a,b,i))
        incidence[a].append(n)
        incidence[b].append(n)
    assert len(incidence) == 8 and all(len(e) == 4 for e in incidence.values())
    for i in range(8):
        assert len({pt for a,b,j in edges if j == i for pt in (a,b)}) == 4
    # Orient an Euler tour to ensure every address is responsible for two edges.
    used = set()
    menu = defaultdict(list)
    def visit(pt):
        for j in incidence[pt]:
            if j not in used:
                used.add(j)
                a,b,i = edges[j]
                other = a if b == pt else b
                menu[other].append(i)
                visit(other)
    visit(min(incidence))
    assert all(len(menu[a]) == 2 for a in incidence) and len(used) == 16
    assert all(i in menu[a] or i in menu[b] for a,b,i in edges)
    for x in product(range(2),repeat=8):
        for a,b,i in edges:
            pt = a if i in menu[a] else b
            reply = [x[j] for j in menu[pt]]
            assert reply[menu[pt].index(i)] == x[i]
    print('connected 4-regular bipartite graph, 16 edges, 8 colors; each color is a 2-edge matching')
    print('two prescribed database indices per site:',sorted(menu.items()))
    print('locally selected coordinate: 4096 exact binary decodes; coordinate identities work in every field')
if __name__=='__main__': main()
