"""Off-target paths on residue bins of actual endpoint histograms; no solver."""
from collections import Counter, defaultdict, deque
from check import build_seed, mkq, records, rs

def obstruction(i, mod, left, right):
    def endpoint(role, pair):
        return (role, pair[0] % mod, pair[1] % mod)
    adj = defaultdict(list)
    for z, l, r in zip(records, left, right):
        if z == i:
            continue
        x, y = endpoint(0,l), endpoint(1,r)
        adj[x].append((y,z))
        adj[y].append((x,z))
    idx = records.index(i)
    source, dest = endpoint(0,left[idx]), endpoint(1,right[idx])
    todo = deque([source])
    parent = {source: None}
    while todo:
        v = todo.popleft()
        if dest in parent:
            break
        for w,z in adj[v]:
            if w not in parent:
                parent[w] = (v,z)
                todo.append(w)
    if dest not in parent:
        return []
    path = []
    w = dest
    while w != source:
        w,z = parent[w]
        path.append(z)
    path.reverse()
    assert len(path) % 2 == 1 and i not in path
    return path

if __name__ == '__main__':
    b = build_seed()
    q = mkq(b)
    for mod in (2,3,4,5):
        counts = Counter()
        sample = None
        for i in records:
            r = mkq(b^{i})
            left = [rs(q,i,z) for z in records]
            right = [rs(r,i,z) for z in records]
            path = obstruction(i, mod, left, right)
            counts[len(path)] += 1
            if len(path) > 1 and sample is None:
                sample = (i,path)
        print('modulus',mod,'shortest off-target path length (0 means separated)', sorted(counts.items()))
        if sample:
            print('  one nonparallel path, target then ordered actual columns:',sample)
        if mod >= 3:
            assert counts[0] == 256
