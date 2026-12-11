"""Check actual column labels along residue paths at the two archived local lowerings."""
from collections import defaultdict, deque
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path


def load_archive_checker():
    for base in Path(__file__).resolve().parents:
        path = base / 'apir-char3-round' / 'codes' / 'check.py'
        if path.is_file():
            spec = spec_from_file_location('archived_native_checker', path)
            module = module_from_spec(spec)
            spec.loader.exec_module(module)
            return module
    raise RuntimeError('Run in the private archive with its native ternary checkpoint')


def path_or_cut(ordered_labels, histograms, target, modulus):
    """Return an ordered path of real other columns, or the target left component."""
    def bins(label):
        pair = histograms[label]
        return tuple((side, v[0] % modulus, v[1] % modulus) for side,v in enumerate(pair))
    start, end = bins(target)
    neighbors = defaultdict(list)
    for label in ordered_labels:
        if label != target:
            left, right = bins(label)
            neighbors[left].append((right, label))
            neighbors[right].append((left, label))
    parent = {start: None}
    queue = deque([start])
    while queue:
        v = queue.popleft()
        for w,label in neighbors[v]:
            if w not in parent:
                parent[w] = (v,label)
                queue.append(w)
    if end not in parent:
        for label in ordered_labels:
            l,r = bins(label)
            assert int(l in parent)-int(r in parent) == int(label==target)
        return [], set(parent)
    labels = []
    v = end
    while v != start:
        v,label = parent[v]
        labels.append(label)
    labels.reverse()
    v = start
    for label in labels:
        l,r = bins(label)
        assert label != target and v in (l,r)
        v = r if v == l else l
    assert v == end and len(labels) % 2 == 1
    return labels, set()


def main():
    # The actual six-bit unary algebra, with b=0 before inserting the all-ones label.
    f = load_archive_checker()
    _, derivatives = f.small_polynomial()
    def alpha(mask):
        return f.pack([2-((mask>>(2*j))&1)-((mask>>(2*j+1))&1) for j in range(3)])
    labels = range(64)
    table = {}
    for z in labels:
        d = alpha(z)
        vals = []
        for mask in labels:
            a = alpha(mask)
            v = 1
            for j,c in enumerate(derivatives[1]):
                if c and j:
                    factor = f.M[f.P[a][26-j]][f.P[d][j]]
                    v = f.A[v][f.M[factor][c * (-1)**j % 3]]
            vals.append(v % 3)
        for j in range(6):
            for m in labels:
                if (m>>j)&1:
                    vals[m] = (vals[m]-vals[m^(1<<j)]) % 3
        eligible = [vals[m] for m in labels if (m & z)==m]
        table[z] = ((0,0),(eligible.count(1),eligible.count(2)))
    for h in (3,4,5):
        path,cut = path_or_cut(labels, table, 63, h)
        print('six-bit zero-mask insertion, modulus',h,'path labels',path,'cut size',len(cut))
        assert bool(path)==(h in (4,5))
    assert table[7]==((0,0),(6,0)) and table[13]==((0,0),(1,4))
    print('all 64 integer column coefficients checked for the mod-3 cut; mod-4, mod-5 paths independently retraced')


if __name__ == '__main__':
    main()
