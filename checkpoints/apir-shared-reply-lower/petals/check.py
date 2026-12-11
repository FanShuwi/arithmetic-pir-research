"""Three eight-cycles in the actual v0.1.5 graph, no graph search."""
from itertools import combinations

GROUND = range(8)
LABELS = tuple(combinations(GROUND, 5))
PAIRS = tuple(combinations(GROUND, 2))
POWERS = tuple(3**k for k in range(len(PAIRS)))
G = 3**len(PAIRS)
TAPES = 1 << (G-1).bit_length()
CYCLES = (
    (12, 3, 16, 11, 8, 17, 2, 7),
    (11, 8, 9, 15, 4, 5, 14, 10),
    (4, 6, 13, 7, 12, 10, 9, 15),
)

def binary_mask(label):
    return sum(1 << j for j in LABELS[label])

def advance(code, label, sign):
    target = set(LABELS[label])
    value = 0
    for pair, power in zip(PAIRS, POWERS):
        digit = code // power % 3
        value += ((digit + sign * int(set(pair) <= target)) % 3)*power
    return value

def witnesses(left, right, label):
    """Check every complete fair slot giving this named ternary left address."""
    line = [left,advance(left, label, 1),advance(left, label, -1)]
    k = line.index(min(line))
    line = line[k:]+line[:k]
    groups = [[q] + ([q+G] if q+G < TAPES else []) for q in line]
    slots = [slot for group in groups for slot in group]
    jump = max(map(len, groups))
    out = []
    for j, slot in enumerate(slots):
        if slot%G == left and slots[(j+jump)%len(slots)]%G == right:
            out.append(slot)
    return out

def petal(labels):
    v = (0, 0)
    lefts, rights, edges = set(), set(), []
    for j,i in enumerate(labels):
        forwards = j % 2 == 0
        w = (v[0]^binary_mask(i), advance(v[1], i, 1 if forwards else -1))
        l,r = (v,w) if forwards else (w,v)
        seeds = witnesses(l[1],r[1],i)
        assert seeds and seeds[0] % G == l[1]
        assert l[0] ^ binary_mask(i) == r[0]
        lefts.add(l)
        rights.add(r)
        edges.append((l,r,i,seeds[0]))
        v = w
    assert v == (0,0) and len(lefts)==len(rights)==4 and len(set(labels))==8
    return lefts,rights,edges

def main():
    label_for_mask = {binary_mask(i):i for i in range(len(LABELS))}
    result = [petal(labels) for labels in CYCLES]
    all_left = set().union(*(z[0] for z in result))
    all_right = set().union(*(z[1] for z in result))
    edges = {(l,r,i) for _,_,ee in result for l,r,i,seed in ee}
    assert (len(all_left),len(all_right),len(edges)) == (10,12,24)
    for (a,b) in combinations(range(3),2):
        assert result[a][0] & result[b][0] == {(0,0)}
        assert not result[a][1] & result[b][1]
        labels = sorted(set(CYCLES[a]) & set(CYCLES[b]))
        assert labels
        print(f"cycles {a+1},{b+1}: shared labels {labels}, only shared vertex left (0,0)")
    assert not set.intersection(*(set(c) for c in CYCLES))
    induced = set()
    for l in all_left:
        for r in all_right:
            i = label_for_mask.get(l[0]^r[0])
            if i is not None and witnesses(l[1],r[1],i):
                induced.add((l,r,i))
    assert induced == edges
    print(f"induced graph: {len(all_left)} left x {len(all_right)} right named queries, {len(edges)} honest edges, {len(set.union(*(set(c) for c in CYCLES)))} labels")
    print("cycle witnesses (target, left binary seed, left ternary slot, right binary address, right ternary address)")
    for k,(_,_,ee) in enumerate(result,1):
        print(f"cycle {k}:")
        for l,r,i,seed in ee:
            print(i,l[0],seed,*r)
    # Explicitly verify max table density over all 1024*4096 endpoint pairs.
    # Choose a left table, list colors reachable at each individual right vertex,
    # and derive color unions for all right subtables by least significant bit.
    right = sorted(all_right)
    left = sorted(all_left)
    index = {v:k for k,v in enumerate(right)}
    bank = [[] for _ in left]
    for l,r,i in edges:
        bank[left.index(l)].append((index[r],1<<i))
    entries = 1 << len(right)
    previous = [j&(j-1) for j in range(entries)]
    added = [(j&(-j)).bit_length()-1 for j in range(entries)]
    sizes = [j.bit_count() for j in range(entries)]
    colors = [0]*entries
    tight = 0
    for mask in range(1<<len(left)):
        menus = [0]*len(right)
        for j, incident in enumerate(bank):
            if mask>>j & 1:
                for k, bit in incident:
                    menus[k] |= bit
        nleft = mask.bit_count()
        for rm in range(1,entries):
            col = colors[previous[rm]] | menus[added[rm]]
            colors[rm] = col
            count = col.bit_count()
            assert count <= nleft+sizes[rm]
            tight += count == nleft+sizes[rm]
    print(f"all {entries*(1<<len(left))} subtable pairs pass width one; {tight} nonempty positive tables attain equality")
    assert tight

if __name__ == "__main__":
    main()
