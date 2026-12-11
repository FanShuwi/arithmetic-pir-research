def maximum_matching(neighbors):
    owners = {}
    def augment(z, seen):
        for w in neighbors[z]:
            if w in seen:
                continue
            seen.add(w)
            if w not in owners or augment(owners[w], seen):
                owners[w]=z
                return True
        return False
    for z in range(len(neighbors)):
        augment(z,set())
    return owners


def shell(n):
    N=1<<n
    high=N-1
    neighbors=[set() for _ in range(N)]
    successes=0
    for c in range(N):
        sizes={}
        stats=[(y.bit_count(),(y^c).bit_count()) for y in range(N)]
        for pair in stats:
            sizes[pair]=sizes.get(pair,0)+1
        for z,s in enumerate(stats):
            singleton=sizes[s]==1
            assert singleton==(z in (0,high,c,high^c))
            if singleton:
                neighbors[z].add(z^c)
                successes+=1
    assert all(neighbors) and len(maximum_matching(neighbors))==4
    print(f"n={n}: all {N} fixed-right targets feasible; {successes} feasible target/center pairs; maximum reference matching 4.")


if __name__=="__main__":
    for n in [3,4,7,8]:
        shell(n)
