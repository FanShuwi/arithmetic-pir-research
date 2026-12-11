"""Two independent true minimal checkerboards inside all 28 pair tables."""
from itertools import combinations,product


def margin(name, selected):
    return tuple(sum(z & name == key for z in selected)
                 for key in range(256) if key & ~name == 0)


def run():
    # Data bits 0..2 and 3..5; the two binary tag bits are 6,7.
    n=8
    labels=range(1<<n)
    tables=[(1<<i)|(1<<j) for i,j in combinations(range(n),2)]
    groups=[(0,1,2),(3,4,5)]
    faces=[]
    halves=[]
    for j,group in enumerate(groups):
        tag=1<<(6+j)
        elems=[tag+sum(((v>>k)&1)<<b for k,b in enumerate(group)) for v in range(8)]
        faces.append(elems)
        halves.append([{z for v,z in enumerate(elems) if v.bit_count()%2==d} for d in (0,1)])
    def q(seed):
        return tuple(margin(name,seed) for name in tables)
    seeds=[halves[0][x]|halves[1][y] for x,y in product(range(2),repeat=2)]
    root=q(seeds[0])
    assert all(q(seed)==root for seed in seeds)
    # Identify records compatible with the zero cell constraints and one-hot tag mass.
    for z in labels:
        pair_ok=all(margin(name,{z})[k]==0 or root[j][k]>0
                    for j,name in enumerate(tables) for k in range(4))
        tag_ok=((z>>6)&3).bit_count()==1
        assert (pair_ok and tag_ok)==any(z in f for f in faces)
    # Recover each face fiber from its true count and its proper nonempty margins.
    for j,f in enumerate(faces):
        group=groups[j]
        proper=[sum(1<<b for b in sub) for h in range(1,3) for sub in combinations(group,h)]
        def vals(s):
            return (len(s),)+tuple(sum((z&u)==u for z in s) for u in proper)
        good=[]
        for mask in range(1<<len(f)):
            s={z for b,z in enumerate(f) if (mask>>b)&1}
            if vals(s)==vals(halves[j][0]):
                good.append(s)
        assert good==halves[j] or good==halves[j][::-1]
    target=0
    assert all(target not in b for b in seeds)
    other=q(seeds[0]|{target})
    assert all(q(b|{target})==other for b in seeds)
    assert all(sum(z in b for b in seeds)%2==0 for z in labels)
    assert len(seeds)%2==0
    z0,z1=faces[0][0],faces[1][0]
    assert sum(z0 in b and z1 in b for b in seeds)%2==1
    print("N=256; complete 28 two-bit tables; 112 count entries")
    print("4 lifts of the same edge, separately certified by both 256-case face enumerations")
    print("all 257 degree <=1 basis weights have even scale; one degree 2 scale is exactly 1")
    # Independent count for fixed tilts on parallel minimal faces (same target excluded).
    S=7
    partitions=[set(z for z in labels if (z & ~S)==t) for t in range(0,256,8)]
    target=0
    certified=0
    for F in partitions[1:]:
        halvesF=[{z for z in F if (z&S).bit_count()%2==t} for t in range(2)]
        hi=[set(labels)-part for part in halvesF]
        lo=[b-{target} for b in hi]
        assert q(hi[0])==q(hi[1]) and q(lo[0])==q(lo[1])
        hits={next(iter(F))}
        assert sum(not (b&hits) for b in lo)==1
        for x in set(labels)-F-{target}:
            assert sum(x not in b for b in lo)==0
        certified+=1
    print(f"{certified} disjoint parallel checkerboard edges at the same target: "
          "a fixed product weight can give odd scale on at most one")

if __name__=="__main__":
    run()
