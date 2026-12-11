"""The exposed checkerboard product without cross-tag or pair coverage."""
from itertools import combinations, product

def run():
    n,k,m=14,2,2
    tags=[0,7]
    groups=[[(1,2),(3,4),(5,6)],[(8,9),(10,11),(12,13)]]
    assert n==m*(2*k+3)
    tables=[(j,) for j in range(n)]
    for group in groups:
        for j,k2 in combinations(range(3),2):
            tables.append((group[j][0],group[k2][1]))
    assert all(len(s)<=k for s in tables)
    def bit(z,j): return (z>>j)&1
    def score(z):
        residual=[sum(bit(z,t) for t in tags)-1]
        for tag,g in zip(tags,groups):
            residual += [bit(z,x)+bit(z,y)-bit(z,tag) for x,y in g]
        return sum(t*8**h for h,t in enumerate(residual))
    space=range(1<<n)
    zero={z for z in space if score(z)==0}
    fixed={z for z in space if score(z)>0}
    upper=sum(map(score,fixed))
    assert score(0)==-1
    def key(z,table):
        return sum(bit(z,j)<<p for p,j in enumerate(table))
    def hist(seed):
        out=[[0]*(1<<len(t)) for t in tables]
        for z in seed:
            for j,t in enumerate(tables):
                out[j][key(z,t)] += 1
        return tuple(tuple(v) for v in out)
    def add(first,second):
        return tuple(tuple(a+b for a,b in zip(x,y)) for x,y in zip(first,second))
    base=hist(fixed)
    faces=[]
    for tag,g in zip(tags,groups):
        f=[]
        for cell in range(8):
            z=1<<tag
            for j,(x,y) in enumerate(g):
                z |= 1<<(x if bit(cell,j) else y)
            f.append(z)
        faces.append(f)
    assert zero==set(sum(faces,[])) and len(zero)==16
    half=[[{z for a,z in enumerate(f) if a.bit_count()%2==j} for j in range(2)] for f in faces]
    variations=[half[0][a]|half[1][b] for a,b in product(range(2),repeat=2)]
    root=add(base,hist(variations[0]))
    end=add(root,hist({0}))
    for b in variations:
        assert bool(0 in b)==False
        assert sum(map(score,b|fixed))==upper
        assert hist(b|fixed)==root
        assert add(base,hist(b|{0}))==end
    for face,hs in zip(faces,half):
        # Since zero is the uniform outside-face tuple on this group's coordinates,
        # the positive-bin counts plus its tag count identify complete pair margins.
        target_counts=hist(hs[0])
        matching=[]
        for t in range(256):
            cand={z for i,z in enumerate(face) if bit(t,i)}
            if hist(cand)==target_counts:
                matching.append(cand)
        assert {frozenset(f) for f in matching}==set(map(frozenset,hs))
    even_weights = [sum(z in s or z in fixed for s in variations) for z in space]
    assert all(x%2==0 for x in even_weights)
    z1,z2=faces[0][0],faces[1][0]
    assert sum(z1 in s and z2 in s for s in variations)==1
    print(f"n={n}, N={1<<n}, {len(tables)} real names, {sum(1<<len(t) for t in tables)} cells; "
          "no name joins a tag to data, or joins the two groups")
    print("base-8 exposing score:",len(fixed),"positive records,",len(zero),"zero records, L(0) =",score(0))
    print("root seed size",len(fixed|variations[0]),"score",upper,
          "one common original-address edge, exactly 4 seed lifts")
    print("constant and all 16384 degree-one weight traces even; degree-two witness has trace 1")

if __name__=="__main__":
    run()
