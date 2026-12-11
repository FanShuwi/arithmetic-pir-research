from itertools import product
from math import prod,comb

# Use actual modular unit-shift rules and shared cut bits with a forced small
# dimension and two nontrivial late-stage dictionaries. This tests query
# geometry, not the large-N parameter generator.
n = 3
w = 18
modulus = 1 << w

def bits(x, count=n):
    return [(x >> j) & 1 for j in range(count)]

def phase(ell, u):
    if ell == 2:
        return [(1, -1)[b] for b in bits(u)]
    result = []
    powers = ((1, 0), (0, 1), (-1, -1))
    for j in range(n):
        for k in range(j + 1, n):
            for a,b in product((1,2), repeat=2):
                result.extend(powers[(a*bits(u)[j]-b*bits(u)[k]) % 3])
    return result

def simulate(ell, alpha, prev, src, dst):
    labels = bits(alpha)
    raw_layers, out = [], []
    v, v2 = phase(ell, src), phase(ell, dst)
    for t in range(2):
        if prev is None:
            layer = [modulus//2] * (len(labels)*len(v))
        else:
            layer = prev[t]
        raw = [(y-x*v[k])%modulus for y,(x,k) in zip(layer,product(labels,range(len(v))),strict=True)]
        # All legitimate masks, and the honest common cut is zero.
        assert modulus > 2*len(raw) and all(1 <= y <= modulus-2 for y in raw)
        out_layer = [(y+x*v2[k])%modulus for y,(x,k) in zip(raw,product(labels,range(len(v))),strict=True)]
        raw_layers.append(tuple(raw))
        out.append(tuple(out_layer))
        if t == 0:
            labels += [l for y in raw for l in bits(y,w)+[0]]
    return tuple(out),tuple(raw_layers)

def cycle():
    for ell in (2,3):
        _, firstseed=simulate(ell,0,None,0,0)
        start=tuple(tuple(modulus//2 for v in l) for l in firstseed)
        p=start
        left=[]
        seeds=[]
        targets=[]
        for alpha,src,dst in [(0,0,4),(1,4,0),(3,0,4),(2,4,0)]:
            left.append((src,p))
            nextp,seed=simulate(ell,alpha,p,src,dst)
            backward,again=simulate(ell,alpha,nextp,dst,src)
            assert backward==p and again==seed
            seeds.append((alpha,seed))
            targets.extend((src^alpha,dst^alpha))
            p=nextp
        assert p==start and len(set(seeds))==4 and len(set(left))==4 and sorted(targets)==list(range(8))
        print('branch, raw coordinates each stage, actual cycle vertices and edge targets:',ell,tuple(map(len,firstseed)),len(set(left)),len(set(seeds)),targets)

def all_shifts():
    for w0 in (2,3,4,5):
        for beta,alpha,u in product(range(1<<w0),range(2),range(2)):
            y=(beta+alpha*(-1)**u)%(1<<w0)
            b=y%2
            assert ((y>>1)&1) ^ ((beta>>1)&1) ^ ((1^b)*alpha) == alpha*u
    print('second bit proof including wraps:',sum(4*(1<<w0) for w0 in (2,3,4,5)),'cases')
    # For n=3, alternating parity on this honest 8-cycle is the cubic coefficient.
    allowed=[]
    for table in range(256):
        if table.bit_count()%2==0:
            allowed.append(table)
    realized=set()
    for forms in range(128):
        vals=[]
        for x in range(8):
            a,b,c=bits(x)
            vals.append(sum(v*coeff for v,coeff in zip([1,a,b,c,a*b,b*c,a*c],bits(forms,7)))%2)
        realized.add(sum(bit<<i for i,bit in enumerate(vals)))
    assert realized==set(allowed)
    print('three-bit target functions, all degree<=2, excluded:',len(realized),256-len(realized))

def signed_middle():
    count=0
    for ell in (2,3):
        for mask in range(4):
            vals=[]
            for z0,z1 in ((0,1),(1,0)):
                val=prod(((-1)**z if mask&(1<<h) else (1,ell-1)[z]) for h,z in enumerate((z0,z1)))
                vals.append(val)
            ans=vals[0]-vals[1]
            assert ans==(0,ell,-ell,0)[mask]
            count+=1
    print('signed pair source contractions:',count)
    n=5
    for ell in (2,3):
        for i,z_tail in product(range(1<<n),range(2)):
            contributions=[0]*(1<<n)
            for z_core in range(16):
                xbits=bits(z_core,4)
                def e(a,b): return int((a,b)==(0,1))-int((a,b)==(1,0))
                e0=e(*xbits[:2])*e(*xbits[2:])
                z=z_core|(z_tail<<4)
                for s in range(1<<n):
                    contributions[s]+=e0*prod(
                        ((-1)**b)*((ell-1) if t==0 else -1) if s>>j&1 else (1,ell-1)[b]
                        for j,(b,t) in enumerate(zip(bits(z,n),bits(i,n))))
            assert all(not v or 2<=s.bit_count()<=3 for s,v in enumerate(contributions))
            gx=e(*bits(i,4)[:2])*e(*bits(i,4)[2:])*int(i>>4==z_tail)
            assert sum(contributions)==ell**n*gx
    print('two-pair middle kernel integer costs:',128,'column contractions verified')

def star():
    count=0
    for ell in (2,3):
        for alpha in (0,1,2,3):
            center,seed=simulate(ell,alpha,None,0,0)
            assert all(y==modulus//2 for layer in center for y in layer)
            for u in (0,4):
                other,same=simulate(ell,alpha,center,0,u)
                assert same==seed
                back,same=simulate(ell,alpha,other,u,0)
                assert same==seed and back==center
                if ell==2 and u:
                    recovered=sum(((modulus//2-other[0][n*j+2])//2)<<j for j in range(n))
                    assert recovered==alpha
                count+=1
    print('common-star actual branch-edge checks and binary nonzero-row address recovery:',count)

def systematic():
    contracted=0
    for n0,t in ((4,1),(5,1),(6,2),(7,2)):
        good={}
        for z in product(range(2),repeat=n0):
            unmatched=[]
            pairs=[]
            for j,b in enumerate(z):
                if not b:
                    unmatched.append(j)
                elif unmatched:
                    pairs.append((unmatched.pop(),j))
            if len(pairs)>=t:
                good[z]=pairs[:t]
        R=t-1
        expected=(1<<n0)-2*sum(comb(n0,d) for d in range(R+1))-(n0-2*R-1)*comb(n0,R)
        assert len(good)==expected
        for z,pairs in good.items():
            column={}
            for rev in product(range(2),repeat=t):
                out=list(z)
                for flip,(j,k) in zip(rev,pairs):
                    if flip: out[j],out[k]=out[k],out[j]
                column[tuple(out)]=(-1)**sum(rev)
            assert min(column)==z and column[z]==1
            for ell in (2,3):
                for supp in product(range(2),repeat=n0):
                    if t<=sum(supp)<=n0-t: continue
                    val=sum(mass*prod(((-1)**b if hit else (1,ell-1)[b])
                             for hit,b in zip(supp,x)) for x,mass in column.items())
                    assert val==0
                    contracted+=1
        print('systematic exact (n,R,good,all):',n0,R,len(good),1<<n0)
    print('systematic outside-middle integer contractions:',contracted)

if __name__=='__main__':
    cycle()
    all_shifts()
    signed_middle()
    star()
    systematic()
