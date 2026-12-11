"""One deterministic dyadic-box calibration on actual Boolean seeds. Standard library."""

N_BITS = 13
N = 1 << N_BITS
# The small dictionary contains every singleton name plus one two-bit name.
NAMES = [1 << j for j in range(N_BITS)] + [3]
DELTA = sorted({part for name in NAMES for part in range(name + 1) if part & ~name == 0},
               key=lambda part: (part.bit_count(), part))
R = len(DELTA)
M = 1 << R.bit_length()
CELLS = [(name, key) for name in NAMES for key in range(name + 1) if key & ~name == 0]

def submasks(mask):
    sub = mask
    while True:
        yield sub
        if not sub:
            return
        sub = (sub - 1) & mask

def capacities():
    return {0:M+1, 1:2*(M+1), 2:6*(M+1)}

def coord(x):
    return [int(a & x == a) for a in DELTA]

def counts(mask):
    moment = [0] * R
    raw = [0] * len(CELLS)
    for x,active in enumerate(mask):
        if active:
            for i,a in enumerate(DELTA):
                moment[i] += int(a & x == a)
            for j,(name,key) in enumerate(CELLS):
                raw[j] += int(x & name == key)
    return moment, raw

def phi(moment):
    indexed = dict(zip(DELTA,moment))
    return [sum((-1)**b.bit_count()*indexed[key|b] for b in submasks(name^key))
            for name,key in CELLS]

def build_center():
    caps = capacities()
    base = bytearray(z.bit_count() % 2 for z in range(N))
    occupied = set()
    faces = {}
    for a in reversed(DELTA):
        dim = a.bit_count()
        candidates = (x for x in range(N) if x & a == 0)
        for sign in (1,-1):
            reserve = faces[a,sign] = []
            for _ in range(caps[dim] + 1):
                for anchor in candidates:
                    face = tuple(anchor|s for s in submasks(a))
                    if occupied.isdisjoint(face):
                        break
                else:
                    raise AssertionError("could not reserve the next face")
                for z in face:
                    coeff = (-1)**(dim - (z&a).bit_count())
                    base[z] = int(coeff*sign < 0)
                reserve.append(face)
                occupied.update(face)
    return base,faces

BASE,FACES = build_center()
CENTER,RAW = counts(BASE)
assert RAW == phi(CENTER)

def witness(t, target, prescribed_bit):
    assert len(t)==R and all(0<=j<=M for j in t)
    b=BASE.copy()
    err = [(prescribed_bit-int(b[target]))*v for v in coord(target)]
    b[target]=prescribed_bit
    for j,a in enumerate(DELTA):
        n = t[j]-err[j]
        assert abs(n)<=capacities()[a.bit_count()]
        if not n:
            continue
        sign=1 if n>0 else -1
        available=(f for f in FACES[a,sign] if target not in f)
        for _ in range(abs(n)):
            f=next(available)
            anchor=f[-1]  # submasks() ends at zero
            for v in f:
                b[v]^=1
            for k,c in enumerate(DELTA):
                if a&c==a and (c^a)&anchor==c^a:
                    err[k]+=sign
    assert err==list(t) and b[target]==prescribed_bit
    h,q=counts(b)
    assert h==[s+z for s,z in zip(CENTER,t)] and q==phi(h)
    return b,q

def cuts(x,target):
    v=coord(target)
    z=tuple((u+e)%M for u,e in zip(x,v))
    for c in range(R+1):
        lo=tuple((u+c)%M for u in x)
        hi=tuple((u+c)%M for u in z)
        if all(h==l+e for l,h,e in zip(lo,hi,v)):
            yield c,lo,hi

def run():
    assert R==15 and M==16
    half_counts = [1 << (N_BITS - name.bit_count() - 1) for name, _ in CELLS]
    _, base_cells = counts(BASE)
    error = max(abs(x-y) for x,y in zip(base_cells,half_counts))
    assert all(0 < x < 2*y for x,y in zip(base_cells,half_counts))
    print(f'Global checkerboard centre: largest raw-cell deviation from half capacity {error}.')
    # Steer the root to a pre-existing point (possible signs and both chessboard colors).
    rs=FACES[3,1][0]
    ls=FACES[3,-1][0]
    alternating=tuple((3*j+1)%M for j in range(R))
    prescribed=0
    for l,t in enumerate(((0,)*R,(M,)*R,alternating)):
        for target in (rs[0],rs[1],ls[0],ls[1]):
            lo,q=witness(t,target,l%2)
            step=1-2*(l%2)
            lo[target]^=1
            h2,q2=counts(lo)
            assert [v-u for u,v in zip(q,q2)]==[step*int(target&name==key) for name,key in CELLS]
            assert [v-u for u,v in zip(CENTER,h2)]==[a+step*d for a,d in zip(t,coord(target))]
            prescribed+=1
    print(f'Physical n={N_BITS}, N={N}; {len(NAMES)} table names, {len(CELLS)} true cells, r={R}, m={M}.')
    print(f'Reserved {sum(map(len,FACES.values()))} disjoint faces, {sum(len(f) for pool in FACES.values() for f in pool)} distinct vertices. Verified {prescribed} boundary and locked-face lifts by full physical counting.')
    all_ones=N-1
    torus_x=tuple(M-1-j for j in range(R))
    meet=list(cuts(torus_x,all_ones))
    assert [cc for cc,_,_ in meet]==[R]
    _,low,high=meet[0]
    b,raw0=witness(low,all_ones,0)
    b[all_ones]^=1
    hhigh,raw1=counts(b)
    assert raw1==phi([v+w for v,w in zip(CENTER,high)]) and raw0==phi([v+w for v,w in zip(CENTER,low)])
    b2,raw1p=witness(high,all_ones,1)
    assert raw1p==raw1
    b2[all_ones]^=1
    assert counts(b2)[1]==raw0
    print(f'All-ones target: among {R+1} scalar cuts only cut {R} works; both oriented true toggle edges verified in all {len(CELLS)} raw cells.')
    # Role switching in the reverse reduction, tracked physically rather than by re-labelling both endpoints.
    v=coord(all_ones)
    torus_hi=tuple((x+vi)%M for x,vi in zip(torus_x,v))
    assert tuple((x-vi)%M for x,vi in zip(torus_hi,v))==torus_x
    assert any(y<x for x,y in zip(torus_x,torus_hi)) and any(y>x for x,y in zip(torus_x,torus_hi))
    print('Mixed wrap in the original torus coordinate representatives and both conditional target bits checked.')
    # Actual integer endpoints enter the reverse map: decode moments using just one of the
    # stored key tables, reduce mod M, then choose the two *torus roles* by the flip sign.
    def torus_addr(raw):
        address=[]
        for a in DELTA:
            parent=next(u for u in NAMES if a&u==a)
            address.append(sum(k for (name,key),k in zip(CELLS,raw) if name==parent and a&key==a)%M)
        return tuple(address)
    lower_t=tuple((M-1-(j%3)-CENTER[j])%M for j in range(R))
    b,raw_lower=witness(lower_t,all_ones,0)
    b[all_ones]^=1
    _,raw_upper=counts(b)
    for first,second,eps in ((raw_lower,raw_upper,1),(raw_upper,raw_lower,-1)):
        x,z=torus_addr(first),torus_addr(second)
        assert all((xi+eps*vi)%M==zi for xi,zi,vi in zip(x,z,v))
        assert any(xi<zi for xi,zi in zip(x,z)) and any(xi>zi for xi,zi in zip(x,z))
        tleft,tright=(x,z) if eps==1 else (z,x)
        assert all((xi+vi)%M==zi for xi,zi,vi in zip(tleft,tright,v))
    print('Reverse simulation read the physical key tables alone on a separate true mixed-wrap edge; both role orders verified.')

if __name__=='__main__':
    run()
