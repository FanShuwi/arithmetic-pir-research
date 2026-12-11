"""Exact complete-slot verification and a growing-family failure witness."""
from collections import Counter, defaultdict, deque
from itertools import product


def digits(number, p, size):
    out = []
    for _ in range(size):
        number, rem = divmod(number, p)
        out.append(rem)
    assert number == 0
    return tuple(out)


def encode(vec, p):
    result = 0
    for entry in reversed(vec):
        result = p * result + entry
    return result


def raw(a, b, coeff, p):
    return tuple(z % p for z in (*a, *b, *coeff))


def pieces(state, a, b):
    return state[:a], state[a:a+b], state[a+b:]


def multiply(st, step, p, d, e):
    a, b, c = pieces(st, d, e)
    x, y, t = pieces(step, d, e)
    return raw([v+w for v,w in zip(a,x)], [v+w for v,w in zip(b,y)],
               [c[i*e+j]+t[i*e+j]+a[i]*y[j] for i in range(d) for j in range(e)], p)


def weyl(a, b, p):
    half = (p+1)//2
    return raw(a,b,[half*u*v for u in a for v in b],p)


def image(st, u, v, p):
    a,b,c = pieces(st,len(u),len(v))
    return (sum(x*y for x,y in zip(a,u)) % p,
            sum(x*y for x,y in zip(b,v)) % p,
            sum(a*b*c[i*len(v)+j] for i,a in enumerate(u) for j,b in enumerate(v)) % p)


def orbit_slots(start, step, p, d, e, group_size, slots):
    st = start
    orbit = []
    for _ in range(p):
        orbit.append(encode(st,p))
        st = multiply(st,step,p,d,e)
    assert st == start and len(set(orbit)) == p
    index = orbit.index(min(orbit))
    orbit = orbit[index:]+orbit[:index]
    blocks = [list(range(address,slots,group_size)) for address in orbit]
    table = [slot for block in blocks for slot in block]
    return orbit,table,max(map(len,blocks))


def check_cut(left,right,target):
    adj=defaultdict(list)
    for z in range(len(left)):
        if z!=target:
            l,r=(0,left[z]),(1,right[z])
            adj[l].append(r)
            adj[r].append(l)
    root=(0,left[target])
    component={root}
    frontier=deque([root])
    while frontier:
        for nbr in adj[frontier.popleft()]:
            if nbr not in component:
                component.add(nbr)
                frontier.append(nbr)
    assert (1,right[target]) not in component
    for z in range(len(left)):
        coeff=int((0,left[z]) in component)-int((1,right[z]) in component)
        assert coeff==int(z==target)


def all_small():
    p=3
    d=e=2
    cols=list(product(range(2),repeat=2))
    group_size=p**(d+e+d*e)
    U=(group_size-1).bit_length()
    slots=1 << (U+1)
    names=[digits(i,p,8) for i in range(group_size)]
    positions=[tuple(image(st,(1,u),(1,v),p) for u,v in cols) for st in names]
    pairs=0
    for xi,(x,y) in enumerate(cols):
        target=weyl((x,1-2*x),(y,1-2*y),p)
        reached=set()
        whole=set()
        for addr,st in enumerate(names):
            if addr in reached:
                continue
            orbit,tab,jump=orbit_slots(st,target,p,d,e,group_size,slots)
            reached.update(orbit)
            for j,s in enumerate(tab):
                out=tab[(j+jump)%len(tab)]
                assert out not in whole
                whole.add(out)
                i,r=s%group_size,out%group_size
                assert i!=r
                if s==i:
                    assert names[r]==multiply(names[i],target,p,d,e)
                check_cut(positions[i],positions[r],xi)
                pairs+=1
        assert len(reached)==group_size and len(whole)==slots
    print(f"two-bit Heisenberg selector: {len(cols)} targets, {slots} fair slots each, {pairs} honest pairs")
    print(f"full right/left slot laws and {4*pairs} signed integer column identities verified; widths {U},{U},{p**3},{p**3}")


def dense_failure():
    p=11
    n=9
    d=n+1
    weights=[((3*j+1)%p,(j*j+2*j+3)%p) for j in range(n)]
    signature=lambda w: tuple(sum(x[i] for j,x in enumerate(weights) if w>>j&1)%p for i in range(2))
    seen={}
    pair=None
    for z in range(1,1<<n):
        w=signature(z)
        if w in seen:
            a,b=z&~seen[w], seen[w]&~z
            if a and b and signature(a)!=(0,0):
                pair=(a,b)
                break
        else:
            seen[w]=z
    assert pair is not None
    a,b=pair
    delta=signature(a)
    assert a&b==0 and delta==signature(b)
    target=weyl((0,*[w[0] for w in weights]),(0,*[w[1] for w in weights]),p)
    active=(a&-a).bit_length()
    mask=[0]*d
    alt=[0]*d
    mask[active],alt[active]=-delta[0],-delta[1]
    base=weyl(mask,alt,p)
    group_size=p**(2*d+d*d)
    slots=1<<((group_size-1).bit_length()+1)
    orbit,tab,jump=orbit_slots(base,target,p,d,d,group_size,slots)
    source=encode(base,p)
    first=tab.index(source)
    destination=tab[(first+jump)%len(tab)]%group_size
    other=digits(destination,p,2*d+d*d)
    assert source!=0 and other==multiply(base,target,p,d,d)
    col=lambda z:(1,*((z>>j)&1 for j in range(n)))
    db={0:1,a:-1,b:-1,a|b:1}
    for state in (base,other):
        counts=Counter()
        for z,value in db.items():
            counts[image(state,col(z),col(z),p)]+=value
        assert all(value==0 for value in counts.values())
    print(f"dense p={p}, n={n}: disjoint bit supports {a:#x} and {b:#x}, equal nonzero pair {delta}")
    print("nonzero physical first-slot edge checked; both complete projected group histograms zero over Z, target one")


def central_check():
    from fractions import Fraction
    p=11
    matrix=[[Fraction(int(j==i)-int(j==(i+1)%p))
             for j in range(p)] for i in range(p)]
    rank=0
    for col in range(p):
        pivot=next((i for i in range(rank,p) if matrix[i][col]),None)
        if pivot is None:
            continue
        matrix[pivot],matrix[rank]=matrix[rank],matrix[pivot]
        for i in range(rank+1,p):
            ratio=matrix[i][col]/matrix[rank][col]
            matrix[i]=[v-ratio*w for v,w in zip(matrix[i],matrix[rank])]
        rank+=1
    assert rank==p-1
    # Use the first slot at p=11; both score changes genuinely independent.
    d=3
    a,b=(0,1,0),(0,0,1)
    step=weyl(a,b,p)
    state=weyl((0,-1,0),(0,0,0),p)
    G=p**(d*d+2*d)
    slots=1<<((G-1).bit_length()+1)
    _,table,jump=orbit_slots(state,step,p,d,d,G,slots)
    start=encode(state,p)
    finish=table[(table.index(start)+jump)%len(table)]%G
    other=digits(finish,p,2*d+d*d)
    assert other==multiply(state,step,p,d,d)
    for q in (state,other):
        counts=Counter()
        for i,j in product(range(2),repeat=2):
            v=(1,i,j)
            counts[image(q,v,v,p)[:2]]+=(-1)**(i+j)
        assert not any(counts.values())
    print(f"p={p}: primitive integral central-shift orbit rank {rank}; abelianized true square invisible")


if __name__=='__main__':
    all_small()
    dense_failure()
    central_check()
