"""Physical common-slot check for the scalar distance leaf, k=12, Q=3."""
from itertools import combinations, product
from math import comb, factorial, prod

K, ALPH = 12, 3
clique = [tuple([a]*6+[b]*6) for a,b in product(range(ALPH), repeat=2)]
data = [2,-1,5,0,3,-2,4,11,1]

def coordinate_bank(degree):
    return [(axes, symbols)
            for h in range(degree+1)
            for axes in combinations(range(K),h)
            for symbols in product(range(ALPH),repeat=h)]

def digits(x, base, count):
    out = []
    for _ in range(count):
        x,d = divmod(x,base)
        out.append(d)
    assert x == 0
    return out

def pack(v, base):
    ret = 0
    for x in reversed(v):
        ret = base*ret + x
    return ret

def source(word, cols, coeff):
    return [coeff[len(a)] if tuple(word[i] for i in a)==s else 0 for a,s in cols]

def slot_image(slot, direction):
    p, dim = 3, len(direction)
    G=3**dim
    M=1 << (G-1).bit_length()
    right=digits(slot % G,p,dim)
    states=sorted(pack([(x+j*y)%p for x,y in zip(right,direction)],p) for j in range(3))
    blocks=[[c+n*G for n in range(2) if c+n*G<M] for c in states]
    ring=[a for block in blocks for a in block]
    moved=ring[(ring.index(slot)+max(map(len,blocks)))%len(ring)]
    return moved, digits(moved%G,p,dim)

def local_color(raw,word,cols,prime):
    return sum(a for a,(ix,v) in zip(raw,cols) if tuple(word[i] for i in ix)==v)%prime

def reply(colors,limit,prime):
    # Actual nonzero entries of each physical array; omitted entries are zero.
    kept={1} if prime==2 else {0,1}
    values={}
    for word,x,c in zip(clique,data,colors):
        if c not in kept or not x:
            continue
        for sz in range(limit+1):
            for axes in combinations(range(K),sz):
                key=(c,axes,tuple(word[t] for t in axes))
                values[key]=values.get(key,0)+x
    return {k:v for k,v in values.items() if v}

def selector(j,prime):
    lim=K//prime
    pfree=factorial(lim)
    while pfree%prime==0:
        pfree//=prime
    num=prod(t*prime-j for t in range(1,lim+1))
    assert num%pfree==0
    return num//pfree

def read_weighted_color(bank,p,goal,color):
    # For a retained color, contract in the honest physical bucket order.
    seq=[selector(K-t,p) for t in range(K+1)]
    coeff=[]
    while seq:
        coeff.append(seq[0])
        seq=[v-u for u,v in zip(seq,seq[1:])]
    assert not any(coeff[K//p+1:])
    return sum(x*coeff[len(ax)] for (c,ax,sy),x in bank.items()
               if c==color and tuple(goal[i] for i in ax)==sy)

def main():
    c2,c3=coordinate_bank(1),coordinate_bank(2)
    right2=[1,1]+[0]*(len(c2)-2)
    right3=[1,1]+[0]*(len(c3)-2)
    ref=None
    distinct_left=[set(),set()]
    for goal,x_target in zip(clique,data):
        e2=source(goal,c2,[1,1])
        e3=source(goal,c3,[1,2,1])
        left2=[x^y for x,y in zip(right2,e2)]
        slot,left3=slot_image(4,e3)
        assert left3==[(x+y)%3 for x,y in zip(right3,e3)]
        distinct_left[0].add(pack(left2,2))
        distinct_left[1].add(slot)
        views=[]
        for word in clique:
            d=sum(a!=b for a,b in zip(goal,word))
            assert d%6==0
            views.append(tuple(local_color(q,word,cols,p) for q,cols,p in
                [(right2,c2,2),(left2,c2,2),(right3,c3,3),(left3,c3,3)]))
        assert views==[(0,1,2,0) if w[0]==0 else (1,0,1,2) for w in clique]
        banks=tuple(reply([v[i] for v in views],6 if i<2 else 4,2 if i<2 else 3)
                    for i in range(4))
        if ref is None:
            ref=banks
        else:
            assert ref==banks
        for p,j in [(2,0),(3,2)]:
            tcol=views[clique.index(goal)][j]
            def diff_color(c):
                return read_weighted_color(banks[j],p,goal,c)-read_weighted_color(banks[j+1],p,goal,c)
            kept=[1] if p==2 else [0,1]
            value=diff_color(tcol) if tcol in kept else -sum(diff_color(c) for c in kept)
            assert value==selector(0,p)*x_target
    assert [len(x) for x in distinct_left]==[9,9]
    print('Common nonzero raw right addresses: binary 3 and exact fair ternary slot 4.')
    print('Projected tuples independent of target on all 81 target/record pairs, varying between records: (0,1,2,0) or (1,0,1,2).')
    print('Distinct complete left queries: binary 9, ternary 9.')
    print('All four sparse physical banks identical across nine target choices for the fixed input; implicit zeros included.')
    print('Nonzero coordinates (binary right,left; ternary right,left):',*(len(b) for b in ref))
    print('Exact scaled decoding of all nine coordinates over the integers, scales:',selector(0,2),selector(0,3))

if __name__=='__main__':
    main()
