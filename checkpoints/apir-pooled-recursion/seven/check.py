"""Exact tensor-query, physical-row and packed-answer audit. Standard library."""
from itertools import combinations, product
from math import comb
from random import Random

PIVOT = (2, 1, 0, 1, 2, 0, 0, 0)
CUTS = [(int(r,16),int(l,16)) for r,l in [
    ("6506","1079"),("9059","4d06"),("1071","6586"),("4d86","9051"),
    ("1279","6504"),("4d04","9259"),("6584","1271"),("9251","4d84")]]
BW0 = (-5,5,-4,2)
BW1 = (-3,1)
TW = (2,-2,1)
SW = (0,-1,2)

def profile(coeff, j):
    return sum(c*comb(j,d) for d,c in enumerate(coeff))

def keys(S, degrees):
    return [u for d in degrees for u in combinations(S,d)]

def bit(q,j,i,m):
    return (q >> (1+j*m+i)) & 1

def shift(x,m):
    matched = sum(1<<(j*m+i) for j,i in enumerate(x))
    return 1 | ((((1<<(3*m))-1) ^ matched) << 1)

def packet(q,m):
    rows = [(a,i) for j in range(3) for i in range(m)
            for a,h in enumerate(PIVOT) if h==j and (a>>j)&1 == bit(q,j,i,m)]
    assert len(rows) == 4*m
    return rows

def column(q,z,m):
    pat = sum(bit(q,j,i,m)<<j for j,i in enumerate(z))
    return (q & 1)*4*m + packet(q,m).index((pat,z[PIVOT[pat]]))

def cut(q,p,x,m):
    right,left,sgn = (q,p,1) if not(q&1) else (p,q,-1)
    b = sum(bit(right,j,i,m)<<j for j,i in enumerate(x))
    return [sgn*((CUTS[b][tag]>>(2*a+int(i==x[PIVOT[a]])))&1)
            for tag,table in enumerate([right,left]) for a,i in packet(table,m)]

def suffix_keys(z, ds):
    return [tuple((h,z[h]) for h in I) for I in keys(range(3),ds)]

def contract(table, left, right, p, suffix=None):
    if p==2:
        v = 0
        for l,r in product(left,right):
            v ^= table.get((l,r),0)
        return v
    return sum(table.get((l,r,s),0) for l,r,s in product(left,right,suffix)) % 3

def symbolic():
    for j in range(8):
        assert profile(BW0,j)*int(j%2!=0) == 16*int(j==7)
        assert profile(BW1,j)*int(comb(j,3)%2!=0) == 4*int(j==7)
        assert profile(TW,j)*int((j+comb(j,2))%3!=0) == 9*int(j==7)
    for j in range(4):
        assert profile(SW,j)*int((j-1)%3!=0) == 3*int(j==3)

def profile_features(X,Z,coeff):
    zx = set(Z)
    return sum(coeff[len(k)] for k in keys(X,range(len(coeff))) if set(k)<=zx)

def z_for(x,j,s):
    return tuple(sorted(tuple(x[:j])+tuple(i for i in range(s) if i not in x)[:7-j]))

def honest_ternary_edge(t, direction, row_keys, suffix, requested_sign):
    # Full bit-slot sampler on a genuine target line, including biased state copies.
    row_id = {u:i for i,u in enumerate(row_keys)}
    sfx_id = {u:i for i,u in enumerate(suffix)}
    n = len(row_keys)**2*len(suffix)
    mod = 3**n
    width = (mod-1).bit_length()
    def num(state):
        digits = sorted((((row_id[i]*len(row_keys)+row_id[j])*len(suffix)+sfx_id[k],v)
                         for (i,j,k),v in state.items() if v),reverse=True)
        prev = n
        value = 0
        for pos,v in digits:
            value = value*pow(3,prev-pos) + v
            prev = pos
        return value*pow(3,prev)
    def add(c):
        out = t.copy()
        for key,v in direction.items():
            out[key] = (out.get(key,0)+c*v)%3
        return out
    states = [t,add(1),add(-1)]
    numbers = [num(a) for a in states]
    copies = [[v] + ([v+mod] if v+mod < 1<<width else []) for v in numbers]
    slots = [(color,slot) for color in sorted(range(3),key=numbers.__getitem__) for slot in copies[color]]
    jump = max(map(len,copies))
    selected = None
    used = set()
    for p,(src,slot) in enumerate(slots):
        dst,nxt = slots[(p+jump)%len(slots)]
        assert slot%mod == numbers[src] and nxt%mod == numbers[dst] and src!=dst
        used.add(nxt)
        eps = 1 if (dst-src)%3==1 else -1
        if eps == requested_sign and (selected is None or requested_sign==1):
            selected = states[src],states[dst]
    assert len(used)==len(slots)
    return selected

def prepare(s, m, x0, x1, x, seed, sign):
    rng = Random(seed)
    full = tuple(range(s))
    words = list(product(range(m),repeat=3))
    # Each binary tensor cell is in the public 3m-2 dimensional tagged span V.
    sol0, sol1 = keys(full,[1]), keys(full,[3])
    b = {(rng.choice(sol0),rng.choice(sol1)): shift(rng.choice(words),m)^shift(rng.choice(words),m)^shift(rng.choice(words),m)
         for _ in range(70)}
    bp = b.copy()
    for i,j in product(keys(x0,[1]),keys(x1,[3])):
        bp[i,j] = bp.get((i,j),0) ^ shift(x,m)
    # Ternary cells index singleton/pair, singleton/pair, and suffix constant/singleton.
    ts = keys(full,[1,2])
    suffix = [((h,i),) for h in range(3) for i in range(m)]
    suffix.insert(-1,())
    t = {(rng.choice(ts),rng.choice(ts),rng.choice(suffix)):rng.randrange(1,3) for _ in range(90)}
    direction = {(i,j,k):(-1 if not k else 1)
                 for i,j,k in product(keys(x0,[1,2]),keys(x1,[1,2]),suffix_keys(x,[0,1]))}
    pair = honest_ternary_edge(t,direction,ts,suffix,sign)
    assert pair is not None
    return b,bp,*pair

def run(sign, seed):
    s,m = 14,2
    x0 = tuple(range(7))
    x1 = (0,2,4,6,8,10,12)
    x = (1,0,int(sign==1))
    words = list(product(range(m),repeat=3))
    b,bp,t,tp = prepare(s,m,x0,x1,x,seed,sign)
    def bquery(q,z0,z1):
        return contract(q,keys(z0,[1]),keys(z1,[3]),2)
    def tquery(q,z0,z1,z):
        return contract(q,keys(z0,[1,2]),keys(z1,[1,2]),3,suffix_keys(z,[0,1]))
    qr,ql = [bquery(q,x0,x1) for q in [b,bp]]
    bc = cut(qr,ql,x,m)
    cr,cl = [tquery(q,x0,x1,x) for q in [t,tp]]
    assert cr!=cl
    # Row for omitted color 2 is recovered on the difference, never per-site.
    tc = [(int(c==cr)-int(2==cr)) for c in range(2)] + [0]
    hits = set()
    for j,k in product(range(8),repeat=2):
        z0,z1 = z_for(x0,j,s),z_for(x1,k,s)
        weight = profile_features(x0,z0,BW0)*profile_features(x1,z1,BW1)
        v,vp = [bquery(q,z0,z1) for q in [b,bp]]
        assert (v^vp) == (shift(x,m) if j%2 and comb(k,3)%2 else 0)
        for z in words:
            actual = weight*(bc[column(v,z,m)]-bc[column(vp,z,m)])
            target = (z0,z1,z)==(x0,x1,x)
            assert actual == 64*target
            J = sum(a==c for a,c in zip(x,z))
            w = profile_features(x0,z0,TW)*profile_features(x1,z1,TW)*profile(SW,J)
            c,cp = [tquery(q,z0,z1,z) for q in [t,tp]]
            assert (cp-c)%3 == sign*(j+comb(j,2))*(k+comb(k,2))*(J-1)%3
            assert w*(tc[c]-tc[cp]) == 243*target
            hits.add((v!=vp,c!=cp))
    assert len(hits)==4
    # Literal sparse databases: sum in the actual common physical row indices,
    # then perform the client's contraction at matching keys only.
    db = [(x0,x1,x,7)]
    for h,(j,k) in enumerate([(0,7),(7,0),(1,1),(4,3),(6,2),(5,7),(7,7),(3,7)]):
        db.append((z_for(x0,j,s),z_for(x1,k,s),words[h%8],(-1)**h*(h+2)))
    bv = [{},{}]
    tv = [{},{}]
    for z0,z1,z,value in db:
        for side,bt,tt in [(0,b,t),(1,bp,tp)]:
            slot = column(bquery(bt,z0,z1),z,m)
            for i,k in product(keys(z0,range(4)),keys(z1,range(2))):
                row = (i,k,slot)
                bv[side][row] = bv[side].get(row,0)+value
            color = tquery(tt,z0,z1,z)
            if color<2:
                for i,k,h in product(keys(z0,range(3)),keys(z1,range(3)),suffix_keys(z,[1,2])):
                    row = (i,k,h,color)
                    tv[side][row] = tv[side].get(row,0)+value
    def project_binary(bank):
        return sum(val*BW0[len(i)]*BW1[len(k)]*bc[slot] for (i,k,slot),val in bank.items()
                   if set(i)<=set(x0) and set(k)<=set(x1))
    def project_ternary(bank):
        return sum(val*TW[len(i)]*TW[len(k)]*SW[len(h)]*tc[color]
                   for (i,k,h,color),val in bank.items()
                   if set(i)<=set(x0) and set(k)<=set(x1) and all(x[a]==i for a,i in h))
    binary = project_binary(bv[0])-project_binary(bv[1])
    ternary = project_ternary(tv[0])-project_ternary(tv[1])
    target_value = sum(value for z0,z1,z,value in db if (z0,z1,z)==(x0,x1,x))
    assert binary == 64*target_value and ternary == 243*target_value
    assert 19*binary-5*ternary == target_value
    print(f"seed {seed}, ternary sign {sign:+}: 512 actual coefficient pairs; target role {(qr&1)}, colors {cr}->{cl}; 64X={binary}, 243X={ternary}, recovered {target_value}")

if __name__=="__main__":
    symbolic()
    run(-1,3853)
    run(1,91)
