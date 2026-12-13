"""Partial diagonal powers, word relations, and a simultaneous two-site example."""
from itertools import product,permutations,combinations
from collections import Counter
from random import Random


def mul(a,b):
    z=0
    while b:
        if b&1: z ^= a
        b >>= 1
        a <<= 1
        if a&8: a ^= 11
    return z


M=[[mul(i,j) for j in range(8)] for i in range(8)]


def pw(a,k):
    v=1
    for _ in range(k): v=M[v][a]
    return v


def dot(a,b):
    z=0
    for p,q in zip(a,b): z ^= M[p][q]
    return z


def rank(vs):
    piv={}
    for x in vs:
        while x:
            i=x.bit_length()
            if i not in piv:
                piv[i]=x
                break
            x ^= piv[i]
    return len(piv)


def lds(w):
    v=[]
    for j,y in enumerate(w):
        v.append(1+max([0]+[v[i] for i in range(j) if w[i]>y]))
    return max(v,default=0)


def straightening(n,s,r):
    words=list(product(range(n),repeat=s))
    index={w:1<<i for i,w in enumerate(words)}
    alternating=[]
    for I in combinations(range(s),r+1):
        rest=sorted(set(range(s))-set(I))
        for frozen in product(range(n),repeat=len(rest)):
            for alphabet in combinations(range(n),r+1):
                w=[0]*s
                for i,z in zip(rest,frozen): w[i]=z
                row=0
                for perm in permutations(alphabet):
                    for i,z in zip(I,perm): w[i]=z
                    row ^= index[tuple(w)]
                alternating.append(row)
    size=rank(alternating)
    good=sum(lds(w)<=r for w in words)
    assert size+good==len(words)
    # Diagonal coefficients on the highest possible support.
    extra=[]
    for A in combinations(range(n),n):
        extra.append(sum(bit for w,bit in index.items() if set(w)==set(A)))
    cap=0
    while True:
        h,l=divmod(cap+1,r)
        cost=(r-l)*((1<<h)-1)+l*((2<<h)-1)
        if cost>s: break
        cap+=1
    visible=rank(alternating+extra)>size
    assert visible==(cap>=n)
    print("word test",n,s,r,"rank",size,"dual",good,"cap",cap,"full",visible)


def lagrange(S,a,y):
    num=den=1
    for c in S:
        if c!=a:
            num=M[num][y^c]
            den=M[den][a^c]
    return M[num][pw(den,6)]


def build():
    # Ternary digits give the multiplicities capped at 2.
    states={0:1}
    edges=[]
    for i in range(7):
        step=[]
        dest={}
        for v,k in states.items():
            for z in range(8):
                w=v+3**z if v//3**z%3<2 else v
                dest[w]=dest.get(w,0)+k
                step.append((v,z,w))
        edges.append(step)
        states=dest
    lists={v:tuple(a for a in range(8) if v//3**a%3==2) for v in states}
    sizes=Counter()
    for v,num in states.items():
        sizes[len(lists[v])]+=num
    assert sum(sizes.values())==8**7 and max(sizes)==3
    print("list histogram",sorted(sizes.items()),"Vandermonde dimension 3")
    weights={}
    for S in sorted(set(lists.values())):
        for a in S:
            # interpolate at 0,1,2 to obtain standard coefficients
            z,x,y=[lagrange(S,a,h) for h in (0,1,2)]
            c=M[y^z^M[2][x^z]][pw(2^4,6)]
            b=x^z^c
            weights[S,a]=(z,b,c)
            for h in S:
                assert dot((1,h,M[h][h]),(z,b,c))==(a==h)
    return edges,lists,weights


def address(i):
    return (1,i,M[i][i])


def pads(rng):
    rows=[]
    for _ in range(7):
        row=[(rng.randrange(2),rng.randrange(8)) for z in range(7)]
        row.append((sum(t for t,_ in row)%2,
                    dot([1]*7,[z for _,z in row])))
        rows.append(row)
    return rows


def vwire(a,beta,u):
    return [[(p^(z==a),q^(u if z==a else 0))
             for z,(p,q) in enumerate(row)] for row in beta]


def serialize(rows):
    # Omit the last column of each sort.
    return ''.join(format(p+2*q,'x') for row in rows for p,q in row[:-1])


def answer_right(v,tab):
    edges,lists,weights=tab
    out=[[0]*8 for _ in range(3)] # coefficients on all eight unit databases
    for b in range(8):
        vec={0:1}
        for i,es in enumerate(edges):
            scalars=[z ^ M[b][q] for q,z in v[i]]
            nxt={}
            for p,a,j in es:
                val=vec.get(p,0)
                if val and scalars[a]:
                    nxt[j]=nxt.get(j,0)^M[val][scalars[a]]
            vec=nxt
        group={}
        for z,val in vec.items():
            S=lists[z]
            group[S]=group.get(S,0)^val
        for S,val in group.items():
            for a in S:
                for j,w in enumerate(weights[S,a]):
                    out[j][a^b] ^= M[val][w]
    return out


def contract(a,reply):
    return [dot(address(a),col) for col in zip(*reply)]


def residual(a,u,right):
    return [x^(i==(a^u)) for i,x in enumerate(contract(a,right))]


def answer_left(a,beta,tab):
    base=[]
    for u in (0,1,2,4):
        right=answer_right(vwire(a,beta,u),tab)
        w=residual(a,u,right)
        if base: w=[z^t for z,t in zip(w,base[0])]
        base.append(w)
    return base


def power_test():
    for j in range(8):
        f=[pw(x,j) for x in range(8)]
        for i in [1,2,4]:
            for z in range(8):
                if z&i: f[z] ^= f[z^i]
        deg=max(z.bit_count() for z in range(8) if f[z])
        assert deg==j.bit_count()
    print("powers U^0..U^7 have degrees 0,1,1,2,1,2,2,3")


def test():
    tab=build()
    rng=Random(324)
    n=0
    for a in range(8):
        beta=pads(rng)
        left=answer_left(a,beta,tab)
        for u in range(8):
            v=vwire(a,beta,u)
            for row in v:
                assert sum(z for z,_ in row)%2 == 1
                assert dot([1]*8,[x for _,x in row])==u
            assert vwire(a,v,u)==beta
            right=answer_right(v,tab)
            laddr=(1,u&1,u>>1&1,u>>2&1)
            l=[dot(laddr,cc) for cc in zip(*left)]
            r=contract(a,right)
            assert all((z^w)==(j==(a^u)) for j,(z,w) in enumerate(zip(l,r)))
            n+=8
            if (a,u)==(3,5):
                X=[2,1,5,3,7,6,4,0]
                A=[dot(v0,X) for v0 in left]
                B=[dot(v0,X) for v0 in right]
                print("X",X,"target",a^u)
                print("L",a,serialize(beta),"->",A,"contract",dot(A,laddr))
                print("R",u,serialize(v),"->",B,"contract",dot(B,address(a)))
                assert dot(A,laddr)^dot(B,address(a))==X[a^u]
    print("unit checks",n,"raw 199+199+3*(4+3) = 419, padded 141 words = 423 bits")


if __name__=="__main__":
    for args in [(2,2,1),(2,3,1),(3,6,1),(3,7,1),(3,3,2),(3,4,2),
                 (4,5,2),(4,6,2),(4,4,3),(4,5,3)]:
        straightening(*args)
    power_test()
    test()
