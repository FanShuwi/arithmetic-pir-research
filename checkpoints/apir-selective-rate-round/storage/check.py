"""Verify the tensor layout from stored auxiliary entries, including suffix axes."""
from itertools import product
from math import comb, prod


def enc(xs,b):
    top=1<<b
    m=len(xs)
    assert all(0<=x<=top for x in xs)
    if top not in xs:
        return 0,list(xs)
    j=xs.index(top)
    missing=next(x for x in range(m+1) if x not in xs)
    h=j*(m+1)+missing
    assert h<top
    return 1,[h]+[missing if x==top else x for k,x in enumerate(xs) if k!=j]


def cell(e,j,top):
    t,l=e
    if not t:
        return l[j]
    a,c=divmod(l[0],len(l)+1)
    if j==a:
        return top
    x=l[j+int(j<a)]
    return top if x==c else x


def wal(x,y):
    return (-1)**((x&y).bit_count())


def wt(x):
    return x.bit_count()


def split(u,numer,denom):
    # tau=numer/denom, integers throughout
    n=1<<u
    k=(2*numer*u+denom-1)//denom
    t=(u*(denom+2*numer))//(2*denom)
    assert k<=t
    def typ(x):
        return abs(2*wt(x)-u)*denom<=2*numer*u
    def binom(x,l):
        return comb(x,l) if x>=0 else (-1)**l*comb(-x+l-1,l)
    def poly(z):
        return (-1)**k*sum((-2)**l*binom(z-k,l) for l in range(t-k+1))
    assert all(poly(z)==(-1)**z for z in range(k,t+1))
    c=[sum((-1)**(i-j)*comb(i,j)*poly(j) for j in range(i+1))
       for i in range(t-k+1)]
    atyp=[x for x in range(n) if not typ(x)]
    low=[x for x in range(n) if wt(x)<=t-k]
    U=[[int(x==a) for a in atyp]+[wal(x,a)*typ(x) for a in atyp]+
       [c[wt(a)]*typ(x)*int((a&x)==a) for a in low] for x in range(n)]
    V=([[wal(a,y) for y in range(n)] for a in atyp]+
       [[int(y==a) for y in range(n)] for a in atyp]+
       [[typ(y)*int((a&y)==a) for y in range(n)] for a in low])
    H=[[wal(x,y) for y in range(n)] for x in range(n)]
    S=[[H[x][y]-sum(U[x][j]*V[j][y] for j in range(len(V)))
        for y in range(n)] for x in range(n)]
    for x,y in product(range(n),repeat=2):
        if S[x][y]:
            assert typ(x) and typ(y) and wt(x&y)<k
            assert wt(x^y^(n-1))*denom<6*numer*u
    return H,S,U,V


def apply_axis(db,axis,M,p):
    r=len(M[0])
    return {x[:axis]+(a,)+x[axis+1:]:
            sum(row[y]*db[x[:axis]+(y,)+x[axis+1:]] for y in range(r))%p
            for x in db if x[axis]==0 for a,row in enumerate(M)}


def q(x):
    return sum(bool((x>>j)&3) for j in range(0,x.bit_length(),2))%2


def swap(x):
    return ((x&0x55555555)<<1) | ((x&0xaaaaaaaa)>>1)


def flat(xs,widths):
    return sum(x<<sum(widths[:i]) for i,x in enumerate(xs))


def main():
    for v in product(range(17), repeat=3):
        code=enc(v,4)
        assert len(code[1])==3 and all(0<=e<16 for e in code[1])
        assert all(cell(code,j,16)==x for j,x in enumerate(v))
    print("one extra bit, length-three strings",17**3)
    p=65  # composite outer ring
    widths=[2,4,2]
    d=sum(widths)//2
    blocks=[split(u,1,8) for u in widths]
    allxy=list(product(*(range(1<<u) for u in widths)))
    db={x:(3*flat(x,widths)**2+5*flat(x,widths)+7)%64 for x in allxy}
    signed={x:(-1)**q(flat(x,widths))*val%p for x,val in db.items()}
    sketches=[]
    bad=[]
    for j,(_,S,U,V) in enumerate(blocks):
        Z=apply_axis(signed,j,V,p)
        bad.append(Z)
        for h in range(j+1,len(blocks)):
            Z=apply_axis(Z,h,blocks[h][0],p)
        sketches.append(Z)

    def at(x,stored):
        weights=[[(j,z) for j,z in enumerate(S[a]) if z] for a,(_,S,U,V) in zip(x,blocks)]
        def take(rows,arr,suffix):
            return sum(prod(e[1] for e in opt)*arr[tuple(e[0] for e in opt)+suffix]
                       for opt in product(*rows))
        value=take(weights,signed,())
        for j,(H,S,U,V) in enumerate(blocks):
            nxt=[(k,z) for k,z in enumerate(U[x[j]]) if z]
            value+=take(weights[:j]+[nxt],stored[j],x[j+1:])
        return value%p

    errors=0
    for x in allxy:
        raw=sum(wal(flat(x,widths),flat(y,widths))*v for y,v in signed.items())%p
        assert raw==at(x,sketches)
        errors+=raw!=at(x,bad)
        idx=swap(flat(x,widths))
        row=raw*pow(-2,-d,p)*(-1)**q(idx)%p
        direct=sum(v*prod(1-2*int((idx>>(2*j)&3)==(flat(y,widths)>>(2*j)&3))
                          for j in range(d)) for y,v in db.items())*pow(2,-d,p)%p
        assert row==direct
    assert errors
    print("three unequal toy axes, all",len(allxy),"requested Walsh and W rows, modulus",p)
    print("missing suffix transform fails",errors,"rows")
    # Check the same decomposition on every unit input in a small tensor.
    pair=split(2,1,8)
    H,S,U,V=pair
    assert any(value for row in S for value in row)
    assert any(value for row in U for value in row)
    for x,y in product(product(range(4),repeat=3),repeat=2):
        target=prod(H[r][c] for r,c in zip(x,y))
        a=[S[r][c] for r,c in zip(x,y)]
        b=[sum(U[r][j]*V[j][c] for j in range(len(V))) for r,c in zip(x,y)]
        assert target==prod(a)+sum(prod(a[:j])*b[j]*prod(H[x[h]][y[h]] for h in range(j+1,3))
                                    for j in range(3))
    print("all three-block telescoping unit entries",4**6)


if __name__=="__main__":
    main()
