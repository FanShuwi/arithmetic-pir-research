"""Genuine Boolean masks for arbitrary trit coordinates, and local compatibility tests."""
from itertools import product
from math import comb, gcd
from random import Random

def check_moments():
    # n=12, k=2, connected overlapping physical names; omit some singleton names.
    n=12; labels=range(1<<n)
    U={0,*( (1<<j)|(1<<((j+1)%n)) for j in range(n) )}
    delta=sorted({a for a in labels if any(a&u==a for u in U)},key=lambda a:(a.bit_count(),a))
    i=0x72a; forbid={i:0,27:1,50:0}
    face_pairs={}; used=set(forbid)
    for a in delta:
        sub=[x for x in range(1<<n) if x&a==x]
        ff=[]
        for outside in labels:
            if outside&a:continue
            cells=[outside|x for x in sub]
            if used.isdisjoint(cells):
                used.update(cells)
                ff.append(cells)
                if len(ff)==2:break
        assert len(ff)==2
        face_pairs[a]=ff
    def sign(a,x):return (-1)**(a.bit_count()-(x&a).bit_count())
    rng=Random(2419)
    tests=0; checks=0
    for sample in range(21):
        m={a: rng.randrange(3) if sample else 1 for a in delta}
        # Use agreement bits themselves as label coordinates; actual i agrees in every bit.
        selected={x for x,t in forbid.items() if t}
        for a,pair in face_pairs.items():
            for face in pair:
                selected.update(x for x in face if sign(a,x)<0)
        for a in delta:
            steps=(m[a]-sum((x&a)==a for x in selected))%3
            for face in face_pairs[a][:steps]:
                selected.symmetric_difference_update(face)
        for a in delta:assert m[a]==sum((x&a)==a for x in selected)%3
        assert all((x in selected)==bool(t) for x,t in forbid.items())
        # Here i in forbid tested prescribed physical bit. For the formula use target all ones:
        # it is excluded from all selected faces by this greedy placement, so insertion is honest.
        target=(1<<n)-1
        assert target not in selected
        for u in U:
            for key in labels:
                if key&u!=key:continue
                mismatch=u^key
                terms=[c for c in delta if c&mismatch==c]
                y=sum((-1)**c.bit_count()*m[key|c] for c in terms)%3
                left=sum((x&u)==key for x in selected)%3
                right=sum((x&u)==key for x in selected|{target})%3
                assert y==left and (y+(mismatch==0))%3==right
                checks+=1
        tests+=1
    print('Constructed true masks for',tests,'vectors on',len(delta),'covered moments; complete presentation checked on',checks,'left/right lookup keys; reserved faces comprise',len(used)-len(forbid),'records.')

def check_boundaries():
    # Raw expressions from archived TERNARY.md: the D=1, paired 4-test local F9 step.
    def add(x,y):return (x%3+y%3)%3+3*((x//3+y//3)%3)
    def neg(x):return (-x%3)+3*(-(x//3)%3)
    def mul(x,y):return ((x%3)*(y%3)-(x//3)*(y//3))%3+3*(((x//3)*(y%3)+(x%3)*(y//3))%3)
    def power(x,t):
        r=1
        for _ in range(t):r=mul(x,r)
        return r
    # The linear P(Y)=Y is a valid one-input gap 1 representative.
    def hc(y):
        f=[]
        for mask in range(16):
            a=0; ze=0
            for j,e in enumerate((1,1,3,3)):
                a=add(a,mul(e,1-(mask>>j&1)))
                ze=add(ze,mul(e,(y[0]-y[j+1])%3))
            # lambda_full*y0 + alpha^8*(y0-zeta/alpha), division-free.
            v=add((mask==15)*y[0],add(mul(power(a,8),y[0]),neg(mul(power(a,7),ze))))
            f.append(v%3)
        for j in range(4):
            for a in range(16):
                if a>>j&1:f[a]=(f[a]-f[a^1<<j])%3
        return f
    ct=0
    for y in product(range(3),repeat=5):
        f=hc(y);fneg=hc(tuple((-a)%3 for a in y))
        assert all((u+v)%3==0 for u,v in zip(f,fneg))
        if len(set(y))==1:assert f==[y[0]]+[0]*15
        ct+=1
    print('Archived one-input four-test homogeneous lowering: all',ct,'trit tuples verify odd coefficient functions and all three constant-tuple normalizations.')

def check_exact_scales():
    def C(x,j):
        return comb(x,j) if x>=0 else (-1)**j*comb(j-1-x,j)
    tested=0
    for gap in range(2,301):
        scales=[gap]
        x=gap
        for p in range(2,gap+1):
            if x%p:continue
            q=1
            while x%p==0:q*=p;x//=p
            val=C(gap,q)
            assert val%p
            # Actual off-targets can have negative signed encoder values.
            left=(-7,0,16,17+gap);right=(-7,0,16,17)
            assert [C(a-17,q)-C(b-17,q) for a,b in zip(left,right)]==[0,0,0,val]
            scales.append(val)
        assert gcd(*scales)==1
        tested+=1
    print('Scaled exact separator transformed for',tested,'positive target gaps, including negative off-target interpolation arguments.')

def check_outer_tags():
    n=6; J=7; U=[0,1,2,3,8,9,10,11,16,18,20,32,37]
    # Outside all free bits keep the reference label all ones.
    rows=[]; groups={}
    for u in U:
        inner=u&J;outer=u&~J
        groups.setdefault(outer,set()).update(v for v in range(1<<n) if v&inner==v)
        for key in range(1<<n):
            if key&inner!=key:continue
            rows.append([int(x&u==(outer|key)) for x in range(1<<n)])
    basis={}
    for a in rows:
        for i in range(len(a)):
            if not a[i]:continue
            if i in basis:
                c=a[i]; a=[(x-c*y)%3 for x,y in zip(a,basis[i])]
            else:
                c=pow(a[i],-1,3); basis[i]=[(c*x)%3 for x in a]; break
    dims=[len(v) for v in groups.values()]
    assert len(basis)==sum(dims)
    print('Actual visible binary table profiles:',len(rows),'key rows, rank',len(basis),'mod 3, equal to independent outer-tag dimensions',dims)

if __name__=='__main__':
    check_moments()
    check_boundaries()
    check_exact_scales()
    check_outer_tags()
