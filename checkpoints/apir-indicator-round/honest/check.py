"""All constant-table addresses in the archived four-position-bit worked design.
Coefficients reconstructed in F9; table addresses in the exact old slot order."""
from itertools import product
from collections import Counter

def add(x,y): return (x%3+y%3)%3+3*((x//3+y//3)%3)
def sub(x,y): return (x%3-y%3)%3+3*((x//3-y//3)%3)
def mul(x,y): return ((x%3)*(y%3)-(x//3)*(y//3))%3+3*((x%3*(y//3)+x//3*(y%3))%3)
def fpow(x,n):
    r=1
    for _ in range(n):
        r=mul(x,r)
    return r

def design(lam,c):
    a=z=0
    for k,b in enumerate((1,1,3,3)):
        a=add(a,mul(b,1-(lam>>k&1)))
        z=add(z,mul(b,(c[0]-c[k+1])%3))
    xi=sub(mul(a,c[0]),z)
    inv=0
    for e in (5,7):
        inv=add(inv,mul(2,mul(fpow(a,8-e),fpow(xi,e))))
    return add(int(lam==15)*c[0],inv)%3

def rank_q(f,t):
    return sum(sum((-1)**((s&x).bit_count()) for x in range(16) if f[x]==t)!=0
               for s in range(16))
def num(vec): return sum(x*3**j for j,x in enumerate(vec))
S=3**9
M=1<<(S-1).bit_length()
def local_edges(c,i):
    digits=tuple([c[0]]+[x for val in c[1:] for x in (val,val)])
    v=[0]*9
    v[0]=1
    for j in range(4):
        v[1+2*j+(i>>j&1)]=1
    orb=[num([(x+t*y)%3 for x,y in zip(digits,v)]) for t in range(3)]
    idx=orb.index(min(orb))
    blocklen=[1+(o<M-S) for o in orb]
    ring=[u for t in range(3) for u in [(t+idx)%3]*blocklen[(t+idx)%3]]
    d=max(blocklen)
    left={ring[(k+d)%len(ring)] for k in range(len(ring)) if ring[k]==0}
    right={ring[(k-d)%len(ring)] for k in range(len(ring)) if ring[k]==0}
    assert 0 not in left|right
    return left,right

def main():
    sel=Counter()
    totals=[[0]*3 for _ in range(3)]
    best=[(0,None)]*2
    for c in product(range(3),repeat=5):
        f=[design(u,c) for u in range(16)]
        assert f[15]==c[0]
        for t in range(3):
            totals[c[0]][t]^=f.count(t)%2
        for t in (0,1):
            r=rank_q(f,t)
            if f.count(t)%2: assert r==16
            if r!=16 or c[0] not in (t,2): continue
            for side in range(2):
                k=sum((2+t-2*c[0])%3 in local_edges(c,i)[side] for i in range(16))
                sel[t,side,k]+=1
                if k>best[t][0]:
                    best[t]=(k,(c,side))
        if c[1:]==(2*c[0]%3,)*4:
            r=[rank_q(f,t) for t in range(3)]
            print('consistent',c,'class counts',[f.count(t) for t in range(3)],'Q ranks',r)
            for side in (0,1):
                print('forced 0/1 rows at side',side,[sum(c[0] in (t,2) and (2+t-2*c[0])%3 in local_edges(c,i)[side] for i in range(16)) for t in (0,1)])
    print('aggregate parities by fixed empty-table trit (rows) and tested color (cols)',totals)
    for t in (0,1,2):
        for d in range(3):
            assert totals[d][t]^int(d==t)==totals[0][t]^int(t==0)
    print('strongest individually indispensable same-side rows (count, query, side):',best)
if __name__=='__main__':
    main()
