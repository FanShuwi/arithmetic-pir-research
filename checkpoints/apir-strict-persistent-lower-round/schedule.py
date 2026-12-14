"""Two calls with feedback and rank-one differences in both raw inputs and wiring."""
from random import Random
from guards import rank


class Dual:
    def __init__(self,x,v=0):
        self.x,self.v=x%p,v%p

    def __add__(self,t):
        if isinstance(t,int): t=Dual(t)
        return Dual(self.x+t.x,self.v+t.v)

    __radd__=__add__

    def __neg__(self):
        return Dual(-self.x,-self.v)

    def __sub__(self,t):
        return self+(-t)

    def __mul__(self,t):
        if isinstance(t,int): t=Dual(t)
        return Dual(self.x*t.x,self.x*t.v+self.v*t.x)

    __rmul__=__mul__


def run(t,db,masks,target):
    # target=0: the extra raw database element.
    x0=db[0]
    q,inp,prod=[],[],[]
    leftmask=[]
    for h in range(2):
        shift=Dual(0) if h==0 else sum(prod[0][0])*sum(prod[0][1])
        base=[shift+r for r in masks[h]]
        leftmask.append(base)
        right=[z+int(target==1+h*t+j) for j,z in enumerate(base)]
        if h==1: right[1]=right[1]-x0-prod[0][1][0]
        q.append([base,right])
        ps=[]
        ab=[]
        for side in (0,1):
            raw=[db[1+h*t+j]+q[h][side][j^1] for j in range(t)]
            if h==1 and side==1:
                raw[0]=raw[0]+x0+prod[0][1][0]
            ab.append(raw)
            ps.append([a*b for a,b in zip(raw[::2],raw[1::2])])
        prod.append(ps)
        inp.append(ab)
    if target==0:
        value=x0
    else:
        h,k=divmod(target-1,t)
        value=sum(prod[h][1])-sum(prod[h][0])-leftmask[h][k^1]
    return value,inp,q


def check(t):
    n=2*t+1
    inv=pow(2,-1,p)
    Ddiff=[[int(i==t and j==0) for j in range(t)] for i in range(2*t)]
    Udiff=[[int(i==t and j==0) for j in range(n)] for i in range(2*t)]
    assert rank(Ddiff,p)==rank(Udiff,p)==1
    H=2*t+1-n
    assert H==0
    M=[]
    cases=0
    for target in range(n):
        for _ in range(4):
            masks=[[rng.randrange(p) for i in range(t)] for h in range(2)]
            db0=[Dual(0) for _ in range(n)]
            for h in range(2):
                _,inp,_=run(t,db0,masks,target)
                for j in range(t):
                    db0[1+h*t+j]=-(inp[h][0][j]+inp[h][1][j])*inv
            _,inp,_=run(t,db0,masks,target)
            assert all((a+b).x==0 for h in range(2) for a,b in zip(*inp[h]))
            M.append([inp[h][0][j^1].x for h in range(2) for j in range(t)])
            for base in (db0,[Dual(rng.randrange(p)) for _ in range(n)]):
                for j in range(n):
                    db=[Dual(v.x,int(j==k)) for k,v in enumerate(base)]
                    y,inp,q=run(t,db,masks,target)
                    assert (y.x,y.v)==(db[target].x,int(target==j))
                    if base is db0 and j:
                        for l in range(2*((j-1)//2+1)):
                            for side in (0,1):
                                assert inp[l//t][side][l%t].v==int(l==j-1)
                    cases+=1
    assert rank(M,p)==2*t
    return cases,rank(M,p)


if __name__=='__main__':
    rng=Random(1703)
    for p in (3,5,13):
        for t in (2,4,6):
            cases,dim=check(t)
            print("p,t,closed-loop derivatives,rank M",p,t,cases,dim)
