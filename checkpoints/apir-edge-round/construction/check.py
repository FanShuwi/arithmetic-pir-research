from itertools import combinations, product
from math import comb
from collections import defaultdict

def encode(z, cell):
    return tuple((z>>u)&1 for u in cell)

def raw(seed, labels, cells):
    tables={}
    for u in cells:
        t=defaultdict(int)
        for z,b in zip(labels,seed):
            t[encode(z,u)]+=b
        tables[u]=t
    return tables

def address(z,tables,s,p):
    return sum(row[encode(z,u)] for u,row in tables.items() if len(u)==s)%p

def reply(seedtable,labels,db,p,s,degree):
    buckets=defaultdict(int)
    for z,x in zip(labels,db):
        a=address(z,seedtable,s,p)
        for j in range((p-1).bit_length()):
            if (a>>j)&1:
                for d in range(degree+1):
                    for u in combinations(range(5),d):
                        buckets[j,u,encode(z,u)]+=x
    return buckets

def verify():
    # Five positions (two-letter blocks in the alphabet sense); six distinctly labeled records.
    labels=(0,1,7,11,13,14)
    db=(11,-8,7,0,14,-3)
    dct=tuple(u for j in (1,2) for u in combinations(range(5),j))
    # p=2 step P=2: active T=1,3,5. Target scale det = 8.
    # p=3 step Q=3: active T=2,5. Target scale det = 3.
    # (T-1)(T-3)=2*C(T,2)-3*T+3, T-2=C(T,1)-2.
    parts=[(2,1,(3,-3,2),8),(3,2,(-2,1),3)]
    writes=0
    raw_laws=[defaultdict(int) for _ in labels]
    digit_changes=defaultdict(int)
    for seed in product((0,1),repeat=len(labels)):
        left=raw(seed,labels,dct)
        for i,tgt in enumerate(labels):
            shifted=list(seed); shifted[i]^=1
            right=raw(shifted,labels,dct)
            raw_laws[i][tuple(tuple(t[encode(b,u)] for b in range(32)) for u,t in right.items())]+=1
            outputs=[]
            for p,s,coeff,scale in parts:
                lval=address(tgt,left,s,p); rval=address(tgt,right,s,p)
                bit=next(j for j in range((p-1).bit_length()) if ((rval^lval)>>j)&1)
                delta=((rval>>bit)&1)-((lval>>bit)&1)
                digit_changes[p,bit,delta]+=1
                l=reply(left,labels,db,p,s,len(coeff)-1)
                r=reply(right,labels,db,p,s,len(coeff)-1)
                y=0
                for d,c in enumerate(coeff):
                    for u in combinations(range(5),d):
                        key=(bit,u,encode(tgt,u))
                        y+=delta*c*(r[key]-l[key])
                assert y==scale*db[i]
                outputs.append(y)
            assert -outputs[0]+3*outputs[1]==db[i]
            writes+=1
    assert all(raw_laws[0]==l for l in raw_laws)
    print('5 block bits, 6 actual records; physical raw integer query: 5*2 + 10*4=50 cells')
    print(writes,'actual fair seed/target trials, two unequal native pure scales (8,3), all signed integer outputs exact')
    print('right physical query law identical at all targets; support count:',len(raw_laws[0]))
    print('selected changed bit and sign counts:',dict(sorted(digit_changes.items())))

def projective():
    # Projection onto the two singleton marginals+total of a 2x2 table.
    V=((1,0,0),(0,1,0),(0,0,1),(1,1,1))
    p=3
    # Projective feasibility equivalent to scaling V with vanishing (11) Moebius coefficient.
    valid=[]
    for w in product((1,2),repeat=4):
        if all((w[0]*V[0][j]-w[1]*V[1][j]-w[2]*V[2][j]+w[3]*V[3][j])%p==0 for j in range(3)):
            valid.append(w)
    assert (2,1,1,1) in valid and (1,1,1,1) not in valid
    seen={}
    for b in product((0,1),repeat=4):
        q=(sum(b),b[1]+b[3],b[2]+b[3])
        val=tuple(sum(a*w*v[j] for a,w,v in zip(b,valid[0],V))%p for j in range(3))
        assert q not in seen or seen[q]==val
        seen[q]=val
    print('projective-only coherent lift in singleton 2x2 marginals:',valid, 'distinct raw compressed addresses:',len(seen))

if __name__=='__main__':
    verify()
    projective()
