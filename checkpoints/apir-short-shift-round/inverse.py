"""Two private choices of a basis in F16 and a seven-bit index for each."""
from mellin import Field,xor
from itertools import product
from hashlib import sha256

K=Field(4)
M=K.m
allones=(1<<M)-1
columns=[(1,8,15,12),(1,9,13,14),(1,8,14,12),(1,9,4,14),
         (1,8,5,15),(1,2,14,8),(1,2,11,14),(1,9,12,7)]

def spaces():
    out=[]
    for mat,a in product(columns,range(1,16)):
        perm=[xor(v for j,v in enumerate(mat) if K.mul(z,a)>>j&1) for z in range(1,16)]
        assert sorted(perm)==list(range(1,16))
        coeff=[K.power(u,-1) for u in perm]
        basis=tuple(sum(((c>>j)&1)<<i for i,c in enumerate(coeff)) for j in range(4))
        words=[0]
        for b in basis:words.extend([b^x for x in words])
        assert len(set(words))==16
        out.append((basis,{v:i for i,v in enumerate(words)}))
    assert len(set(frozenset(w) for _,w in out))==len(out)==120
    return out

def plan(dictionary,x):
    C=allones^(1<<x)
    # Record both reconstruction masks at every compatible pair of queries.
    adj=[]
    for _,A in dictionary:
        edge={}
        for j,(_,B) in enumerate(dictionary):
            for w,i in A.items():
                if w^C in B:
                    edge[j]=(i,B[w^C])
                    break
        adj.append(edge)
    matched={}
    def visit(i):
        for j in adj[i]:
            if j in seen:continue
            seen.add(j)
            if j not in matched or visit(matched[j]):
                matched[j]=i
                return True
        return False
    for i in range(120):
        seen=set()
        assert visit(i)
    ret=[None]*120
    for j,i in matched.items():ret[i]=(j,*adj[i][j])
    assert sorted(z[0] for z in ret)==list(range(120))
    return ret,sum(map(len,adj))

def answer(D,upload,X,left):
    # Four binary linear forms acting on words, plus the global sum on L.
    masks=D[upload][0]+((allones,) if left else ())
    return tuple(xor(a for j,a in enumerate(X) if (w>>j)&1) for w in masks)

def contract(y,r):
    return xor(c for i,c in enumerate(y) if r>>i&1)

def test():
    D=spaces()
    db=[sha256(str(i+1).encode()).digest()[0]&7 for i in range(15)]
    count=0
    unit=tuple(1<<j for j in range(15))
    samples=0
    edges=[]
    example=None
    for x in range(15):
        P,n=plan(D,x)
        edges.append(n)
        for i,(j,w,z) in enumerate(P):
            for X in (unit,db):
                L=answer(D,i,X,True)
                R=answer(D,j,X,False)
                l=contract(L,w|16);r=contract(R,z)
                assert l^r==X[x]
                if X is unit:count+=15
                else:samples+=1
                if X is db and i==42 and x==8:
                    example=(x+1,i,j,L,R,w|16,z,l,r,l^r)
    print('15 labels, 120 queries at each site, TV=0,0 error=0')
    print('edges per target',edges)
    print('basis labels checked',count,'dense cases',samples)
    print('GF8 database',db)
    print('example (label, uploads, responses, masks, contractions, value)',example)
    for e in (1,3,4):
        raw=14+9*e
        total=2*((7+e-1)//e)+9
        print('width',e,'up=7,7 bits down=5,4 words raw',raw,'padded',total,total*e)
if __name__=='__main__':
    test()
