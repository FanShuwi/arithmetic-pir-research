"""Exact tests of nomination on a fixed 4-by-4 question graph. No asymptotic inference."""
from collections import Counter
from fractions import Fraction
from itertools import product
import numpy as np
from sympy import Matrix, eye, zeros
from voltage_check import D, alpha, mul

def field_dot(x,y):
    s=0
    for a,b in zip(x,y):
        s^=mul(a,b)
    return s

def lift():
    words=list(product(D,repeat=4))
    m=0
    for d in D:
        seen=set()
        for a,row in product(D,words):
            b=a^d
            other=tuple(t^(b if a==j else 0) for j,t in enumerate(row))
            seen.add((b,other))
            for X in words:
                Ds=list(map(alpha,X))
                z=field_dot(row,Ds)
                t=field_dot(other,Ds)
                assert z^t==mul(b,Ds[a])
                m+=1
        assert seen==set(product(D,words))
    print('lift field cases',m,'right slots per colour',len(seen))

def best():
    # A name s, B name v=s+d. Both names may be relabelled arbitrarily
    # into pairs (anchor,mask). For each left assignment choose optimal right
    # labels by taking modes. Simultaneous translation sets the first mask to 0.
    z0=list(product(D,repeat=4))
    z1=list(product(D,repeat=3))
    aa=np.repeat(np.array(z0,dtype=np.int16),len(z1),axis=0)
    zz=np.tile(np.array([(0,)+z for z in z1],dtype=np.int16),(len(z0),1))
    plus=np.arange(4,dtype=np.int16)
    prod=np.array([[mul(x,y) for y in D] for x in D],dtype=np.int16)
    opt={}
    for w in product((1,2,3),repeat=4):
        values=np.take(w,aa)
        score=np.zeros(len(aa),dtype=np.int16)
        bb=[]
        for v in D:
            b=aa^plus^v
            demand=b*4+(zz^prod[values,b])
            same=(demand[:,None,:]==demand[:,:,None]).sum(axis=2)
            score+=same.max(axis=1).astype(np.int16)
            bb.append(demand[np.arange(len(aa)),same.argmax(axis=1)])
        p=score.argmax()
        left=list(zip(aa[p].tolist(),zz[p].tolist()))
        right=[divmod(int(x[p]),4) for x in bb]
        def good(s,v):
            a,z=left[s]
            b,t=right[v]
            return (a^b==s^v) and (t^z==mul(b,w[a]))
        ok={(s,v) for s,v in product(D,D) if good(s,v)}
        assert len(ok)==score[p]
        assert (len(set(w))==1)==(len(ok)==16)
        opt[w]=left,right,ok
    hist=Counter()
    for X in product(D,repeat=4):
        hist[len(opt[tuple(map(alpha,X))][2])]+=1
    print('A nominations per word after symmetry',len(aa),'histogram of optimal good pairs out of 16',sorted(hist.items()))
    print('optimal mean',Fraction(sum(s*v for s,v in hist.items()),16*256))
    return opt

def character(v,x):
    return (-1)**(int(v&x).bit_count()%2)

def overlap(opt):
    total=0
    for (la,ra,reference),(lb,rb,real) in product(opt.values(),repeat=2):
        # Only the retained edges of the first assignment are used.
        w,=[w for w,result in opt.items() if result[0] is lb]
        score=0
        for s,v in reference:
            h=la[s][0]^lb[s][0]
            if h!=ra[v][0]^rb[v][0]:
                assert (s,v) not in real
                continue
            field=lb[s][1]^rb[v][1]^mul(ra[v][0]^h,w[la[s][0]^h])
            score+=sum(character(r,field) for r in D)
        assert score==4*len(reference&real)
        total+=1
    print('joint optima checked against character expansion',total)

def grams():
    # Nonuniform target law, right site count exceeds left. Multiple
    # left rows share the same anchor and the same lookup.
    p=[1,2,4,3]
    left=[0,0,1,3]
    right=[0,1,2,3,1,2,0,3]
    # An arbitrary sparse block contraction test, before dividing by 20.
    K=Matrix(4,8,lambda s,t:p[left[s]^right[t]] if (t%4==s or (t+1)%4==s) else 0)
    # Retention could erase edges. The bound here uses only the block norms.
    ell=sum(r*r for r in p)
    # This toy has at most 2 incident entries per row and column in each block.
    # Use the conservative divisor 20 (missing transfers can be completed).
    for b in D:
        for a in D:
            C=Matrix(4,8,lambda s,t:K[s,t] if left[s]==a and right[t]==b else 0)
            assert (4*p[a^b]**2*eye(8)-C.T*C).is_positive_semidefinite
    total=0
    for r,h in product((1,2,3),D):
        summ=zeros(8)
        for a in D:
            rows=[i for i,x in enumerate(left) if x==a]
            if not rows: continue
            M=zeros(8)
            ideal=zeros(8)
            for w in D:
                def gram(w):
                    P=Matrix(len(rows),8,lambda s,v:K[rows[s],v]*character(r,mul(right[v]^h,w)))
                    return P.T*P
                G=gram(alpha(w))
                assert (4*ell*eye(8)-G).is_positive_semidefinite
                M+=G
                ideal+=gram(w)
            assert (2*ideal-M).is_positive_semidefinite
            for i,j in product(range(8),repeat=2):
                assert right[i]==right[j] or ideal[i,j]==0
            summ+=M
            total+=1
        assert (8*ell*4*eye(8)-summ).is_positive_semidefinite
    print('nonuniform repeated-anchor Gram checks',total)

if __name__=='__main__':
    lift()
    overlap(best())
    grams()
