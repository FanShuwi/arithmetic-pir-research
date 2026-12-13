"""Finite checks of the FOREST sampling recursion, Python 3 stdlib.
The unrestricted correction is evaluated as a black box at actual seed pairs.
Small tests, not an asymptotic certificate or a competitive finite PIR.
"""
from collections import Counter, defaultdict
from itertools import product
from random import Random
from math import prod


class Forest:
    def __init__(self, n, nodes, modulus=11):
        self.n = n
        self.nodes = nodes
        self.m = n+len(nodes)
        self.modulus = modulus
        self.parent = [None]*n
        self.stage = [0]*n
        self.index = [None]*n
        self.q = [2]*n
        self.g = [None]*n
        self.child = [[] for _ in range(self.m)]
        self.sz = [1]*self.m
        self.packet = defaultdict(list)
        for v,(par,s,i,k,f) in enumerate(nodes,n):
            assert 0 <= par < v and self.stage[par] < s
            assert 0 <= i < n and k>1
            self.parent.append(par)
            self.stage.append(s)
            self.packet[s].append(v)
            self.index.append(i)
            self.q.append(k)
            self.g.append(f)
            self.child[par].append(v)
        for v in reversed(range(n,self.m)):
            self.sz[self.parent[v]]+=self.sz[v]
        for g in self.child:
            g.sort(key=lambda w:(-self.sz[w],w))

    def inc(self,r,v):
        return self.g[v](r[self.parent[v]]) % self.q[v]

    def sign(self,u,v):
        return 1 - 2*((u>>self.index[v]) & 1)

    def change(self,r,v,inc):
        return r[:v]+((r[v]+inc)%self.q[v],)+r[v+1:]

    def visible(self,r,u):
        return (None,)*self.n+tuple((r[v]+self.sign(u,v)*self.inc(r,v))%self.q[v]
                                     for v in range(self.n,self.m))

    def label(self,r,u):
        return u^sum(r[i]<<i for i in range(self.n))

    def fixed(self,V,s,X,u):
        # Joint nonlinear computation within one stage. All bits of the
        # database can be used. These are intentionally not termwise linear.
        a = (1+u+s)%self.modulus
        for j in self.packet[s]:
            idx=(u+j+V[j])%len(X)
            a=(a*(1+V[j])+V[j]*V[j]+X[idx]*(2*j+V[j]))%self.modulus
        return (a+X[a%len(X)]*X[(a+u)%len(X)])%self.modulus

    def right(self,r,u,X):
        # This valid (large) correction can be sent for all u, and a
        # nonlinear encoding of that vector would have the same properties.
        V=self.visible(r,u)
        return (X[self.label(r,u)]-sum(self.fixed(V,s,X,u) for s in self.packet))%self.modulus

    def audit(self,root,base,u,X,freq,stat):
        delta=self.change(base,root,1)
        def step(v,z,zp,free):
            assert all(z[t]==zp[t] for t in range(self.m) if t!=v)
            if v<self.n:
                expected=X[self.label(zp,u)]-X[self.label(z,u)]
            else:
                expected=self.fixed(self.visible(zp,u),self.stage[v],X,u)
                expected-=self.fixed(self.visible(z,u),self.stage[v],X,u)
            stat['nodes']+=1
            childs=self.child[v]
            # The reachability argument counts actual seed values only.
            A=set()
            newz,newzp=z,zp
            if childs:
                h=childs[0]
                order=sorted(free,key=lambda i:(i!=self.index[h],i))
                A=set(order[:(len(free)+1)//2])
                oriented=self.sign(u,h)
                lh=self.inc(zp,h)-self.inc(z,h)
                if oriented<0:
                    newz=self.change(z,h,lh)
                    newzp=self.change(zp,h,lh)
            freq[v,0][newz]+=1
            freq[v,1][newzp]+=1
            ans=self.right(newzp,u,X)-self.right(newz,u,X)
            if childs:
                chunks=defaultdict(lambda:[[],[]])
                loc={}
                for j,w in enumerate(childs,1):
                    loc[w]=j
                    chunks[self.stage[w]][int(self.index[w] in free-A)].append(w)
                for sg,(head,tail) in chunks.items():
                    a,b=newz,newzp
                    for side,part in enumerate((head,tail)):
                        used={self.index[h]}&free
                        for w in part:
                            i=self.index[w]
                            if i in free:
                                used.add(i)
                            inc=self.sign(u,w)*(self.inc(zp,w)-self.inc(z,w))
                            if side==0:
                                before=a
                                a=self.change(a,w,inc)
                                after=a
                            else:
                                stat['reverse']+=1
                                after=b
                                b=self.change(b,w,-inc)
                                before=b
                            if w==h:
                                assert side==0
                                stat['negative']+=int(oriented<0)
                                if oriented<0:
                                    assert before==self.change(z,h,lh) and after==z
                                else:
                                    assert after==self.change(z,h,lh) and before==z
                                ans+=oriented*step(w,z,self.change(z,h,lh),free)
                            else:
                                assert len(used)<=min(loc[w],(len(free)+1)//2+1)
                                ans+=step(w,before,after,free-used)
                    va,vb=self.visible(a,u),self.visible(b,u)
                    assert all(va[w]==vb[w] for w in self.packet[sg])
                    if va!=vb:
                        stat['only_stage']+=1
            got=ans if v<self.n else -ans
            assert (got-expected)%self.modulus==0,(v,z,zp,u,free,got,expected)
            return got%self.modulus
        return step(root,base,delta,set(range(self.n)))


def binary(x):
    return x&1


def high(x):
    return x>>1


def exact():
    # Three different stages, a skipped edge, a nontrivial simultaneous
    # stage, and a pad of the heavy subtree that changes a later input.
    tree=Forest(3,[(0,1,0,3,binary),(0,1,2,2,binary),(3,2,1,2,high),
                   (0,2,2,3,binary),(3,3,1,2,binary)])
    M=prod(tree.q)
    totals=Counter()
    left=[Counter() for _ in range(8)]
    for u in range(8):
        freq=defaultdict(Counter)
        for r in product(*(range(q) for q in tree.q)):
            left[tree.label(r,u)][u,tree.visible(r,u)]+=1
            tree.audit(0,r,u,(1,0,1,1,0,0,1,0),freq,totals)
        assert len(freq)==2*tree.sz[0]
        assert all(len(H)==M and set(H.values())=={1} for H in freq.values())
    assert all(L==left[0] and len(L)==M for L in left)
    assert totals['only_stage']>0
    print('first root size',tree.sz[0],'seed count',M,'all seed operations bijective per u, all left TVs 0')
    print('exact counts',dict(totals))


def chains():
    rng=Random(20261212)
    n=8
    # Long spine, many skipped levels, unrelated roots and nonlinear children.
    nodes=[(0,1,0,5,binary)]
    for v in range(1,9):
        nodes.append((n+v-1,v+1,(5*v+1)%n,7,lambda b:b*b))
    for v in range(21):
        nodes.append(((0 if v%3 else 1) if v<10 else n+(v%8),11+v%5,
                      (v+3)%n,[2,3,5][v%3],(binary if v%2 else high)))
    tree=Forest(n,nodes)
    freq=defaultdict(Counter)
    stat=Counter()
    X=[rng.randrange(2) for _ in range(1<<n)]
    r=tuple(rng.randrange(q) for q in tree.q)
    for u in range(1<<n):
        tree.audit(0,r,u,X,freq,stat)
    for v in [0]+list(range(n,n+9)):
        assert len(freq[v,0])+len(freq[v,1])<=4
    assert stat['reverse']>0
    print('spine nodes 10, subcubes 1 per spine node, direct seeds per spine node',
          [len(freq[v,0])+len(freq[v,1]) for v in [0]+list(range(n,n+9))])
    print('spine test',dict(stat))


def boundary():
    # Two nodes, V1=B1+alpha, V2=B2+B1, mod 3. A=V1*V2.
    # Root flip at B1=B2=0 gives no change in A. Replacing only V1
    # by changing B1 would incorrectly give 1.
    tree=Forest(1,[(0,1,0,3,binary),(1,2,0,3,binary)])
    def A(r):
        _,x,y=tree.visible(r,0)
        return (x*y)%3
    r=(0,0,0)
    real=(A((1,0,0))-A(r))%3
    isolated=(A((0,1,0))-A(r))%3
    assert (real,isolated)==(0,1)
    print('nonseparable product, root vs first-pad changes',real,isolated)


if __name__=='__main__':
    exact()
    chains()
    boundary()
