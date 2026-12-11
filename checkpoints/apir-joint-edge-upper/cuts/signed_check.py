"""Exhaustive small signed-incidence row-lattice compiler test."""
from itertools import product


def rank(rows,p):
    basis={}
    for row in rows:
        v=[x%p for x in row]
        for j in sorted(basis):
            if v[j]:
                c=v[j]
                v=[(a-c*b)%p for a,b in zip(v,basis[j])]
        j=next((j for j,t in enumerate(v) if t),None)
        if j is not None:
            inv=pow(v[j],-1,p)
            basis[j]=[(u*inv)%p for u in v]
    return len(basis)


def derive(edges,target):
    adj=[[] for i in range(4)]
    for j,(u,v,s) in enumerate(edges):
        if j!=target:
            adj[u].append((v,-s));adj[v].append((u,-s))
    group=[-1]*4;sign=[0]*4;free=[]
    for r in range(4):
        if group[r]!=-1:
            continue
        g=len(free);group[r]=g;sign[r]=1;queue=[r];ok=True
        while queue:
            i=queue.pop()
            for j,s in adj[i]:
                v=s*sign[i]
                if group[j]==-1:
                    sign[j]=v;group[j]=g;queue.append(j)
                elif sign[j]!=v:
                    ok=False
        free.append(ok)
    u,v,s=edges[target]
    values=[]
    for g,ok in enumerate(free):
        vec=[s if ok and b==g else 0 for s,b in zip(sign,group)]
        projected=[vec[u]+a*vec[v] for u,v,a in edges]
        assert all(p==0 for j,p in enumerate(projected) if j!=target)
        if projected[target]:
            values.append(abs(projected[target]))
    return min(values,default=0)


def main():
    available=list(product([0,1],[2,3],[-1,1]))
    totals=[0,0,0]
    for edges in product(available,repeat=3):
        rows=[[int(i==u)+a*int(i==v) for u,v,a in edges] for i in range(4)]
        baseline=[rank(rows,p) for p in (2,3)]
        for j in range(3):
            unit=[int(j==i) for i in range(3)]
            f2,f3=[rank(rows+[unit],p)==b for p,b in zip((2,3),baseline)]
            m=derive(edges,j)
            assert f3==(m!=0)
            assert (f2 and f3)==(m==1)
            totals[m]+=1
    print('Signed three-edge bank targets with attainable scales 0,1,2:', *totals)


if __name__=='__main__':
    main()
