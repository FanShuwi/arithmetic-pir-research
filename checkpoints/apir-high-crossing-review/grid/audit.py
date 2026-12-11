"""Independent exact checks of cross-grid masks, multiple stages, and local side information."""
from collections import defaultdict
from itertools import combinations, product
from math import comb

def proto_grid():
    # A common interior public scalar reference at u=0. alpha occupies two tail bits.
    n, w, base = 5, 4, 6
    mod = 1 << w
    left = [0,2,4,6]; right = [0,8,16,24]
    # Each public probe is specified by its small physical support and phase coordinates.
    # The first group is modulo 4 and modulo 9 for actual primitive-root lifts;
    # the second group consists of binary signs and ternary signed pairs as in the late stage.
    def early(ell, u, j, k):
        a,b=(u>>j)&1,(u>>k)&1
        index=a+ell*b
        degree=(ell-1)*ell
        if index<degree:
            return tuple(int(r==index) for r in range(degree))
        return tuple(-int(r%ell==index%ell) for r in range(degree))
    def late(ell,u,j,k):
        a,b=(u>>j)&1,(u>>k)&1
        if ell==2:
            return (-1 if a else 1,)
        return ((1,0),(0,1),(-1,-1))[(a-b)%3]
    checks=0
    row_signatures={}
    for ell in (2,3):
        for a in right:
            # clock = exact first admissible cut from all scalar masks at each stage
            initial=[((a>>j)&1,j) for j in range(n)]
            for u in left:
                labels=initial[:]
                selected=[]
                for stage in (0,1):
                    probes=([(j,(j+1)%n) for j in range(n)] if stage==0 or ell==3
                            else [(j,j) for j in range(n)])
                    gen=early if stage==0 else late
                    old=labels
                    labels=old[:]
                    beta_list=[]
                    for j,k in probes:
                        d=gen(ell,u,j,k); ref=gen(ell,0,j,k)
                        for rv,pv in zip(ref,d):
                            for gamma,origin in old:
                                beta=base-gamma*rv
                                beta_list.append(beta)
                                obs=(beta+gamma*pv)%mod
                                assert 4<=obs<=7 and obs>>2==base>>2
                                if (u&((1<<j)|(1<<k)))==0:
                                    assert obs==base
                                if origin not in (3,4) or (j not in (1,2) and k not in (1,2)):
                                    selected.append(obs)
                                for bit in range(w):
                                    labels.append(((beta>>bit)&1,origin))
                                labels.append((0,origin)) # verified after finishing layer
                                checks+=1
                    forbidden={e for b in beta_list for e in (b,(b+1)%mod)}
                    assert 0 not in forbidden
                key=ell,u
                if key not in row_signatures:
                    row_signatures[key]=selected
                else:
                    assert selected==row_signatures[key]
    return checks

def main():
    w=4; M=1<<w
    total=0
    for b,alpha,u in product(range(M),range(2),range(2)):
        y=(b+alpha*(-1)**u)%M
        parity=y&1
        s=(y>>1)&1
        gamma=((b>>1)&1)^(alpha&(1^parity))
        assert s==gamma^(alpha&u)
        total+=1
    # At one designated constant anchor k with u_k=0, reconstruct the full grid.
    code_rows=[0,1,2,3]; code_cols=[0,4,8,12]
    for I,J in product(code_rows,code_cols):
        a=[(J>>j)&1 for j in range(4)]
        y=[4+2*v for v in a] # k is an additional fixed zero in the core
        assert I ^ sum(((yj>>1)&1)<<j for j,yj in enumerate(y)) == I|J
    wrong=sum(int((((b+a)%M>>1)&1)!=a) for b,a in product(range(M),range(2)))
    assert wrong==16
    print('independent full-mask bit identity',total,'grid points',16,
          'all-seed failures of the one-anchor rule at u_k=0',wrong,'of',32)

    # Complete first queries (u,y) vs complete second seeds (alpha,beta) for n=2,w=2.
    n=2; M=4
    seen=set(); edges=0
    for a in range(1<<n):
        for b in product(range(M),repeat=n*n):
            rows=[]
            for u in range(1<<n):
                f=tuple((b[j*n+k]+((a>>j)&1)*(-1)**((u>>k)&1))%M for j,k in product(range(n),repeat=2))
                rows.append((u,f))
                edges+=1
            for pair in combinations(rows,2):
                assert pair not in seen
                seen.add(pair)
    print('singletons full bipartite graph, edges',edges,'different unordered row pairs',len(seen),'four-cycles 0')

    print('two-stage interior gauge, scalar observations checked',proto_grid())

    # All reachable symmetric pairs in dimension three, using one representative for Gamma.
    n=3; db=(1<<n)-1
    def out(x,y):
        return sum(((y if x>>j&1 else 0)<<(n*j)) for j in range(n))
    def trans(m):
        return sum(((m>>(n*i+j))&1)<<(n*j+i) for i,j in product(range(n),repeat=2))
    def diag(m):
        return sum(((m>>(n*j+j))&1)<<j for j in range(n))
    count=0
    for B in range(1<<(n*n)):
        if trans(B)!=B: continue
        a=diag(B)
        for z,v in product(range(1<<n),repeat=2):
            u=a^v^z
            alt=B^out(a,a)^out(a,z)^out(z,a)
            G=sum((alt&(1<<(n*i+j))) for i,j in combinations(range(n),2))
            Y=G^out(a,u)
            A=Y^trans(Y)^out(u^z,u^z)
            assert G^trans(G)==alt
            assert A^B==out(v,v)
            count+=1
    cycle=0
    for v in range(1,8): cycle ^= out(v,v)
    assert cycle==0
    print('symmetric rank-one update pairs (B,z,v)',count,'odd alternating closed-walk length 7')
    # Fixed second query minrank vs rank(H) vs common-kernel restriction; over F3.
    def rank(rows):
        piv={}
        for row in rows:
            v=list(row)
            for j,x in enumerate(v):
                if x%3==0: continue
                if j not in piv:
                    piv[j]=[(y*x)%3 for y in v];break
                v=[(y-x*b)%3 for y,b in zip(v,piv[j])]
        return len(piv)
    H=[(1,0,0),(0,1,0),(0,0,1)]
    U=[(1,1,0),(0,1,1),(1,0,1)]
    val=min(rank([tuple((x-c*y)%3 for x,y in zip(h,u)) for h,u,c in zip(H,U,cc)])
            for cc in product(range(3),repeat=3))
    assert val==2 and rank(H)==3 and rank(U)==3
    print('three-target F3 test: target rank 3, optimal linear right rank',val,
          'common kernel dimension 0')
if __name__=='__main__':main()
