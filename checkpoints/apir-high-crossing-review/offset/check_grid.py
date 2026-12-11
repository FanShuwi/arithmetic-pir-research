"""Deterministic finite tests for centered honest offset grids and the pure middle family."""
from itertools import product
from math import prod
from collections import deque

def sign(mask, word):
    return (-1) ** ((mask & word).bit_count() % 2)

def bits(word, n):
    return tuple((word >> j) & 1 for j in range(n))

def zero_cut(raw,M):
    bad=set(raw) | {(v+1)%M for v in raw}
    return next(c for c in range(M) if c not in bad)

def centered_reconstruction(n=6,M=32,C=8):
    # Two actual singleton/pair phase conventions (all scalar basis coordinates),
    # repeated for three dependent stages on a selected growing subdictionary.
    # This exercises the address transducer, not a huge-parameter response circuit.
    Ibits=(0,1); Jbits=(2,3,4)
    Jlist=[sum(v*(1<<j) for v,j in zip(vec,Jbits)) for vec in product(range(2),repeat=len(Jbits))]
    Ilist=[sum(v*(1<<j) for v,j in zip(vec,Ibits)) for vec in product(range(2),repeat=len(Ibits))]
    all_columns=rows_read=0
    for branch in (2,3):
        def phase(u,k):
            if branch==2: return sign(1<<k,u)
            pair=k//2
            g=((u>>pair & 1)-(u>>((pair+1)%n) & 1))%3
            return ((1,0),(0,1),(-1,-1))[g][k%2]
        def simulation(u,J):
            labels=list(bits(J,n)); outputs=[]; seeds=[]
            for layer in range(3):
                fresh=[]
                # Include initial labels plus the previous level's final fixtures.
                chosen=list(range(n))+list(range(max(n,len(labels)-13), len(labels)))
                captures=[]
                for h in chosen:
                    for k in range(n if branch==2 else 2*n):
                        value=labels[h]
                        beta=(C-value*phase(0,k))%M
                        y=(beta+value*phase(u,k))%M
                        fresh.append(beta)
                        captures.append(y)
                c=zero_cut(fresh,M); assert c==0
                for b in fresh: labels.extend([*bits(b,5),int(b<c)])
                outputs.extend(captures); seeds.extend(fresh)
            return outputs,seeds
        for u in Ilist:
            observations=[]
            for J in Jlist:
                actual, raw=simulation(u,J)
                original, recovered=simulation(0,J)
                assert recovered==raw and all(a==C for a in original)
                observations.append(actual)
                if branch==2:
                    # On nonzero rows, one public pivot k recovers J; on the zero row the right knows J.
                    if u:
                        k=(u&-u).bit_length()-1
                        target=u^sum(((actual[j*n+k]>>1)&1)<<j for j in range(n))
                        assert target==(u^J)
                        rows_read+=1
            for trace in zip(*observations):
                assert all(v==trace[0] for v in trace) or any(
                    all(trace[i]==trace[j] for i in range(len(Jlist)) for j in range(len(Jlist))
                        if ((Jlist[i]^Jlist[j])>>k&1)==0)
                    for k in Jbits)
                all_columns+=1
    print("two-branch complete-offset column restrictions constant or unary:",all_columns)
    print("full-offset pointer correction, nonzero row/seed pairs:",rows_read)
    assert (8 - 2) >> 1 & 1 == 1
    # Outside the chosen centered grid the high bit need not equal the target correction.
    assert (((2+0*1)%32)>>1)&1 == 1

def middle(n=8,R=1):
    P=(1<<(R+1))-1
    Q=P<<(n-R-1)
    m=n-2*(R+1); tails=range(1<<m); mask=(1<<m)-1
    checked=0
    for pos in tails:
        x=[sign(P,z)*int((z>>(R+1))&mask==pos) for z in range(1<<n)]
        w=[sum(v*sign(s,z) for z,v in enumerate(x)) for s in range(1<<n)]
        assert all(P&s==P and not Q&s for s,t in enumerate(w) if t)
        for i in tails:
            row=i<<(R+1)
            val=sum(w[s]*sign(s,row) for s in range(1<<n) if R<s.bit_count()<n-R)
            assert val==(1<<n)*int(i==pos)
            checked+=1
        # All ternary center-basis coefficient evaluations vanish mod 3.
        # D_z,S= sign(S,z) * 2^(wt(z outside S)). Independent of S in F3.
        assert all((sum(x[z]*sign(s,z)*pow(2,(z&~s).bit_count(),3) for z in range(1<<n))%3)==0
                   for s in range(1<<n))
    print("pure middle anchor/unit-tail evaluations:", checked, "native F3, ternary coefficients all zero")

def components(n=2,M=4):
    states=list(product(range(M),repeat=n*n)); addrs=range(1<<n)
    seen=set(); comps=[]
    for u in addrs:
        for Y in states:
            h=('L',u,Y)
            if h in seen: continue
            b=tuple(i%2 for i in Y); size=0; todo=deque([h]);seen.add(h)
            while todo:
                side,addr,data=todo.popleft();size+=1
                for j in addrs:
                    a,xx=(addr,j) if side=='R' else (j,addr)
                    shift=tuple((a>>row&1)*sign(1<<col,xx) for row in range(n) for col in range(n))
                    if side=='L':
                        assert tuple(i%2 for i in data)==b
                        h2=('R',j,tuple((y-d)%M for y,d in zip(data,shift)))
                    else:
                        assert tuple((v+(a>>(k//n)&1))%2 for k,v in enumerate(data))==b
                        h2=('L',j,tuple((v+d)%M for v,d in zip(data,shift)))
                    if h2 not in seen:seen.add(h2);todo.append(h2)
            comps.append((b,size))
    assert len(comps)==len({b for b,sz in comps})==2**(n*n)
    print("standalone full singleton graph components:",len(comps),"sizes",sorted({sz for b,sz in comps}))
if __name__=="__main__":
    centered_reconstruction()
    middle()
    components()
