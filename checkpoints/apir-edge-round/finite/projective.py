"""Combinatorial support relaxation valid over every field, including non-prime fields."""
from itertools import combinations
import z3
D=4;N=1<<D;ALL=2**N-1
V={f'L{x}':z3.BitVec(f'L{x}',N) for x in range(N)}
S=z3.SolverFor('QF_BV')
S.set(timeout=15000)
edge={}
for a,b in combinations(range(D),2):
 k=(1<<a)|(1<<b)
 for x in range(N):
    u=f'L{x}';v=f'R{k}_{x&~k}'
    if v not in V:V[v]=z3.BitVec(v,N)
    i=x^k;e=1<<i
    indirect=z3.Bool(f'ind_{u}_{v}')
    S.add(z3.Or(indirect,V[u]==e,V[v]==e))
    S.add(z3.Implies(indirect,z3.And((V[u]&~e)==(V[v]&~e),((V[u]|V[v])&e)!=0)))
    edge[u,v]=(i,indirect)
cycles=0
for u,w in combinations([f'L{x}' for x in range(N)],2):
 for v,b in combinations([n for n in V if (u,n) in edge and (w,n) in edge],2):
    vs=(u,v,w,b)
    es=[edge[u,v],edge[w,v],edge[w,b],edge[u,b]]
    colors={c for c,I in es}
    if len(colors)!=4:continue
    cycles+=1
    allowed=sum(1<<c for c in colors)
    S.add(z3.Implies(z3.And(*[I for c,I in es]),z3.And(*[(V[n]&~allowed)==0 for n in vs])))
print(len(V),len(edge),cycles,S.check(),flush=True)
