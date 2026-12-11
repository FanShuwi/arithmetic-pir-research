"""AIS line-query witnesses and lossless per-query compression over F3."""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb

P = 3
m = 6
triples = tuple(combinations(range(m), 3))
unit = tuple(tuple(int(i == j) for i in range(m)) for j in range(m))

def boundary(q, r, idx):
    return all((r[i] - 2*q[i]) % P == ((1-2)*int(i in idx)) % P
               for i in range(m))

def singletons_and_pairs(edges, left_node, right_node):
    ratio = right_node*pow(left_node, -1, P) % P
    sa, sp = (1-pow(ratio,-1,P))%P, (1-ratio)%P
    aa = [tuple(sa*t % P for t in unit[a]) for a in range(m)]
    bb = [tuple(sp*int(i in edge) % P for i in range(m)) for edge in edges]
    hit = set()
    for T in triples:
        for a in aa:
            for b in bb:
                left, right = (a,b) if left_node==1 else (b,a)
                if not boundary(left,right,T):
                    continue
                # Recover a genuine seed of the original ordered sampler.
                v = tuple((left[i]-int(i in T))%P for i in range(m))
                assert right == tuple((int(i in T)+2*v[i])%P for i in range(m))
                hit.add(T)
    return hit

def tables():
    for name,edges in [
        ("cycle",tuple(sorted(tuple(sorted((i,(i+1)%m))) for i in range(m)))),
        ("two triangles",tuple(e for e in combinations(range(m),2) if e[0]//3==e[1]//3)),
        ("complete bipartite",tuple((i,j) for i in range(3) for j in range(3,6))),
    ]:
        edge_set = set(edges)
        D = sum(0 in edge for edge in edges)
        tris = sum(all(pair in edge_set for pair in combinations(T,2)) for T in triples)
        expected = len(edges)*(m-D-1)+tris
        hit = singletons_and_pairs(edges,1,2)
        assert hit == singletons_and_pairs(edges,2,1)
        assert len(hit)==expected
        # A nonlexicographic physically present sublayer with minimal m=6.
        real = set(triples[::2])|set(triples[-5:])
        counts = []
        for perm in permutations(range(m)):
            permuted = {tuple(sorted(perm[i] for i in T)) for T in hit}
            counts.append(len(real & permuted))
        average = Fraction(sum(counts),len(counts))
        assert average == Fraction(len(real)*expected,comb(m,3))
        assert max(counts)>=average
        print(f"{name}: D={D}, triangles={tris}, distinct targets={len(hit)}; partial layer {len(real)}/20, permutation mean={average}, best={max(counts)}")

def euler_packet():
    tests = 0
    for q in product(range(P),repeat=m):
        pivot = next((i for i,t in enumerate(q) if t), None)
        for i,j,k in triples:
            f = q[i]*q[j]*q[k]%P
            grad = [0]*m
            grad[i],grad[j],grad[k] = q[j]*q[k]%P,q[i]*q[k]%P,q[i]*q[j]%P
            assert (sum(y*z for y,z in zip(q,grad))-3*f)%P==0
            if pivot is None:
                assert (f,*grad)==(0,)*(m+1)
            else:
                packet = [f]+[grad[h] for h in range(m) if h!=pivot]
                assert len(packet)==m
                restored = packet[1:]
                restored.insert(pivot,0)
                restored[pivot] = -sum(y*z for y,z in zip(q,restored))*pow(q[pivot],-1,P)%P
                assert (packet[0],*restored)==(f,*grad)
            tests+=1
    print(f"Euler compression over F3: all {P**m} physical queries x {len(triples)} unit databases = {tests} exact packet identities")

if __name__ == "__main__":
    tables()
    euler_packet()
