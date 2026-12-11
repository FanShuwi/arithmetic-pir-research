"""Exact Boolean moment edges. No dependencies; no enumeration of growing instances."""
from itertools import product

def subsets(mask):
    x = mask
    while True:
        yield x
        if not x:
            return
        x = (x-1)&mask

def pprod(vals):
    r = 1
    for v in vals:
        r *= v
    return r

def test(n, blocks, extra):
    names=blocks+extra
    coords=sorted(set(c for g in names for c in subsets(g)))
    m=1<<len(coords).bit_length()
    K=len(blocks)
    full=(1<<K)-1
    physical=[sum(blocks[g] for g in range(K) if s>>g&1) for s in range(1<<K)]
    loose=((1<<n)-1)^physical[-1]
    B=physical[-1].bit_count()
    low=[s for s in range(1<<K) if 2*physical[s].bit_count()<=B]
    strict=[s for s in low if 2*physical[s].bit_count()<B]
    coeff={s:sum((-1)**(t.bit_count()-s.bit_count()) for t in strict if t&s==s) for s in strict}
    beta=[sum(coeff[s] for s in strict if s&t==s) for t in range(1<<K)]
    assert all(beta[t]==int(t==full) for t in range(1<<K) if t not in low)
    def cells(addr,g,z):
        ones=g&z
        return sum((-1)**s.bit_count()*addr[ones|s] for s in subsets(g^ones))%2
    def bank_values(addr):
        return [[cells(addr,g,z) for z in range(1<<n)] for g in blocks]
    cases=0
    wraps=0
    equal_weights=sum(2*physical[s].bit_count()==B for s in low)
    for bitseed in product((0,1),repeat=len(coords)):
        # choose upper lifts to exercise wrapping across m-1 -> 0 for every possible parity
        left={u:m-2+bit for u,bit in zip(coords,bitseed)}
        fl=bank_values(left)
        for i in range(1<<n):
            right={u:(v+int(u&i==u))%m for u,v in left.items()}
            if any(right[u]<left[u] for u in coords): wraps+=1
            fr=bank_values(right)
            signs=[1-2*fl[g][i] for g in range(K)]
            def chosen_row(fs,s,z):
                if (z^i)&(loose|physical[s]):
                    return 0
                return pprod(signs[g] if (s>>g)&1 else fs[g][z] for g in range(K))
            for z in range(1<<n):
                out=pprod(signs)*(sum(c*chosen_row(fr,s,z) for s,c in coeff.items())
                      -sum(beta[t]*chosen_row(fl,t,z) for t in low))
                assert out==int(i==z)
                cases+=1
    width=(1<<loose.bit_count())*sum(1<<physical[s].bit_count() for s in low)
    print('n',n,'block sizes',[g.bit_count() for g in blocks],'R',loose.bit_count(),
          'moment rank',len(coords),'m',m,'width',width,'half-weight subsets',equal_weights,
          'wrap-edge samples',wraps,'integer coefficients checked',cases)
test(4,[1,6],[9]) # unequal blocks, a leftover slice, and an ignored genuine crossing name
test(4,[3,12],[]) # the two coordinate halves themselves are tied
test(4,[1,2,4,8],[]) # three nontrivial layers; negative beta/c coefficients
