"""Three genuine head-to-tail projected transitions of one chosen local stage."""
from argparse import ArgumentParser
from functools import cache
from itertools import product
from pathlib import Path
from importlib.util import spec_from_file_location, module_from_spec
from math import comb

def load(name,path):
    spec=spec_from_file_location(name,path); mod=module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def basis(rows):
    b={}
    for v in rows:
        while v:
            j=v.bit_length()-1
            if j in b:v ^= b[j]
            else:b[j]=v;break
    return tuple(b.values())
def has(b, x):
    return len(basis(b+(x,)))==len(b)
def inter(a,b):
    piv={};out=[]
    for idx,v in enumerate((*a,*b)):
        l=v if idx<len(a) else 0
        while v:
            k=v.bit_length()-1
            if k in piv:
                old,old_l=piv[k];v^=old;l^=old_l
            else:piv[k]=v,l;break
        if not v and l:out.append(l)
    return basis(out)

def target_value(b, off, unit):
    """Unique lift of an off-target vector when unit does not lie in this full row space."""
    lo=has(b,off)
    hi=has(b,off^unit)
    assert lo != hi
    return int(hi)

def run(star,old):
    prog=load('loc',star)
    _,deriv=prog.row_polynomial(old)
    m=4;n=2*m;N=1<<n;target=N-1
    ir,card,mul,power,pack=prog.field(m)
    def phase(pairs):return pack(tuple(2-x for x in pairs))
    @cache
    def F(al,y,ze):
        return (y+sum(c*(-1)**k*(mul(power(al,card-1-k),power(ze,k))%3) for k,c in enumerate(deriv[y]) if k and c))%3
    @cache
    def count(nu,y,ze):
        out=[0]*3
        for a in product(*(range(v+1) for v in nu)):
            h=sum((-1)**(sum(a)-sum(b))*F(phase(b),y,ze)*prog.prodbinom(a,b) for b in product(*(range(v+1) for v in a)))%3
            out[h]+=prog.prodbinom(nu,a)
        return out[1],out[2]
    def look(seed,z):
        c=len(seed)%3
        zs=[sum(not((x^z)>>h&1) for x in seed) for h in range(n)]
        ze=pack(tuple(2*c-zs[2*g]-zs[2*g+1] for g in range(m)))
        nu=tuple(((z>>(2*g))&3).bit_count() for g in range(m))
        return count(nu,c,ze)
    q0={target^3,target^12,0,25,113}
    seeds=[q0,(q0-{target^3})|{target^1,target^2},
           (q0-{target^3,target^12})|{target^1,target^2,target^4,target^8}]
    def raw(seed):
        return [len(seed)]+[sum((z>>h&1)==val for z in seed) for h in range(n) for val in (0,1)]
    X=[[look(seed,z) for z in range(N)] for seed in seeds]
    for j in range(3):
        q=seeds[j];u=seeds[(j+1)%3]
        assert target not in q and all((x-y)%3==0 for x,y in zip(raw(q|{target}),raw(u)))
        for z in range(N):
            r,s=X[j][z];rp,sp=X[(j+1)%3][z]
            assert (rp+2*sp-r-2*s)%3==int(z==target)
    print('Adjacent-group / power-coordinate local stage:',ir,'true masks (sorted):',list(map(sorted,seeds)))
    print('All three projected transitions have an actual fair-mask insertion; 768 native column identities checked.')
    e=1<<target
    for d in (1,2,3,4,5,6,7,8):
        V=[]
        for xs in X:
            V.append(basis(sum((((comb(r,u)*comb(s,v))%2)<<z) for z,(r,s) in enumerate(xs)) for u in range(d+1) for v in range(d+1-u)))
        loc=tuple(int(has(v,e)) for v in V)
        K=[basis(x&~e for x in v) for v in V]
        C=[inter(K[j],K[(j+1)%3]) for j in range(3)]
        whole=len(basis(C[0]+C[1]+C[2]))-1
        good=tuple(int(has(basis(V[j]+V[(j+1)%3]),e)) for j in range(3))
        triple=inter(C[0],K[2])
        assert whole+1==len(triple)+sum(len(c)-len(triple) for c in C)
        assert not (all(good) and not any(loc) and whole<=1)
        if any(loc):
            print('degree',d,'local',loc,'joint',good)
            continue
        pair_detectors=[]
        for j in range(3):
            k=(j+1)%3
            pair_detectors.append([target_value(V[j],w,e)^target_value(V[k],w,e) for w in C[j]])
        assert good==tuple(int(any(p)) for p in pair_detectors)
        phase_codes=[tuple(target_value(v,w,e) for w in triple) for v in V]
        triple_code_rank=len(set(phase_codes))-1
        assert triple_code_rank in (0,1,2)
        undecided=[j for j in range(3) if phase_codes[j]==phase_codes[(j+1)%3]]
        assert len(undecided)==(3,1,0)[triple_code_rank]
        print('degree',d,'local',loc,'joint',good,'triple dim modulo constants',len(triple)-1,
              'phase-code rank',triple_code_rank,'pair-exclusive dims',tuple(len(c)-len(triple) for c in C))
if __name__=='__main__':
    p=ArgumentParser()
    here=Path(__file__).resolve()
    p.add_argument('--star',type=Path,default=here.parents[1]/'actual/power_star.py')
    p.add_argument('--checkpoints',type=Path,default=next((x for x in here.parents if (x/'apir-char3-round/codes/check.py').is_file()),None))
    x=p.parse_args()
    if x.checkpoints is None:p.error('pass --checkpoints /path/to/repo/checkpoints')
    run(x.star,x.checkpoints)
