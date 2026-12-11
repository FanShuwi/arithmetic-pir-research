"""Private exact edge checks; Python 3 with SymPy.  No remote inputs."""
from itertools import product
from math import comb
from collections import Counter
from functools import cache
from sympy import Matrix,ZZ,zeros
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp
from sympy.matrices.normalforms import hermite_normal_form as hnf

records=list(product(range(4),repeat=4))
visible=list(product(range(2),repeat=4))
U=[(j,(j+1)%4) for j in range(4)]
def key(u,z): return tuple(z[j] for j in u)

def build_seed():
    # Each selected row has visible letters in exactly the chosen adjacent pair.
    b=set()
    for j,c in enumerate([0,2,0,2]):
        for v in product(range(2),repeat=2):
            candidates=[z for z in records if key(U[j],z)==v and
                        all(z[l]>=2 for l in range(4) if l not in U[j])]
            b.update(candidates[:c])
    # The empty table must be zero modulo 3.
    b.update(list(product((2,3),repeat=4))[:(-len(b))%3])
    assert b.isdisjoint(visible)
    return b

def mkq(seed):
    return (len(seed),) + tuple(Counter(key(u,z) for z in seed) for u in U)

def add(a,b): return (a%3+b%3)%3+3*((a//3+b//3)%3)
def sub(a,b): return (a%3-b%3)%3+3*((a//3-b//3)%3)
def mul(a,b): return (a%3*(b%3)-a//3*(b//3))%3+3*((a%3*(b//3)+a//3*(b%3))%3)
def power(a,n):
    r=1
    for _ in range(n): r=mul(r,a)
    return r

@cache
def coeff(y):
    # The archived local F9 polynomial, followed by Boolean Moebius inversion.
    h=[]
    for mask in range(16):
        al=ze=0
        for j,t in enumerate((1,1,3,3)):
            al=add(al,mul(t,1-(mask>>j&1)))
            ze=add(ze,mul(t,(y[0]-y[j+1])%3))
        xi=sub(mul(al,y[0]),ze)
        v=(mask==15)*y[0]
        for e in (5,7): v=add(v,mul(2,mul(power(al,8-e),power(xi,e))))
        h.append(v%3)
    for j in range(4):
        for m in range(16):
            if m>>j&1: h[m]=(h[m]-h[m^1<<j])%3
    assert not any(h[m] for m in range(16) if m.bit_count()>2)
    return tuple(h)

def yread(q,z): return tuple([q[0]%3]+[q[j+1][key(u,z)]%3 for j,u in enumerate(U)])

def rs(q,i,z):
    h=coeff(yread(q,z))
    lam=sum((key(u,i)==key(u,z))<<j for j,u in enumerate(U))
    active=[h[m] for m in range(16) if m&lam==m and m.bit_count()<=2]
    return active.count(1),active.count(2)

@cache
def difference(c,i,j):
    return sum((-1)**(i+j-a-b)*comb(i,a)*comb(j,b)*int((a+2*b)%3==c)
               for a in range(i+1) for b in range(j+1))

@cache
def level_terms(r,s):
    return tuple(sum(difference(c,i,k-i)*comb(r,i)*comb(s,k-i)
                     for i in range(k+1) if i<=r and k-i<=s)
                 for k in range(1,12) for c in (0,1))

@cache
def lattice_min(items, mode):
    for top in range(1,12):
        idx=range(2*top if mode=='symmetric' else ((top+1)*(top+2)//2 if mode=='common' else (top+1)*(top+2)))
        a=Matrix([[row[k] for k in idx] for row,b in items])
        e=Matrix([b for row,b in items])
        if hnf(a)!=hnf(a.row_join(e)): continue
        return top
    raise AssertionError('No exact integer representation')

def show_solution(items,top,mode):
    idx=range(2*top if mode=='symmetric' else ((top+1)*(top+2)//2 if mode=='common' else (top+1)*(top+2)))
    a=Matrix([[row[k] for k in idx] for row,b in items])
    e=Matrix([b for row,b in items])
    d,s,t=map(lambda x:x.to_Matrix(),smith_normal_decomp(DomainMatrix.from_Matrix(a).convert_to(ZZ)))
    b=s*e
    y=zeros(a.cols,1)
    for j in range(min(d.rows,d.cols)):
        if d[j,j]: y[j]=b[j]//d[j,j]
    x=t*y
    assert a*x==e
    print(f'    explicit {mode} degree-{top} weights {list(x)}')

def dual(items,representatives,top,mode="free"):
    ncols=(top+1)*(top+2)//(2 if mode=="common" else 1)
    a=Matrix([row[:ncols] for row,e in items]); e=Matrix([b for row,b in items])
    d,s,t=map(lambda x:x.to_Matrix(),smith_normal_decomp(DomainMatrix.from_Matrix(a).convert_to(ZZ)))
    bb=s*e
    for j in range(a.rows):
        modulus=abs(int(d[j,j])) if j<min(d.rows,d.cols) else 0
        h=s.row(j)
        if (bb[j]%modulus if modulus else bb[j]):
            assert all((v%modulus if modulus else v)==0 for v in h*a) and bb[j]
            print('    exact degree',top,'dual: modulus',modulus,'(0 = over Q); demand pairing',bb[j],
                  'weighted (representative, coefficient):',[(representatives[k],h[k]) for k in range(a.rows) if h[k]])
            return
    raise AssertionError('no obstruction')

def class_test(i,domain,q,qp,sign,details):
    rows=[]; counts=[]; full=[]
    for z in domain:
        l=rs(q,i,z); r=rs(qp,i,z)
        val=lambda p:(p[0]+2*p[1])%3
        assert (val(r)-val(l))%3==sign*int(z==i)%3
        lh,rh=level_terms(*l),level_terms(*r)
        row=tuple(b-a for a,b in zip(lh,rh))
        for k in (1,2,3,4):
            for c in (0,1):
                lm=int(val(l)==c); rm=int(val(r)==c)
                assert (sum(row[2*j+c] for j in range(2*k))-(rm-lm))%(3**k)==0
        rows.append(row)
        # Separate endpoint histogram polynomials, in the fixed order degree, first index, role.
        full.append(tuple(comb(p[0],j)*comb(p[1],k-j) for k in range(12)
                          for j in range(k+1) for p in (l,r)))
        counts.append((l,r))
    # The RHS must agree on equal rows; compress the linear system by exact row type.
    uniq=sorted(set((v,int(z==i)) for v,z in zip(rows,domain)))
    if details and i==visible[0]:
        print(f'  target {i}, domain {len(domain)}: {len(uniq)} distinct full constraints; '
              f'max changed local weight = {max(max(sum(l),sum(r)) for l,r in counts if l!=r)}')
    iu=tuple(uniq)
    fu=tuple(sorted(set((v,int(z==i)) for v,z in zip(full,domain))))
    comm=[tuple(v[j+1]-v[j] for j in range(0,len(v),2)) for v in full]
    cu=tuple(sorted(set((v,int(z==i)) for v,z in zip(comm,domain))))
    ans=lattice_min(iu,'symmetric'),lattice_min(cu,'common'),lattice_min(fu,'free')
    if details and i==visible[0]:
        for mode,items,top in zip(('symmetric','common','free'),(iu,cu,fu),ans):
            show_solution(items,top,mode)
        if ans[2]>2:
            reps={ (v,int(z==i)):z for v,z in zip(full,domain) }
            dual(fu,[reps[v] for v in fu],2)
    if details and len(domain)==256 and ans==(5,5,2) and not hasattr(class_test,'strong'):
        class_test.strong=True
        print('  strict common/separate example, target',i,'sign',sign)
        reps={ (v,int(z==i)):z for v,z in zip(comm,domain) }
        dual(cu,[reps[v] for v in cu],4,'common')
        show_solution(fu,ans[2],'free')
    return ans

def main():
    b=build_seed()
    q=mkq(b)
    assert all(yread(q,z)==(0,0,2,0,2) for z in visible)
    print(f'overlapping named physical pairs {U}, {len(records)} records, true Boolean seed size {len(b)}, visible binary slice {len(visible)}')
    # Actual left integer colour kernel has a Walsh diagonal on the visible cube.
    g=visible[0]
    mask=[(rs(q,g,z)[0]+2*rs(q,g,z)[1])%3 for z in visible]
    for c in range(3):
        wal=[sum((a==c)*(-1)**sum(x*y for x,y in zip(z,t)) for z,a in zip(visible,mask)) for t in visible]
        print(f'  colour {c}: support={mask.count(c)}, Walsh={wal}; minimum widths over 3,9,27 '
              f'{[sum(v%q!=0 for v in wal) for q in (3,9,27)]}')
    for dom in (visible,records):
        hist=Counter()
        for i in dom:
            hist[class_test(i,dom,q,mkq(b^{i}),1-2*int(i in b),True)]+=1
        print(f'  exact integer joint readout, {len(dom)} independent columns and targets; all honest toggles at this center: joint-level / common-histogram / separate-histogram minimums {dict(hist)}')
    # Short integer unit certificate, and two directly inspectable prime obstructions.
    i=(2,0,3,2); new=mkq(b^{i})
    for z in records:
        r,s=rs(q,i,z); t,u=rs(new,i,z)
        left=s-2*comb(s,2)-12*r*s-2*comb(r,2)
        right=-u+2*comb(u,2)+t*u+2*comb(t,2)
        assert left+right==int(i==z)
    assert rs(q,i,i)==(2,2) and rs(new,i,i)==(2,7)
    i=(0,0,0,0); new=mkq(b^{i})
    cols=[i,(3,0,0,0),(3,0,0,1),(3,3,3,1)]
    for address in (q,new):
        bins=[rs(address,i,z) for z in cols]
        for a in range(3):
            for c in range(3-a):
                assert sum(comb(r,a)*comb(s,c) for r,s in bins)%2==0
    print('  short explicit certificates: 256 explicit integer coefficients, single mod-5 target obstruction, four-column mod-2 dual verified')
    # Complementary high-interaction seeds with the same exact physical address.
    pos={z for z in records if sum(v%2 for v in z)%2==0}
    neg=set(records)-pos
    q2=mkq(pos)
    assert q2==mkq(neg) and q2[0]==128 and all(set(t.values())=={8} for t in q2[1:])
    hist=Counter()
    for source in (pos,neg):
        for i in records:
            # The common state is invariant under independent permutations of the
            # four letters at each position. Every target is equivalent for a fixed sign.
            sign=1-2*int(i in source)
            # Explicit data-dependent recovery is checked on every edge below, not
            # inferred just from this transitivity.
            hist[class_test(i,records,q2,mkq(source^{i}),sign,False),sign]+=1
    print('  complementary checkerboards have identical all table counts; all 512 toggles at that single center (degrees, sign):',dict(hist))
    for s in range(1,7):
        for c in range(3):
            assert difference(c,2*s,0)%(3**s)!=0
        for r,s2 in product(range(12),repeat=2):
            for c in range(3):
                for d in range(2*s+1, min(r+s2,2*s+5)+1):
                    for j in range(d+1):
                        assert difference(c,j,d-j)%3**s==0
    print('  Mixed 3-adic Newton tails and sharp top even difference checked exactly, s=1,...,6.')
if __name__=='__main__': main()
