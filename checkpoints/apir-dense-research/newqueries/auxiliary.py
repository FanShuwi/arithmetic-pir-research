"""Test an actual nontrivial odd auxiliary-field reduction using binary masked words.

One toy stage: s physical bits, d=1, every hidden degree through s. The full-size
bound uses BPP Lemma 5, not these toy moment matrices. All linear systems and
recoveries, including in the auxiliary field, use exact integers.
"""
from itertools import product
from random import Random
from math import prod

P = 1009
def resolve(rows,b):
    """Solve full list of dot-product constraints, fixing free coordinates to zero."""
    R={}
    for row,v in zip(rows,b):
        row=list(row)+[v]
        for i,w in sorted(R.items()):
            if row[i]:
                m=row[i]
                row=[(x-m*y)%P for x,y in zip(row,w)]
        i=next((j for j,x in enumerate(row[:-1]) if x%P),None)
        if i is None:
            if row[-1]%P:return
            continue
        k=pow(row[i],-1,P)
        R[i]=[x*k%P for x in row]
    x=[0]*len(rows[0])
    for i,w in sorted(R.items(),reverse=True):
        x[i]=(w[-1]-sum(a*b for a,b in zip(w[:-1],x)))%P
    assert all(sum(a*bb for a,bb in zip(r,x))%P==v for r,v in zip(rows,b))
    return x

def chi(t,u):
    return 1-2*((t&u).bit_count()%2)

def moments(s):
    N=1<<s
    mask=N-1
    theta=[pow(2,i,P) for i in range(s)]
    z=[sum(v*chi(1<<i,q) for i,v in enumerate(theta))%P for q in range(N)]
    mu={}
    for m in range(1,s+1):
        deg=m+2
        rows=[[(chi(t,q)*pow(z[q],e,P))%P for q in range(N)]
              for t in [0]+[1<<j for j in range(s)] for e in range(m+1)]
        rows.append([pow(t,deg,P) for t in z])
        mu[m]=resolve(rows,[0]*(len(rows)-1)+[1])
        if mu[m] is None:return None
    return theta,z,mu

def fwht(x):
    a=x[:];sz=1
    while sz<len(a):
        for k in range(0,len(a),2*sz):
            for i in range(k,k+sz):
                x,y=a[i],a[i+sz]
                a[i],a[i+sz]=(x+y)%P,(x-y)%P
        sz*=2
    inv=pow(len(a),-1,P)
    return [u*inv%P for u in a]

def allflat(z,ys):
    """Sum P^h(W) by word size, for all subsets W of the root, d=1.
    A[d]=Σprod y; B[d]=ΣΣ (y²−zy)(z−2y) prod outside distinguished slot.
    """
    A=[1];B=[0]
    for y in ys:
        b=(y*y-z*y)*(z-2*y)%P
        aa=A+[0];bb=B+[0]
        for i,(v,w) in enumerate(zip(A,B)):
            aa[i+1]=(aa[i+1]+v*y)%P
            bb[i+1]=(bb[i+1]+w*y+v*b)%P
        A,B=aa,bb
    return [(z*z*x+y)%P for x,y in zip(A,B)]

def run():
    for s in (4,6,8):
        model=moments(s)
        if model:
            break
    assert model
    theta,z,mu=model;N=1<<s; full=N-1
    print('Nontrivial exact toy BPP moment equations p,s,d,max_hidden:',P,s,1,s,
          'individual constraints:',sum((s+1)*(m+1)+1 for m in mu))
    signs=[[chi(1<<j,q)*theta[j] for j in range(s)] for q in range(N)]
    M=256
    rng=Random(172704)
    total=0; cuts=set();wraps=0; max_raw=0; pairtests=0; singlecopy=0
    for seed in range(5):
        alpha=(rng.randrange(N) if seed>=2 else (full if seed==0 else 0))
        beta=[[rng.choice([0,1,M-1,M-2,3,6]) if seed%2==0 else rng.randrange(M) for j in range(s)] for l in range(s)]
        if seed==1: beta[0][0]=0
        c=next(v for v in range(2*s*s+1) if all(v not in [b,(b+1)%M] for row in beta for b in row))
        cuts.add(c)
        def lift(j):return j+M*int(j<c)
        root=[]
        recv=[]
        for u in range(N):
            # Only code below this line is used for the selected local first value.
            y=[[(beta[l][j]+((alpha>>l)&1)*chi(1<<j,u))%M for j in range(s)] for l in range(s)]
            lifted=[[lift(a) for a in row] for row in y]
            assert all(lifted[l][j] == lift(beta[l][j])+((alpha>>l)&1)*chi(1<<j,u) for j in range(s) for l in range(s))
            wraps+=sum(y[l][j]!=beta[l][j]+((alpha>>l)&1)*chi(1<<j,u) for j in range(s) for l in range(s))
            pub=1 # the root monomial whose hidden word is empty, before multiplying by chi_full(u)
            for sigma in range(N):
                q=sigma^u
                yy=[sum(v*b for v,b in zip(signs[sigma],row))%P for row in lifted]
                ph=allflat(z[q],yy)
                pub+=sum(mu[m][q]*pow(-2,m,P)*ph[m] for m in mu)
            pub=pub*chi(full,u)%P
            recv.append(pub)
            root.append((chi(full,u^alpha)-pub)%P)
        residual=fwht(root)
        assert all(residual[t]==0 for t in range(N) if t.bit_count()>=s-1)
        max_raw=max(max_raw,sum(bool(x) for x in residual))
        for data in [[rng.randrange(3) for z in range(N)],
                     [0 if z not in [0,full] else 2 for z in range(N)]]:
            # Native F3 input: canonical value, indicators and auxiliary encoding.
            # The equations below do not inject x into an abstract F_p
            # using a ring homomorphism. They explicitly recover its prime-field bits.
            bits=[[(1-(x-j)**2)%3 for x in data] for j in (1,2)]
            assert all(v in (0,1) for bit in bits for v in bit)
            out=[[0]*N for _ in bits]
            for b,bit in enumerate(bits):
                h=fwht(bit)
                right=[(h[t]*chi(t,alpha)+h[full]*residual[t])%P for t in range(full)]
                for u in range(N):
                    first=(h[full]*recv[u])%P
                    recovered=(first+sum(chi(t,u)*x for t,x in enumerate(right)))%P
                    assert recovered==bit[u^alpha]
                    out[b][u]=recovered
                    pairtests+=1
            canonical=[x+2*y for x,y in zip(*bits)]
            h=fwht(canonical)
            right=[(h[t]*chi(t,alpha)+h[full]*residual[t])%P for t in range(full)]
            for u in range(N):
                assert (out[0][u]+2*out[1][u])%3==data[u^alpha]
                v=(h[full]*recv[u]+sum(chi(t,u)*x for t,x in enumerate(right)))%P
                assert v in (0,1,2) and v==data[u^alpha]
                singlecopy+=1
                total+=1
    assert wraps
    print('Raw seed choices:',5,'all address targets per seed:',N,'actual admissible cuts:',sorted(cuts),'wrapped words:',wraps)
    print('Maximum count of nonzero root Fourier residual rows in this toy:',max_raw)
    print('Bit-plane aux-field exact recoveries:',pairtests,'native F3 scalar recoveries:',total)

    print('Single auxiliary copy, canonical trit decoded over all same inputs:',singlecopy)

def frobenius_obstruction():
    # z(q) in the true characteristic, no high Fourier degree in z^9.
    p=3;s=7;d=2;m=5;D=m+2*d
    assert D==9
    theta=[1,2,1,0,2,2,1]
    flat=[sum(v*chi(1<<j,q) for j,v in enumerate(theta))%p for q in range(1<<s)]
    assert all(pow(Z,D,p)==Z for Z in flat)
    bad=0
    for t in range(1<<s):
        if t.bit_count()>1:
            assert sum(chi(t,q)*pow(z,D,p) for q,z in enumerate(flat))%3==0
            bad+=1
    print('F3 Frobenius obstruction: z^9 = z on all',len(flat),'public points, higher Walsh coeffs zero:',bad)

if __name__=='__main__':
    run()
    frobenius_obstruction()
