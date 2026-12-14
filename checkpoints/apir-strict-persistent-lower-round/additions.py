"""Check the two disjoint addition counts in the cut circuit."""
from random import Random
from guards import rank


def check(n,t,gates,outs,queries,p=7):
    m=sum(op=="*" for op,i,j in gates)
    raw=[[int(i==j) for j in range(n+m)] for i in range(n)]
    raw+=[[0]*(n+m) for i in range(t+2)]
    color=[False]*n+[True]*(t+2)
    A1,A2,inputs,marked,both=0,0,[],[],[]
    for op,i,j in gates:
        if op=="*":
            v=[0]*(n+m)
            v[n+len(inputs)//2]=1
            raw.append(v)
            color.append(True)
            inputs.extend([raw[i],raw[j]])
            marked.extend([color[i],color[j]])
        else:
            h=1 if op=="+" else -1
            raw.append([(a+h*b)%p for a,b in zip(raw[i],raw[j])])
            color.append(color[i] or color[j])
            if color[i] and color[j]:
                A2+=1
                both.append(raw[i][n:])
            elif color[i] or color[j]:
                A1+=1
    T=[v[n:] for v in inputs]+[raw[j][n:] for j in outs]
    r=rank(T,p)
    w0=rank([raw[j][:n] for j in outs],p)
    active=[k for k in range(m) if any(row[k] for row in T)]
    l=len(active)
    u=sum(not marked[2*k+h] for k in active for h in (0,1))
    assert rank(T+both,p)==rank(T+both+[[int(k==j) for j in range(m)] for k in active],p)
    assert A2>=l-r
    assert A1>=rank([v[:n] for v,c in zip(raw,color) if c],p)
    grads=[]
    for query in queries:
        val=[0]*n+query+[0,1]
        df=[row[:n] for row in raw[:n+t+2]]
        for op,i,j in gates:
            x,y=val[i],val[j]
            if op=="*":
                a,b=y,x
                val.append(x*y%p)
            else:
                a,b=1,1 if op=="+" else -1
                val.append((x+b*y)%p)
            df.append([(a*s+b*t)%p for s,t in zip(df[i],df[j])])
        grads.extend(df[j] for j in outs)
    R=rank(grads,p)
    assert R<=w0+2*l-u and A1>=R-w0-u
    assert len(gates)>=2*R-2*w0-r+(m-l)
    return R,w0,r,A1,A2,m-l


def paired(t,d):
    n=t*d
    gates=[]
    def emit(op,i,j):
        gates.append((op,i,j))
        return n+t+2+len(gates)-1
    outs=[]
    for a in range(d):
        terms=[]
        for j in range(0,t,2):
            x=emit("+",a*t+j,n+j+1)
            y=emit("+",a*t+j+1,n+j)
            terms.append(emit("*",x,y))
        row=terms[0]
        for term in terms[1:]:
            row=emit("+",row,term)
        outs.append(row)
    queries=[[int(i==j) for j in range(t)] for i in range(t)]
    got=check(n,t,gates,outs,queries)
    assert got==(n,0,d,n,n//2-d,0)
    assert len(gates)==2*n-d
    return n,len(gates),got


if __name__=="__main__":
    rng=Random(14021)
    full=dead=0
    for _ in range(1500):
        n,t=rng.randint(1,7),rng.randint(1,4)
        r0=n+t+2
        gates=[]
        for j in range(25):
            i=rng.randrange(r0+j)
            k=rng.randrange(r0+j) if rng.randrange(6) else i
            gates.append((rng.choice(("+","-","*")),i,k))
        outs=rng.choices(range(r0,r0+25),k=rng.randint(1,7))
        qs=[[rng.randrange(7) for j in range(t)] for a in range(5)]
        R,w,r,a,b,h=check(n,t,gates,outs,qs)
        full+=int(R==n)
        dead+=int(h>0)
    print("random DAGs, full tested span, with inactive columns",1500,full,dead)
    for t in (2,4,8):
        for d in (1,3,5):
            print("paired (N,S,(R,w0,r,A1,A2,inactive))",paired(t,d))
