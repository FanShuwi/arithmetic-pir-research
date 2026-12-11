"""Integer all-seed and named-marginal check; small genuine subset-sum base."""
from collections import Counter
from itertools import product

N, B = 4, 2
U = range(1 << N)
Z = range(B)
S = range(4)
slots = list(product(S, S, (0, 1), S))
ones = [tuple(int(j == k) for j in range(N)) for k in range(N)]


def weights(s, t):
    # Native entries 0 or 1 for each (W,A,B). No 3rd-party dependencies.
    return [[((m + 1)*(s+1)*(j+2) + (s ^ j) + t) >> (t % 3) & 1
             for j in range(N)] for m in Z]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def bank(mask, seed, x, role):
    W,A,Bb = [weights(seed,t) for t in range(3)]
    ax,bx = [[dot(row,x) for row in rows] for rows in (A,Bb)]
    y = [x[j]-sum(W[r][j]*(ax[r]+bx[r]) for r in Z) for j in range(N)]
    return sum(y[j] for j in range(N) if mask & (1 << j)), (ax if role==0 else bx)


def main():
    answers = {(mask,seed,j,role): bank(mask,seed,x,role)
               for mask,seed,(j,x),role in product(U,S,enumerate(ones),(0,1))}
    first=None
    equalities=0
    for i in range(N):
        marg=[Counter(),Counter()]
        for mask,(s0,s1,h,other) in product(U,slots):
            s=(s0,s1)
            u=(s0,other) if h==0 else (other,s1)
            nxt=mask^(1 << i)
            # The j copied slot is identified by the client coin, not sent.
            marg[0][mask,s]+=1
            marg[1][nxt,u]+=1
            for j in range(N):
                ay,ax=answers[mask,s[h],j,0]
                by,bx=answers[nxt,u[h],j,1]
                W=weights(s[h],0)
                out=(1 if (mask >> i)&1 else -1)*(ay-by)
                out+=sum(W[r][i]*(ax[r]+bx[r]) for r in Z)
                assert out == (i==j)
                equalities+=1
        if first is None:
            first=marg
        assert marg==first
    print('integer unit coefficients',equalities,'honest true draws',equalities//N,
          'full named marginal at each role',len(first[0]),'all targets equal')


if __name__ == '__main__':
    main()
