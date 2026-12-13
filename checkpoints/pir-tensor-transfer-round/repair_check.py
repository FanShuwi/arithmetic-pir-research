"""Count full incoming laws and every ordinary decode using integers."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations


def mul(a,b):
    # Binary field with modulus x^8+x^4+x^3+x+1.
    r = 0
    while b:
        if b & 1:
            r ^= a
        a = (a << 1) ^ (0x11b if a & 128 else 0)
        b >>= 1
    return r


def tv(rows, den):
    return max(Q(sum((a-b).values()), den) for a,b in combinations(rows, 2))


def check(p, D):
    """With dyadic denominator den. The two choices are invisible to
       the other side. Test the marginal condition for each own tape."""
    den = sum(p[0].values())
    assert all(sum(a.values())==den for a in p) and len(p)<=D
    assert den>0 and den&(den-1)==0
    names = sorted(set().union(*(set(row) for row in p)))
    base = [max(a[w] for a in p)*(D-1) for w in names]
    residual = D*den-sum(base)
    assert residual >= 0
    base[0] += residual
    double_hit_bug = False
    for i,a in enumerate(p):
        for w,d in zip(names,base):
            R = d-(D-1)*a[w]
            assert R>=0
            for guess in range(D):
                observed = sum(d if guess==i else D*(R if other==i else a[w])
                               for other in range(D))
                assert observed==D*d
            # A wrong implementation that ignores the double hit exception.
            double_hit_bug |= (D-1)*d+D*R != D*d
    return double_hit_bug


def adaptive():
    # Original client coin r supplies an ordinary 3-bit mask and 5 bits
    # of private randomness. One rare left leak. The second upload uses
    # the real first answer. A failed tape depends on the database.
    N = 3
    D = 4
    M = 256
    product = [[mul(x,y) for y in range(M)] for x in range(M)]
    assert all(sorted(row)==list(range(M)) for row in product[1:])
    calls, flags, wrong = 0, 0, 0
    old_tv, new_tv = [0,0], [0,0]
    bugs = [0,0]
    for X in range(1<<N):
        history = {}
        counts = [[Counter() for _ in range(N)] for _ in range(2)]
        bad = defaultdict(set)
        for i in range(N):
            e = 1<<i
            for r in range(M):
                a = r>>5
                A = (a, 1+i if r==255 else 0)
                reply = (a&X).bit_count()%2
                B = (a^e, reply^(r&1))
                answer = reply ^ ((B[0]&X).bit_count()%2)
                # The unprotected client guesses zero on tape zero.
                decoded = 0 if r==0 else answer
                if decoded != X>>i&1:
                    bad[A].add(r)
                    wrong += 1
                history[i,r] = (A,B,decoded)
                counts[0][i][A] += 1
                counts[1][i][B] += 1
        lens = {t:max(0,max(k[t] for k in counts[0]).bit_length()-2)
                for t in set().union(*counts[0])}    # L=2
        law = [[Counter() for _ in range(N)] for _ in range(2)]
        for (i,r),(a,b,answer) in history.items():
            d = lens[a]
            for sigma in range(M):
                bucket = product[r][sigma]>>(8-d)
                mark = any(product[z][sigma]>>(8-d)==bucket for z in bad[a])
                final = (X>>i)&1 if mark else answer
                assert final==X>>i&1
                # Every outgoing bit on either server is a deterministic
                # function of this stream at the fixed X.
                law[0][i][a,d,sigma,bucket] += 1
                law[1][i][b,mark,i if mark else 0] += 1
                flags += mark
                calls += 1
        for s in range(2):
            old_tv[s] = max(old_tv[s],tv(counts[s], M))
            new_tv[s] = max(new_tv[s],tv(law[s], M*M))
            bugs[s] += check(law[s],D)
    assert wrong>0 and flags>0 and all(bugs)
    print('adaptive N=3, erroneous (word,index,tape)',wrong,
          'checked with hash seed',calls,'flags',flags)
    print('old, flagged TV',*[list(map(str,p)) for p in [old_tv,new_tv]])
    print('words that expose the wrong double-hit rule, by role',bugs)


def one_way():
    # All database words are also possible masks. B flips its own
    # dot product exactly when its entire name equals the word.
    N,D = 12,16
    M = 1<<N
    T = 32*M
    # Bit k in a packed integer represents a database k.
    coord = [sum(1<<x for x in range(M) if x>>j&1) for j in range(N)]
    dot = [0]
    for v in coord:
        dot.extend([v^f for f in dot])
    assert len(dot)==M
    failing = [0]*M
    for i in range(N):
        for r in range(M):
            b = r^(1<<i)
            error = dot[r]^dot[b]^(1<<b)^coord[i]
            assert error==1<<b
            failing[r] |= error
    assert all(x.bit_count()==N for x in failing)
    counters = Counter()
    # At word X retain r=X xor t with t not a unit. B's empirical
    # laws at X are common translates of the laws below at 0.
    for t in range(M):
        if t.bit_count()!=1:
            counters[t] = T//(M-N) + (len(counters)<T%(M-N))
    assert sum(counters.values())==T
    laws = []
    for i in range(N):
        laws.append(Counter({t^(1<<i):w for t,w in counters.items()}))
    excess = Q(sum(max(c[b] for c in laws) for b in range(M)),T)
    assert 1<excess<=Q(D,D-1) and check(laws,D)
    print('one-way N=12, original label/slot pairs with some failing input',
          N*M,'ordinary decodes verified in parallel',N*M*M)
    print('retained per word',M-N,'tickets',T,
          'envelope mass',str(excess),'TV before repair',str(tv(laws,T)))


if __name__=='__main__':
    adaptive()
    one_way()
