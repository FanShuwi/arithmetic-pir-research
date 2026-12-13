# Sharing Frobenius positions across row invariants

This note proves an analytic variant of the correction problem in [PACKETS §1](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/PACKETS.md). The point is the slope in a large joint correction. The old small certificates can have better dimensions for individual small inputs. We use the idea of telescoping the required accuracy from [PACKETS §3](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/PACKETS.md). We will allow many different rows to share one Frobenius position, reserve space for integer carries out of that position, and let a change in accuracy end one run of uses and begin another.

## 1. Lemma

For $d\ge1$ marked rows and accuracy $q\ge0$, it suffices to have
$$
                      b=\left\lceil(5d+13q)/4\right\rceil+2.        \tag{1}
$$
More precisely the proof works from $b=d+W(0,d,q)$ onward, with $W$ defined in (5). In particular at $q=0$ this is $d+\lfloor\log_2 d\rfloor+1$.

Let $x$ be a binary point and $Y_i$ binary rows of the same length. Choose $b$ binary linear forms $\mu_1,\ldots,\mu_b$ and arbitrary binary linear forms $B_1,\ldots,B_d$. There is a binary polynomial function invariant under every independent replacement $Y_i\mapsto Y_i+x$ and equal to
$$
        \left(\prod_{\ell=1}^b(1+\mu_\ell(x))\right)
                      \prod_{i=1}^d B_i(Y_i)+E(x,Y),\qquad
              \deg_x E\le b-q-1.                                  \tag{2}
$$
The total degree in the row bits is at most $3d+2q$. Everything in (2) is a Boolean function. In particular the point forms may be linearly dependent. We state the zero indicator version because it is exactly what the pass needs. The same proof gives the monomial version in §5.

## 2. Normalized variables and one-row approximations

In a fixed binary basis of $K=\mathbb F_{2^b}$ pack the $b$ values of $\mu_\ell(x)$ into $X$ and the same forms on $Y_i$ into $A_i$. Write
$$
                H=2^b-1,\qquad C_i=B_i(Y_i),\qquad v_i=B_i(x).
$$
For the proof first treat $X,A_i,C_i,v_i$ as independent indeterminates, and allow Laurent polynomials in $X$. We build an invariant with leading expression
$$
                              X^H\prod_i C_i .                     \tag{3}
$$
Put $z_i=A_i/X$. The shift in row $i$ is $A_i\mapsto A_i+X$, $C_i\mapsto C_i+v_i$. It sends every $z_i^{2^p}$ to $z_i^{2^p}+1$.

For $j\ge0$ let $\operatorname{Maj}_{2j+3}(T)$ denote the multilinear Boolean majority polynomial on $2j+3$ inputs, evaluated formally over $K$. Explicitly take
$$
 \sum_{|S|\ge j+2}\prod_{\nu\in S} T_\nu
                              \prod_{\nu\notin S}(1+T_\nu).
$$
Its value at $T+\mathbf1$ differs from that at $T$ by 1 as a polynomial identity. Indeed the two sums together expand $\prod_\nu(T_\nu+(1+T_\nu))=1$. Each of its monomials selects at least $j+2$ input slots. Both properties hold after identifying some of the inputs.

Give row $i$ one private exponent position $p_i=i-1$. All other positions to be allocated below lie in $[d,b-1]$. For an ordered list of $2j+1$ additional positions $S_j$, expand
$$
             u+\operatorname{Maj}_{2j+3}
              \big(u,z_i^{2^{p_i}},(z_i^{2^p})_{p\in S_j}\big).
$$
It is affine in the formal input $u$. Define the row polynomial by the following operation on this expansion,
$$
      P_{i,j}:\quad u\,f(z_i)+g(z_i)
                  \longmapsto C_i f(z_i)+v_i g(z_i).               \tag{4}
$$
The resulting polynomial is invariant in its row. Indeed the original expression is invariant under $(u,z_i)\mapsto(u+1,z_i+1)$, so
$f(z_i+1)=f(z_i)$ and $g(z_i+1)=g(z_i)+f(z_i)$. These two identities give exactly the invariance under $C_i\mapsto C_i+v_i$, $z_i\mapsto z_i+1$, with no division by $v_i$.

Write $E_{i,j}=P_{i,j}+C_i$. In any monomial of $E_{i,j}$ let $\epsilon_i$ be one when the slot $u$ is omitted, zero otherwise. An omission contributes one factor $v_i$. The count of selected positions from the private and additional slots, **minus** $\epsilon_i$, is at least $j+1$. This follows from the threshold $j+2$ before any identification. All counting below can be done before cancelling coincident terms.

## 3. Allocation and telescoping

Maintain a pointer $p$ to the start of the current run of shared positions and an integer $k$ bounding the number of previous uses of $p$ in that run. Initially $p=d,k=0$. Put $c(k)=\lceil\log_2(k+1)\rceil$, so $c(0)=0$ and $c(k)$ is the binary length of $k$ for $k>0$. At a given state define **all** $P_{i,j}$ in (4) using
* $S_0=(p)$,
* for $j>0$, put $l=p+c(k+1)$, $p_j=l+2j-1$, and let $S_j$ consist of $p$, the interval $l,\ldots,p_j-1$, and $p_j$.

Thus the first position can be shared with preceding rows and the last with following rows. The $2j-1$ intervening positions are private to this positive step. For $j=0$ the next state is $(p,k+1)$, and for $j>0$ it is $(p_j,1)$. Denote these states by $s_j$. Importantly, in a **difference** $P_{i,j}+P_{i,j-1}$ both approximations are defined at the same current state and use the same suffix state $s_j$.

For $d'$ rows still to be processed and remaining accuracy $t$, a sufficient extra width from the pointer onward is
$$
\begin{split}
 W(k,0,t)&=c(k),\\
 W(k,d',t)&=\max\big(\{W(k+1,d'-1,t)\}\\
 &\qquad\cup\{c(k+1)+2j-1+W(1,d'-1,t-j):1\le j\le t\}\big).
\end{split}                                                       \tag{5}
$$
This reserves final carry space even when no further slot is used. At a positive step the lower approximation for $j=1$ uses just $p$ as its additional slot. For $j\ge2$ the additional positions after $p$ in the lower approximation stop at $l+2j-3<p_j$, so they too fit.

For a path of $d$ steps with $s$ positive choices, the positions beyond the $d$ private ones have cost
$$
                   \sum_{\rm runs} c(k_{\rm run})+
                          \sum_{j>0\ \rm along\ path}(2j-1).
$$
There are $s+1$ runs, including the last. A zero step uses the current run once. A positive step counts once at each of its two ends. Hence $\sum_{\rm runs} k_{\rm run}=d+s$. For all nonnegative integers $k$,
$$
                       c(k)\le k/4+2 .
$$
It is enough to check the starts $k=1,2,4,8,\ldots$ of the constant intervals of $c$. The bound is tight at 4 and 8, and then the right side increases by at least two between successive starts. Since $s\le q$ and $\sum j\le q$ we get
$$
 W(0,d,q)\le(d+s)/4+2(s+1)+2q-s\le d/4+13q/4+2 .
$$
This proves the width bound (1).

With a row index $i$, state $(p,k)$ and accuracy $t$, recursively define
$$
 F(i,p,k,t)=\sum_{j=0}^t D_{i,j}\,F(i+1,s_j,t-j),\qquad
 D_{i,0}=P_{i,0},\quad D_{i,j}=P_{i,j}+P_{i,j-1}\quad(j>0),
                                                                    \tag{6}
$$
using the pair $s_j$ for the next pointer and count, and with value 1 once no rows remain. The result is invariant in every row. The sum of the $D_{i,j}$ equals $P_{i,t}$. Therefore the difference between (6) and $\prod_{\nu\ge i}C_\nu$ is
$$
 E_{i,t}\prod_{\nu>i}C_\nu
     +\sum_{j=0}^t D_{i,j}
           \left(F(i+1,s_j,t-j)+\prod_{\nu>i}C_\nu\right).           \tag{7}
$$
The suffixes in different summands may have different allocations. Iterating (7), each error summand has a prefix of choices $D_{i,j}$, one terminal $E_{i,t}$, and untouched factors $C_\nu$ afterward, with $\sum_{\rm prefix}j+t=q$. A terminal use of $E_{i,t}$ fits (5) by choosing $j=t$ there and ignoring the remaining rows.

## 4. Why the carries retain the claimed accuracy
Start at $(1,d,0,q)$ in (6) and multiply by $X^H$. For a monomial in (7) write $B$ for the ordinary integer sum of $2^p$ over all selected private or additional slots. Set $\epsilon=\sum_i\epsilon_i$, treating an untouched $C_i$ as retained. Upon substituting $z_i=A_i/X$ the dependence on point variables is exactly
$$
                       X^{H-B}\prod_{i:\epsilon_i=1}v_i .            \tag{8}
$$
We prove
$$
                      0\le B\le H,\qquad
                  \operatorname{wt}_2(B)-\epsilon\ge q+1 .           \tag{9}
$$

Each selected private or interior position is used just once. In a run of length bound $k'$ the number $a$ of selected copies of its common starting position lies in $[0,k']$. They occupy at most the $c(k')$ reserved bits and have weight $\operatorname{wt}_2(a)$, at least one if $a>0$. All these ranges are disjoint. When a lower approximation is used for $j\ge2$, its prospective last position is interior to the allocation of the higher approximation and is counted as a private bit. Thus there is no overlap in the binary sum except for uses of a run's starting position. This proves the first part of (9).

For the weight bound, assign the entire contribution of each completed run to the positive step that ends it or to the terminal row. At a positive prefix step this pays at least one if that step selected the old common position, regardless of how many times it was selected earlier. Do not yet count any new common position.
* A zero prefix step is $C_i$ or an error of order zero. If the latter, its selected private bits minus $\epsilon_i$ are nonnegative even ignoring its common position.
* A positive prefix step is a sum of $E_{i,j}$ and $E_{i,j-1}$. In the higher error the threshold count of §2 gives at least $j+1$ after subtracting $\epsilon_i$, and we have deferred at most one new position. In the lower error the corresponding bound is $j$ and there is no new common position to defer. Each gives at least $j$.
* For the terminal error $E_{i,t}$ count both ends, counting the common position only once if $t=0$. A new ending position here will never be used again, and the old common position has the contribution of its whole run. This step gives at least $t+1$.

No run contribution has been spent twice. Summing gives (9). This is the reason for reserving a run through the positive step itself, as opposed to closing it one row earlier.

Because $H$ is a string of $b$ ones, $H-B$ has weight $b-\operatorname{wt}_2(B)$. The degree in the point bits of $X^{H-B}$ is at most this weight by binary Frobenius, including exponent zero with value 1. Adding $\epsilon$ linear factors in (8) still gives degree at most $b-q-1$. Each power $A_i^{2^p}$ is linear in row bits. There are at most $2j+3$ row factors in each row term including any $C_i$, so the total row degree is at most $3d+2q$.

The Laurent polynomial after multiplying by $X^H$ has only nonnegative powers by (7)–(9). Its invariance is a formal Laurent polynomial identity, hence also an ordinary polynomial identity, since the row shifts $A_i\mapsto A_i+X$ and $C_i\mapsto C_i+v_i$ introduce no negative powers. It therefore holds **even at $X=0$**, when a $C_i$ can still change.

## 5. Point indicators and generation

Specialize the indeterminates to the actual packed vectors and bits. Here $X^H$ is the indicator of $X\ne0$. Replacing it in the statement of the leading term by the indicator of $X=0$ only changes the remainder by $\prod_i C_i$, of point degree zero, within the budget. In fact we leave the invariant unchanged. Finally project the resulting field values to bits by a binary-linear functional sending 1 to 1. This proves (2).

If the desired leading part is instead $\prod_\ell\mu_\ell(x)$, expand the product as a sum of zero indicators on sublists. At a deficit $p\le q$ run the construction on $b-p$ positions with accuracy $q-p$. This fits by (1), and also by (5) alone. Indeed $W(0,d,q)-W(0,d,q-p)\ge2p$ for $d\ge1$. On a maximizing path increase an existing positive step by $p$, leaving the run lengths unchanged. If it has no positive step, make its last step equal to $p$, adding $2p-1+c(1)=2p$ to its cost. The resulting error degree still satisfies $(b-p)-(q-p)-1=b-q-1$. Terms of larger deficit can be included in the remainder from the start.

One may generate the binary polynomial by expanding (6) and clearing the Laurent powers. The paths use weak compositions of at most $q$ and at most two choices at a step. Products of the majority expansions have $2^{O(q+d)}$ choices. After Frobenius expansion each selected factor is linear in at most $b$ coordinate forms. There are $O(q+d+b)$ factors including point powers. The total construction and expansion cost on $O(b+d)$ input positions is $2^{O((b+d+q)\log(b+d+2))}$ binary operations. One may find a degree-$b$ irreducible polynomial by enumeration and trial division. The extra field is a local proof and construction device. It does not increase the width of a transmitted symbol.
