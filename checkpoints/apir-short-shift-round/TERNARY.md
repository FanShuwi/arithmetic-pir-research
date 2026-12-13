# Tight one-sided scalar communication over the ternary field

This concerns the **one-sided pure-translation** model of [TRANSLATIONS §1](TRANSLATIONS.md). It can use one scalar reply and a list on the other side. All masks have ternary additive shifts. The total cost for fixed ternary word degree is $\Theta(N^{1/3})$ bits. This is an independent result for a restricted class. The unrestricted binary construction in [TOTAL](TOTAL.md) uses much less communication.

## 1. Seven families of Walsh characters

Take $b=\lceil(\log_2 N)/3\rceil$ with $N\ge2$. Pad with zero records to $N'=2^{3b}$. Write $x$ and $s$ as binary $3$ by $b$ matrices. Over $K=\mathbb F_{3^e}$ put
$$
                    \chi_s(x)=(-1)^{\langle s,x\rangle},
$$
where the pairing is the binary dot product of all entries. The elementary identity $\chi_s\chi_{s'}=\chi_{s+s'}$ uses **binary** addition of labels. The function $f(x)=X_x$ has the expansion
$$
       f(x)=\sum_s \widehat f(s)\chi_s(x),\qquad
       \widehat f(s)=\frac1{N'}\sum_z X_z\chi_s(z).
$$
Indeed $\sum_s\chi_s(x+z)$ is $N'$ when $x=z$ and zero otherwise by pairing along a coordinate on which the two differ. The power of two $N'$ is a unit in $K$.

Use as labels the set $D$ of binary matrices of rank at most one. Thus
$$
       D=\{u a^T: 0\ne u\in\mathbb F_2^3,\ a\in\mathbb F_2^b\},\qquad
                         m=|D|=1+7(2^b-1).
$$
The zero label occurs just once. Use $m$ ternary variables $Y_t$ with shifts $\delta_t(x)=\chi_t(x)\in\mathbb F_3$.

For each $s$, decompose it using each unordered basis $B$ of $\mathbb F_2^3$. If $v_u^T$ is the dual functional for $u\in B$, set
$$
       t_u=u v_u^T s,\qquad \sum_{u\in B}t_u=s,\qquad
       P_s(Y)=\sum_B\prod_{u\in B}Y_{t_u}.
$$
There are $7\cdot6\cdot4/6=28$ bases by ordinary integer counting. Repeated labels within a term, even three zero labels, are allowed. Use positional products and sums throughout.

## 2. What the shift does

For each $s$ we have
$$
 P_s(Y+\delta(x)) =
       \chi_s(x)+P_s(Y)+\sum_{t\in D}\chi_t(x)\,\partial_tP_s(Y).    \tag{1}
$$
Here $\partial_t$ is the formal first derivative, counting each position. To prove (1), expand the three factors.
* Choosing all three shift values gives $28\chi_s=\chi_s$.
* Choosing no shift or one shift gives $P_s$ or its first-derivative sum.
* In terms with two shifts fix the unshifted basis vector $u$ and the plane $L$ spanned by the other two basis vectors, with $u\notin L$. This fixes $v_u$ and $t_u$ since $v_u$ is 1 on $u$ and zero on $L$. The term is $Y_{t_u}\chi_{s+t_u}(x)$ for all three unordered bases of $L$. Their sum vanishes in characteristic three.

These statements concern the actual combined coefficients. The cancellation holds for every mask, including every coincidence of the three row names.

## 3. Two real sites and exact counting

Form $P_X=\sum_s\widehat f(s) P_s$ and let $e_0$ denote the unit vector for the zero label. The client samples $Y$ uniformly in $\mathbb F_3^m$. The protocol is simultaneous.

| Site | Upload | Reply |
|---|---|---|
| L | $Y+\delta(x)$ | $P_X(Y+\delta(x))$ |
| R | $Y$ | $\nabla P_X(Y)+P_X(Y)e_0$ |

Subtract from the left scalar the dot product of the right list with $\delta(x)$. The result is $X_x$ by (1) and $\chi_0=1$. Each site always receives a uniform $m$-trit vector, and its local computations and reply are deterministic from that vector and the fixed database. The schedule and lengths can be fixed. Correctness error is 0 for every seed. The left and right complete-view statistical distances are each 0 for every pair of targets and every database.

Each native word has $e$ trits. L and R each receive $m$ trits. They return $1$ and $m$ native words respectively. With dense separate coding of each physical message the transmitted bit count is
$$
  2\lceil m\log_2 3\rceil+\lceil e\log_2 3\rceil+\lceil em\log_2 3\rceil .
$$
With a native word interface each upload uses $\lceil m/e\rceil$ words, and the complete cost is
$$
          2\lceil m/e\rceil+1+m
      \quad\text{words of }\lceil e\log_2 3\rceil\text{ bits each}.
$$
Use a public basis, padding both uploads independently. No field other than the chosen ternary extension is needed for the answers. The binary labels are bookkeeping. There is no database advice, shared secrecy or computational assumption. In particular at $e=1$ the wire counts are $(m,m,1,m)$ ternary symbols. For $N=2^{3b}$ the sum is $21N^{1/3}-17$ ternary symbols. All label operations, derivatives and Walsh transforms can be carried out in polynomial time in $N$ for fixed $e$.

For any fixed $e$, the lower bound of [TRANSLATIONS §2](TRANSLATIONS.md) for the same exact architecture gives $N\le u+\binom{d+2}{3}$ where $u$ is the number of ternary coordinates in the common mask, and $d$ is the dimension over the prime field of the decoder space including the constant and the prime components of its coefficients. This follows by using the $N$ unit databases. With $V$ words in the other reply, $d\le1+eV$. The scalar site returns one word and the client combines the other site's entries using functions of the target alone. Hence $\Omega(N^{1/3})$ bits are necessary in this architecture with the stated mask and response accounting. Together with the displayed construction this gives the claimed order. It places no such lower bound on having target-dependent weights at both sites, or on using other actions on the queries.

[ternary.py](ternary.py) checks the formal identity for all characters through $b=4$. For $b=1$ it checks all $3^8$ masks, all eight targets and every Walsh column. The example on 57 records over $\mathbb F_9$ uses $b=2$, hence $m=22$, with 11 words uploaded to each site and 1 and 22 words downloaded. This is 45 four-bit words or 180 bits. Independent dense coding of each message uses 144 bits. Record 13 yields the scalar 8 and dot product 4, decoded as 4 in the digit convention of [ternary.log](ternary.log). The client knows the shift and subtracts digitwise modulo three.

## 4. Independent Boolean-degree form of the ternary step

The preceding construction gives the smaller actual list by selecting low **matrix rank** frequencies. Here is a separate version using Boolean monomials. This illustrates how close to the factor three of [TRANSLATIONS](TRANSLATIONS.md) one can get in ordinary point degree, without Walsh frequencies of high weight.

Fix $b\ge1$ and $w=3b+1$. Write $d_T=x^T$ for Boolean $x\in\{0,1\}^w$ viewed in $\mathbb F_3$ and all $|T|\le b+1$. Use a common variable $Y_T$ for each direction. There is a homogeneous cubic $P$ satisfying
$$
           P(Y+d)=x^{[w]}+P(Y)+\sum_T d_T\partial_T P(Y).           \tag{2}
$$
Thus the degree $3k-2$ falls to $k$ for $k=b+1$.

Take any partition of the positions into three sets $A,B,C$ of size $b$ and a pivot $j$. For $T\in\{A,B,C\}$ write $U_T=Y_T,V_T=Y_{T\cup\{j\}}$. Define
$$
 P_{A,B,C;j}= V_A V_B V_C+
       \sum_{T\in\{A,B,C\}} (U_T-V_T)\prod_{S\in\{A,B,C\}\setminus\{T\}}V_S .
$$
When expanded at $Y+d$, its scalar term is $x^{[w]}$ and its part linear in $Y$ is
$$
         W_A+W_B+W_C,\qquad W_T=Y_T x^{[w]\setminus T}.
$$
Indeed the shift of $U_T-V_T$ is $x^T(1-x_j)$, which is killed by either of the other shifted factors since $x_j(1-x_j)=0$. Retaining $U_T-V_T$ and shifting the other two cancels the retained $V_T$ term of the first product and leaves precisely $W_T$. The part quadratic in $Y$ always has the desired first-derivative form.

For adjacent $b$-sets $C,C'$ differing by one exchange, split the complement of $C\cup C'$ into two $b$-sets $A',B'$. The difference of the two corresponding cubics on $(A',B',C)$ and $(A',B',C')$, each with the unique remaining pivot, has scalar term zero and linear part $W_C-W_{C'}$. Every two $b$-sets can be connected by at most $b$ exchanges. Starting from $P_{A,B,C;j}$ use these differences to change the retained $W_B$ and $W_C$ both to $W_A$. Their sum is now zero in characteristic three, proving (2).

For every subset of at most $w$ positions one can pad missing positions with constant ones, identifying equal names after padding. Summing unit monomials gives the scalar protocol with a common list of $\sum_{i=0}^{k}\binom{w}{i}$ ternary masks, a scalar on L and the same list length on R. The communication and full-view bounds of §3 hold with this new list length. This version is used only for the degree comparison.
