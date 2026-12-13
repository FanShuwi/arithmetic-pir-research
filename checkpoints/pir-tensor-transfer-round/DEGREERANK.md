# Entropy of a polynomial list and a test for encrypted PIR replies

The database consists of $N$ uniform independent bits. Computation on both sides may be arbitrary, including arbitrary truth tables as answers. All fields below are for proving lower bounds on ordinary information-theoretic **bit** PIR. There is no field-operation cost in the model.

## 1. A dimension estimate for a common short description

Let $Z$ be uniform on any bit cube and $F=(F_j)$ a finite list of functions into a common field $K$, of multilinear degree at most $d\ge1$ in the bits. Equivalently use the unique squarefree representatives of their restrictions to the cube. Let $R_k$ be the dimension of the degree-$k$ part of the subspace of $\operatorname{span}_K(1,F)$ having degree at most $k$. Thus $\sum_{k=1}^d R_k$ is the affine dimension of the range of the list. With entropies in bits, put
$$
 B_1=1,\qquad B_k=4(3k)^{1/(k-1)} B_{k-1}.
$$
Then
$$
                R_k^{1/k}\ \le\ B_k H(F(Z))
            \quad(1\le k\le d),\qquad \log B_k=O(k).               \tag{1}
$$
No choice of the list is required in advance of the local query. In particular the estimate is over arbitrary characteristic and independent of the input length. The exponent $1/d$ for the top grade is necessary for fixed $d$, as witnessed by all monomials through degree $d$ on $h$ bits, of top dimension $\binom hd$ and entropy $h$.

**Proof.** It suffices to prove the top-grade statement for any list of degree at most $k$. Indeed, take a basis for the degree-at-most-$k$ subspace as new functions of the original list. Their joint entropy cannot exceed the original. For $k=1$ fix all inputs except a set of coefficient pivots. On these $R_1$ bits the map is injective, proving the claim. For $k\ge2$, write $R=R_k>0$. Choose distinct weights $w_j=2^j$ on variables. By elimination, take the $R$ top forms with distinct leading sets of size $k$ ordered by total weight. Write $\mathcal S$ for those sets. Their shadow $\partial\mathcal S$ of $(k-1)$-subsets has at least $R^{(k-1)/k}$ elements. Indeed order a uniform set in increasing order and delete each of the $k$ positions once. The sum of the entropies of the resulting tuples is at least $(k-1)\log R$ by the chain rule and conditioning, and at most $k\log|\partial\mathcal S|$.

Choose a subset $A$ by including each variable at rate $1/k$, with complement $B$. Count the shadow sets $T\subseteq B$ extending by one variable $j\in A$ to a leading set. For each $T$ in the shadow, fixing just one possible extension gives probability $(1-1/k)^{k-1}/k\ge1/(3k)$. Fix a partition with a collection $\mathcal J$ of
$$
                     m\ \ge\ R^{(k-1)/k}/(3k)
$$
such $T$. To each assign one leading row with leading set $T\cup\{j(T)\}$. These rows are distinct, because only one of the $k$ indices of an assigned set belongs to $A$.

Use two independent uniform bit assignments $Y,Y'$ to $A$, and the same remaining input $Z_B$. The new list
$$
                G=F(Y,Z_B)-F(Y',Z_B)
$$
has degree at most $k-1$ in $Z_B$. Form the square coefficient matrix on our $m$ selected row combinations and the columns indexed by $\mathcal J$. For column $T'$ its entries are sums of the coefficients at $T'\cup\{j\}$ multiplied by $Y_j-Y'_j$ for $j\in A$. The determinant as a formal polynomial is nonzero. Indeed first set $Y'=0$. Every term in its expansion has weight at most the sum of the weights of the selected leading sets minus the sum of the column weights. Equality requires each row to use exactly its leading set, forcing the identity permutation and the designated $j(T)$. Its coefficient is a nonzero product.

The determinant has total degree at most $m$ in the $2|A|$ fresh variables. At every bit assignment its multiplicity is at least $m$ minus the specialized rank, by expanding the determinant about that assignment, or eliminating its constant rows. By [Dvir–Kopparty–Saraf–Sudan, Lemma 8](https://arxiv.org/pdf/0901.2529v2#page=9) the **average** multiplicity is at most $m/2$. Thus if $r$ is the actual rank of this minor on a random assignment, $\mathbb E r\ge m/2$. The argument does not require a single bit assignment of full rank.

Apply the inductive assertion to the list for each fixed $Y,Y'$. Since $0\le r\le m$,
$$
 \frac{m^{1/(k-1)}}{2B_{k-1}}
 \le \frac{\mathbb E r^{1/(k-1)}}{B_{k-1}}
 \le H(G\mid Y,Y') \le 2H(F(Z)).
$$
The last inequality uses the two ordinary lists at uniform inputs. Substitution of $m$ proves (1), including in characteristic two. Finally $\log B_k=2(k-1)+O(\log^2(k+1))$.

**Predicting instead of listing.** Suppose each $F_j$ individually can be predicted from a single $h$-bit symbol $Y_0$ with probability of disagreement at most $\eta\le1/2$. For any sublist of $m$ of them,
$$
              H(F_{\rm sub})\le
              h+m\big(H_2(\eta)+\eta\log L\big),                  \tag{2}
$$
where $L$ bounds the largest range cardinality on the actual inputs, always at most $2^N$ on $N$ bits. Record the discrepancy indicators and if needed the correct values. This step precedes all changes of basis or derivatives. A linear combination of many well-predicted functions need not have the same individual error.

For example take $m\le N$, $\eta\le N^{-3}$, and write $h'=h+3$ for sufficiently large $N$. If
$$
                r_* = \sum_{k=1}^d (B_k h')^k < N ,              \tag{3}
$$
the **entire list** has dimension modulo constants at most $\lfloor r_*\rfloor$. Otherwise choose $\lfloor r_*\rfloor+1\le N$ linearly independent members modulo constants, contradicting (1)–(2). For $\eta\le N^{-\beta}$ and any fixed $\beta>0$ over a fixed finite field the same argument works if $r_*=N^{o(1)}$, by stopping at a sublist of size at most $\lfloor N^{\min(1,\beta/2)}\rfloor$. Over any field one can use $\log L\le h$ for the range of an exactly given function of the bits received.

## 2. Application to simultaneous PIR

Use the simultaneous model of [DICTIONARY](DICTIONARY.md). The client can choose arbitrary queries before seeing replies, using as many random bits as desired. Both actual answers can be completely nonlinear, with fixed bit lengths at most $v$. No restriction on how many of these bits the client may read. Consider a submeasure of actual tapes of average mass $\delta=\Omega(1)$ after the marginal trimming, with common query upper bounds on both sides. The following is a sufficient hypothesis.

On each retained tape for $i$, there exist functions of the database $F_e,G_e$ over a single field $K$, with
$$
                        X_i=F_e(X)+G_e(X)                        \tag{4}
$$
identically. Each is individually predictable on uniform databases from the corresponding end's actual answer with error at most $N^{-3}$. The prediction rules can use the whole tape. At each name the functions on that side have degree at most $d$ in a **common** set of uniform bit coordinates. Different names, even on different sides of one edge, may take different bijections of the database cube. The identity (4) is always tested on the same underlying database. This permits arbitrary unused bits and functions depending on the choice of partner.

Take $r_*$ from (3) with $h=v$. If $r_*=N^{o(1)}$ then
$$
    \boxed{\displaystyle
     \min_s U_s=\Omega_\delta\left(
          \frac{\log^2 N}{\log(2+\log N)+d\log(v+3)+d^2}
                       \right).}                                 \tag{5}
$$
Indeed, apply (1)–(3) to the list of all such $F_e$ at a name, and likewise to the other side. The local dimensions **modulo constants** are at most $r_*$. Map every function $f$ to the $N$-vector $(f(e_j)-f(0))_j$ where $e_j$ is the original database with only bit $j$ set. This is a linear map killing constants, so every local image still has dimension at most $r_*$. Equation (4) gives precisely the standard basis in the sum of the two images at every retained edge. Apply (6) of [DICTIONARY](DICTIONARY.md) with $M=N$, mass $\delta$, and $r=\lceil r_*\rceil$ using the same numerical argument. We did not ask the approximate predictors to work on any of these particular sparse databases.

In particular, even for $d=o(\sqrt{\log N})$ and $v=\log^{O(1)}N$ each upload costs $\omega(\log N)$. For fixed $d$ and polylogarithmic $v$ both uploads are $\Omega(\log^2 N/\log\log N)$. The proof is compatible with growing $v$ far beyond what can be handled by listing all $2^v$ possible functions in a basis.

**When only one side is given a polynomial promise.** Suppose the actual decoder on the relevant tapes adds two arbitrary readings over $K$ and has average error at most $N^{-5}$. It suffices that one reading on most such tapes is itself a degree-$d$ polynomial in the original bits (or is $N^{-4}$-close on uniform inputs). Indeed discard tapes with conditional database error above $N^{-4}$ at total mass cost at most $1/N$. Take $F_e$ to be that polynomial and $G_e=X_i-F_e$. The other reading predicts $G_e$ within $2N^{-4}$, and $G_e$ has the required degree for $d\ge1$. The endpoint that supplies the polynomial can vary if every such polynomial uses ordinary database coordinates. If the near-correct decomposition is known on all tapes and TV bounds are each $N^{-5}$, the retained mass is $1-o(1)$. No conditional privacy is assumed.

Even for unrestricted joint decoding, if **real** local tests $f_{iab}(\cdot,\beta)$ and $f_{iab}(\alpha,\cdot)$ of [DICTIONARY §1](DICTIONARY.md) have degree at most $d$ in local charts on their own input, their exact joint entropy at a name is at most $v$. By (1) they have dimension at most $1+r_*$ locally. The common-embedding proof then gives
$$
                    (1+r_*) (1+u+\log(2+r_*))\gtrsim_g N
$$
without a record. That is a different, real-degree hypothesis. Taking binary algebraic degree of the tests cannot be substituted here. For example arbitrary parities on $v$ bits have binary degree one and can give $2^v$ orthogonal real signs.

## 3. Scope

The binary conclusion includes one role using any bounded-degree reading **after** arbitrary coding of its answer and a different choice of that reading for every partner. The raw bits need not have low degree. Conversely a degree-one *list* with a subsequent arbitrary nonlinear joint decoder is already treated by the linear-measurement work reviewed in [PRIOR](PRIOR.md), and is not the same hypothesis. An arbitrary deterministic correct joint decoder need not admit (4) with two predictable low-degree readings. Thus (5) does not give a superlogarithmic lower bound for all PIR. These estimates are information arguments. They do not require the client or the servers to find a basis, the changing charts, or the list of predictions efficiently.
