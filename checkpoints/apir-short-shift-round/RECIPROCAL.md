# Trading a group of decoder variables for new shifts

All logarithms are binary. The two servers hold identical copies of $N$ records in a publicly specified $K=\mathbb F_{2^e}$. We use the prime-field embedding of bits in $K$. Masks, direction calculations, shifts and every formal series in the construction below are binary. A record may be an arbitrary element of $K$. Public coding and bit operations are allowed. The binary case $e=1$ already gives the bit communication result. In particular one may take $e=\lceil\sqrt{\lceil\log N\rceil}\rceil$.

## 1. Input identity

Let $n=\lceil\log N\rceil$ and let $x\in\{0,1\}^n$ denote the requested label. The input to the transformation is any identity
$$
                 F_X(x,y)+F_X(x,y+\delta(x))=X_x                 \tag{1}
$$
for every database $X$, label and $y\in\mathbb F_2^u$. Here $\delta$ is a public map to $\mathbb F_2^u$. In the Boolean variables $x,y$, suppose $F_X$ has degree at most $r$ in $x$ and $D\ge1$ in $y$, separately. It can have $K$-valued coefficients. The identity also works on a subset of the labels. The two inputs need not be the unshifted and shifted versions of a prescribed set of independent assignment tables. We will use the form with monomials in $x$ itself. In particular, there is a single public $x$ for **all** database columns.

## 2. A reciprocal that contains all the required monomials

Choose $1\le t\le r$, $h\ge1$, $b=\lceil\log_2(\max(n,2))/h\rceil$, $B=2^b$. Assign to positions $i\in[n]$ distinct vectors $d_i$ from $\{0,\ldots,B-1\}^h$ using the digits of $i-1$. Use formal variables $W,Z_1,\ldots,Z_h$ and the notation $Z^c=\prod_j Z_j^{c_j}$. Put
$$
 \ell_x(Z)=\sum_i x_i Z^{d_i},\quad L_x=1+W\ell_x(Z),\quad
 M=\sum_{\nu=0}^{t-1} B^\nu,\quad
 Q_x=L_x^{-1}=\sum_{k=0}^M W^k\ell_x(Z)^k .                       \tag{2}
$$
All identities of series are in the ring over $\mathbb F_2$ modulo $W^{M+1}$ and $Z_j^{B^t}$ for every $j$. These truncations discard no coefficient used in (2), since $(B-1)M=B^t-1$. Let
$$
 \mathcal I=\{(k,c):0\le k\le M,\ 0\le c_j<B^t\},\qquad
 P=|\mathcal I|=(M+1)B^{th}.                                      \tag{3}
$$
Every entry in this rectangle may be paid for, even if it vanishes identically.

For each nonempty $T\subseteq[n]$ of size at most $t$, list its members in increasing order and repeat the first as necessary to obtain $i_0,\ldots,i_{t-1}$. Define
$$
       c(T)=\sum_{\nu=0}^{t-1}B^\nu d_{i_\nu},\qquad
       \pi_T=[W^M Z^{c(T)}].
$$
Then $\pi_T Q_x=x^T=\prod_{i\in T}x_i$. Indeed
$$
 \ell_x^M=\prod_{\nu<t}\Big(\sum_i x_i Z^{B^\nu d_i}\Big).
$$
This uses Frobenius for the power $B^\nu$ and the actual Boolean values of $x_i$. Each coordinate is a base-$B$ concatenation without carries. Thus the selected coefficient has exactly one ordered choice of positions. Duplicating a selected bit preserves its value. For $T=\varnothing$ take $\pi_\varnothing=[W^0 Z^0]$. All projections use one common $Q_x$.

## 3. New physical queries

Draw an independent uniform binary vector $y$ of length $u$ and independent uniform coefficient arrays $Y_1,\ldots,Y_u$ on $\mathcal I$. The first query is $(y,Y)$. The second is
$$
          \left(y+\delta(x),\ (Y_j+\delta_j(x)Q_x)_{j\le u}\right). \tag{4}
$$
The filled upload length is $U=u(1+P)$ bits per site. For a fixed label this is a translation of the entire binary query. Both queries have the identical uniform law for all labels. There is no public parameter chosen from the target and no revealed evaluation point of a secret polynomial.

The constant coefficient of $Q_x$ is one. To save exactly $u$ bits per site one may identify $[W^0 Z^0]Y_j=y_j$ and send just the arrays, sampling their bits independently. This subspace is closed under (4) and the entire array is still uniform at either site. We use this version below, so **$U=uP$**. In subsequent transformations the variables $y_j$ in the polynomial mean this same coefficient. Unused coordinates of the rectangle can be kept even after this identification.

## 4. Local identity and answer dictionary

Take one term $\alpha(X)x^A\prod_{\nu=1}^d y_{j_\nu}$ with $d\le D$. Split $A=S\sqcup T$ with $|T|=\min(t,|A|)$ by a fixed rule, so $|S|\le r-t$. The coefficient $\alpha(X)$ will be carried through by linearity. For the indicated $j$ put
$$
                           I_j=y_j+L_xY_j.
$$
Under (4), $I_j$ is unchanged, since $\delta_j+L_x\delta_j Q_x=0$. Thus we can add the invariant
$$
                   x^S\pi_T\left(Q_x\prod_{\nu=1}^d I_{j_\nu}\right)
$$
to the original term with $\alpha$ factored out. Its all-$y$ term cancels the original term. The new term with the same two-query difference is
$$
  x^S\pi_T\left(
    \sum_{\emptyset\ne J\subseteq[d]}L_x^{|J|-1}
       \prod_{\nu\in J}Y_{j_\nu}
       \prod_{\nu\notin J}y_{j_\nu}
           \right).                                                \tag{5}
$$
For $d=0$ this is zero, which is valid because the term had zero difference. All operations respect the truncation ideal. No divisions at a numerical value of $Z$ or $W$ occur. One may replace the single $y_j$ by any fixed binary linear form in $y$, provided one uses the same linear form in the $Y_j$. Thus a server can evaluate the lifted lookups without expanding their products in all $u$ variables.

Now use
$$
 L_x^{s-1}=\sum_{k=0}^{s-1}\binom{s-1}{k}W^k
               \sum_c Z^c\, H_{k,c}(x),\qquad H_{k,c}(x)=[Z^c]\ell_x^k .
$$
The binomial coefficients are binary. In (5) the dependence on the label is entirely through
$$
             x^S H_{k,c}(x),\qquad |S|\le r-t,\quad
       0\le k\le D-1,\quad 0\le c_j\le k(B-1).                     \tag{6}
$$
These functions are allowed to have Boolean degree higher than $r-t$. This is essential. Counting only a worst degree as in an ordinary table of all low-degree monomials would lose the gain.

Both servers compute coefficients on the **same** list (6). For a choice $J$ in (5), with $s=|J|$, add to slot $(S,k,c)$ the value
$$
 \alpha(X)\binom{s-1}{k}\,
 \pi_T\left(W^k Z^c\prod_{\nu\in J}Y_{j_\nu}
        \prod_{\nu\notin J}y_{j_\nu}\right).
$$
In particular $\pi_T$ is determined by the term, not sent or selected by the client. All terms with the same slot are summed, including those from different records. The following filled answer length per server suffices, measured in elements of $K$:
$$
 V=\left(\sum_{j=0}^{r-t}\binom nj\right)
                      \sum_{k=0}^{D-1}\bigl(1+k(B-1)\bigr)^h .      \tag{7}
$$
The client evaluates (6) on its label, contracts **both** replies and adds. The result is $X_x$ by (1) and invariance. No server needs $x$ for its answer algorithm. For every $X$ all its local computations, messages, response and fixed timing can be taken to be deterministic functions of its query and public inputs. The worst correctness error and the two maximum full-view statistical distances are all zero. This uses one simultaneous round and no shared secrets or database hints.

For each of the two sites the ordinary wire lengths are $U$ uploaded bits and $eV$ downloaded bits. Thus the bit total is $2U+2eV$. When using only full-width native words, they are $\lceil U/e\rceil$ and $V$ elements, respectively. Each word is $e$ bits and the padded wire total is $2e(\lceil U/e\rceil+V)$. The client sends zero padding in the final partial word. This costs less than $2e$ extra bits across the two sites. This conversion assumes public packing, not an opaque-field interface.

## 5. Asymptotic trade

Assume $D\le n^{O(1)}$, $a=\lceil\log_2(n+2)\rceil$, $r\le a+O(1)$ and $1\le t\le r$. With $h=\lceil\sqrt a\rceil$,
$$
 \log P\le thb+(t-1)b+2=t a+O(a^{3/2})\quad\text{as an upper bound},
 \qquad
 \log\left(\sum_{k<D}(1+k(B-1))^h\right)=O(a^{3/2}).
$$
Here $hb\le \log_2 n+h$ for $n\ge2$. Thus
$$
          \log U\le\log u+t a+O(a^{3/2}),\qquad
          \log V\le(r-t)a+O(a^{3/2}).                               \tag{8}
$$
The first bound pays for the other endpoint's new masks as well as the original masks when used in the two-site total. A single $Z$ would make the extra $W$ range expensive. Splitting the base-$B$ address into $h$ digits is what makes that cost lower order.

In particular an input with $\log u\le\beta a^2+o(a^2)$ and $r=a+o(a)$ for $\beta<1$ admits the balanced exponent $(1+\beta)/2$ by taking $t=\lfloor(1-\beta)a/2\rfloor$. The extreme choice $t=r$ allows $\log V=O(a^{3/2})$. With $h=1$ instead, that same extreme makes $V$ polynomial in $n$ at the expense of $\log P\le 2ra+O(a)$. The extremes alone do not give the balanced total. All these statements charge the filled lists, without assuming uniform richness of any set of answers.

## 6. Checks and scope

The proof uses the formal reciprocal and the empty-selection cancellation principle also used in [the earlier short-extension terminal](https://github.com/FanShuwi/arithmetic-pir-research/blob/bea36240dd1b26d4387ec765d1049897e049bb98/checkpoints/apir-short-extension-round/native/TERMINAL.md). The changes are the Frobenius digit address, a single series for all supports, and a new shift acting on a two-ended design. The outputs used at the client are coefficients of powers of **one** public linear form, shared across every $T$. They are not independent tables indexed by projected subsets. The algebra works on binary arrays even if $e=1$.

For a byte-for-byte replay see [REPLAY](REPLAY.md). Exact finite experiments do not certify the large-parameter input design. Its dependence on the cited prior work and its costs are stated separately in [BOUND](BOUND.md).
