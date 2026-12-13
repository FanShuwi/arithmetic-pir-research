# Compressing an arbitrary pair of correlated queries

This reduction removes the shift requirement in [PAIRS](PAIRS.md). It also allows the decoder variables to be **private joint functions of both queries, the target and the client's coins**. The initial description below is an identity to be compiled. Neither server gets to see both queries, the joint auxiliary variables, or the entire other server's message.

## 1. Input

A client on target $x$ draws a triple
$$
                    (q_L,q_R,h) \sim P_x .
$$
Write $u_L,u_R$ for the query lengths in bits, and let $h$ consist of $m\ge2$ bits. The client knows the triple before the simultaneous transmission. The joint law is unrestricted. In particular neither query has to determine the other at a given $x$. For a database $X$ over a public binary extension $K=\mathbb F_{2^e}$ suppose
$$
              F_L(X,q_L,h)+F_R(X,q_R,h)=X_x                         \tag{1}
$$
with error at most $\epsilon$ for each database and target. For each fixed query and database the two functions must have Boolean degree at most $r$ in $h$, with $K$-valued coefficients. They may be specified by exhaustive tables. It suffices that they admit such extensions off the support. Define $\eta_s=\max_{x,x'}{\rm TV}((q_s)_x,(q_s)_{x'})$ separately for each side. The basic version assumes fixed bit lengths, or a fixed-width encoding of all visible query information.

Set $u=1+\max(u_L,u_R)$ and put $y_s=(s,q_s,\text{padding})$ where $s=0,1$ encodes the side. Use a **common** polynomial
$$
             F(X,(s,t),h)=(1+s)F_L(X,t_L,h)+s F_R(X,t_R,h)
$$
reading the appropriate prefixes of $t$. Each coefficient in the $h$-expansion has a Boolean expansion in the query bits, so one can take the mask-degree bound $D=u$. A smaller explicit mask degree of this common polynomial can be used instead. Take $D\ge1$. No assumption on linearity in the database is needed. The tag is fixed at its own end and is charged in the lengths below. If the same polynomial already works on both query domains the tag can be dropped.

## 2. One transformation

Use the common grid $P$, $Q_h=(1+W L_h)^{-1}$ and maps (3)–(9) of [PAIRS](PAIRS.md), with $m$ in place of $n$. For each coordinate $j$ set the constant coefficient of the left array $Y^L_j$ to $(y_L)_j$. Sample all nonconstant coefficients independently and uniformly, independently of the triple. Compute
$$
                  Y^R_j=Y^L_j+((y_L)_j+(y_R)_j)\,Q_h .              \tag{2}
$$
This sets the right constants to $y_R$. In the truncated ring the two arrays have the same value of
$$
                   I_j=(y_s)_j+(1+W L_h)Y^s_j .
$$
This equality is pointwise on the single realized edge. It makes every added polynomial in PAIRS (8) equal on its two endpoints. Thus if $F'$ is obtained by applying (9) to the common polynomial, then for **every** realized triple and every new choice of the nonconstant coefficients,
$$
 F'(X,Y^L,h)+F'(X,Y^R,h)=F(X,y_L,h)+F(X,y_R,h).                    \tag{3}
$$
This is also why combining the two functions before adding any invariants matters. An invariant added only to one side need not cancel.

Conditionally on the entire old triple, the nonconstant coefficients on each given side are independent fair bits. On the right this follows because (2) translates these bits by a constant after conditioning. They are therefore independent of the old triple as a vector at that site. In particular the marginal law is just the old marginal with its side tag and independent bits appended in known positions, even if the map from an old left query to the right query is many-valued.

## 3. Final messages, errors and widths

Iterate with the same $h$, using the current pair of arrays as the next pair of base points. If $r<2$, no step is needed. To use filled lists take $r_0=\max(1,r)$, $D_0=D$ and repeat until $r_J=1$,
$$
\begin{aligned}
 s_i&=\lfloor r_i/2\rfloor,\qquad
 r_{i+1}=r_i-\lceil s_i/2\rceil,\qquad D_{i+1}=s_i D_i,\\
 B_i&=2^{\lceil\log_2((m-1)D_i+1)\rceil},\qquad
 M_i=(B_i+1)D_i,\qquad P_i=(M_i+1)((m-1)M_i+1).
\end{aligned}
$$
Send only the final arrays. Each site evaluates the coefficient list of the final common polynomial, treating $h$ symbolically. The client knows $h$ and contracts both lists with the coefficients of powers of $L_h$. The four wire lengths are as follows.
$$
 \begin{array}{c|cc}
              & L & R\\\hline
 \text{upload, bits} & U & U\\
 \text{download, words} & V & V
 \end{array}
 \qquad
 U=u\prod_{i<J}P_i,\qquad V=D_J+1+(m-1)D_J(D_J+1)/2.                \tag{4}
$$
One word is $e$ bits. Raw total $2U+2eV$, full-word total $2\lceil U/e\rceil+2V$ words or $2e(\lceil U/e\rceil+V)$ bits. These messages include the constants of all nested arrays. The auxiliary vector $h$ is never sent separately.

Every realized old output is preserved by (3). The new error probability is exactly the error probability of (1), individually for every $X,x$. On each side the new query contains its old query and otherwise only fixed padding, the tag and independent uniform coordinates in a public order. At fixed database all deterministic local work and the answer can be taken at fixed timing and appended without changing any of the pairwise total variation distances. The left and right full-view bounds are exactly $\eta_L$ and $\eta_R$. Perfect privacy and exact correctness are special cases.

In particular
$$
     \log U\le\log u+O\big(\log(2r_0)
               (\log(mD)+\log^2(2r_0))\big).
$$
For $n=\lceil\log_2 N\rceil$, $a=\lceil\log_2(n+2)\rceil$, polynomial $m,u,e$ in $n$ and $r\le a^{O(1)}$, this gives **$\log C=O(a\log a)$**, even with the default $D=u$. More generally $\log r=o(a^{2/3})$ suffices for $\log C=o(a^2)$ under those polynomial size bounds. This is a reduction, not the construction of a family of such triples for arbitrary databases at those parameters.

## 4. One application as a sufficient condition

Suppose that, besides its ordinary randomized query, each site would require up to $k$ local lookups in a table it can compute from its query and the database. A lookup takes an $\ell$-bit address and returns a $K$-word. The addresses may depend on the target and both queries, but must be known to the client without the answers. The client wants the sum of the lookups with arbitrary client-known $K$ weights. The sites need to be private only for the **ordinary** queries in this premise.

Put all addresses and the binary coordinates of all weights in $h$. One lookup is a sum over the $2^\ell$ table positions of its contents times a product of $\ell$ bit-equality indicators, followed by multiplication by a linear function of the weight bits. Its degree in $h$ is at most $\ell+1$. Thus (1) applies with $m\le\max(2,2k(\ell+e))$, $r\le\ell+1$. Different tables can be used for each lookup. There is no $2^\ell$ factor in the wire count (4). There can be one in server computation. In particular even a single auxiliary address leaking $a^{O(1)}$ bits on **each** side can be handled with $\log C=O(a\log a)$ when the ordinary queries, $k$ and the word width are polynomial in $n$.

The premise concerns the degree of an additive reconstruction or the above access to a table. Arbitrary nonlinear combination of the two sites' replies and addresses selected after reading the database are outside the assertion.

## 5. An explicit coupling with a private joint decoder

Use four records indexed by $(x_0,x_1)$ with $x_0$ the low bit. Write the multilinear interpolation as
$$
                     X_x=c_0+c_1x_0+c_2x_1+c_3 x_0x_1.
$$
Choose $a,b\in\{0,1\}$ with both marginals $\Pr[1]=1/4$. If $x_0=0$ take $b=a$. If $x_0=1$ take them independent. Choose an independent fair bit $z$. Give the left side $(a,z)$ and the right side $(b,z+ab)$. Set $h_0=x_0+a$ and $h_1=x_1+b$. Both marginals of the queries are fixed and the second bit is uniform conditionally on the first. At $x_0=1$ the right query is not determined by the left one. The following common polynomial works for the tag $s$ and the query $(t,w)$.
$$
\begin{split}
 F(X,(s,t,w),h)={}&(1+s)\big(c_0+c_1(h_0+t)+c_2h_1+
                            c_3(h_0h_1+t h_1)\big)\\
                  &+s(c_2 t+c_3 h_0 t)+c_3 w .
\end{split}
$$
Adding the two values gives the interpolation above by $x_0x_1=h_0h_1+a h_1+b h_0+ab$. Here $m=2,r=2,D=2,u=3$. A single pairing gives $B=4,M=10,P=121$, hence $U=363$ and $V=6$ at each site. On $\mathbb F_8$ this is 121 words up and six words down per site, 254 three-bit words or 762 bits in all.

[The test](couplings.py) uses all 32 base coin strings for every target and every unit column, with three deterministic samples of the entire new random nonconstant array per base case. It also changes the coupling to inject a known marginal leakage and injects a deliberate output error in a separate check. The large grid in this example is for testing the transformation only.
