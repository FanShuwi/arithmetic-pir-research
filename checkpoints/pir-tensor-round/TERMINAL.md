# Reducing the leading coefficient of the download to one

The upload leads by a small margin in [UPPER](UPPER.md). A variable terminal weight improves the download separately. This strengthens the pair of asymptotic bounds without improving the leading coefficient on total communication.

Let $J\ge64$ be as there. Choose any integer $8\le s\le J$, take $q=2(1-1/s)$ and set $k=2s$ just for this note. Use the last move in [BALANCE, Section 5](BALANCE.md). The same sums $S,T$ there, now grouped into $k$ steps, satisfy
$$
       (1-2(q/2)^k)S\le 2(1+q+\cdots+q^{k-1})T.
$$
Indeed $a_j\le 2^{1-k}a_{j-k}+\sum_{i=j-k+1}^j b_i$ for $j\ge k$, while $a_j\le T$ initially through $k-1$. The denominator is at least $1-2\exp(-2)>1/2$, so $S<2^{k+3}T$. Both each weight increase per quotient and the temporary weight needed just before a donor are bounded by this factor. Use
$$
      \log_q(2^{k+3})\le 4s,\qquad
      1/\log_2 q\le 1+4/s
$$
since $q\ge7/4$, $\log_2(1-1/s)\ge -2/s$, and $s\ge8$. The unmarked rank after $h$ quotients is at most $1+(1+4/s)\log_2D+4sh$. A donor used at depth $j<h$ has index at most $1+(1+4/s)\log_2D+4s(j+1)$. Thus a sufficient condition for the same pass, including the affine chart and all donor indices in ambient dimension $r+1-j$, is
$$
           r\ \ge\ (4s+4)h+(1+4/s)\log_2D+4s+6 .
$$

Keep the intermediate schedule. In the terminal schedule only, set
$$
   T_0^*=\lceil(1+4/s)(J+2)\rceil+9s+16,\qquad
   T\gets T-\left\lceil\frac{T-T_0^*}{4s+4}\right\rceil
$$
while $T>T_0^*$. Since $D\le 4\cdot 2^J$, the spare $T_0^*-(4s+4)$ covers the additive costs. There are $O(s\log J)$ terminal steps starting from $T\le J^3$. They cost $O(Js\log J)$ in the upload logarithm. They also enter the count of effective expansions and hence the generation time.

Take $s=\max(8,\lceil\log_2 J\rceil)$ so $J+s\log J=O(J)$ total passes. With the larger seed size of [UPPER](UPPER.md), both this schedule and its generation have the same stated upload remainder and $N^{1+o(1)}$ server time, and
$$
    \log_2 U\le\frac{a^2}{2\log_2(4/3)}+O(a\log^2 a),\qquad
    \log_2 V\le a^2+O(a^2/\log a).
$$
Here the total alphabet is binary. There is one uniform implementation since all needed cutoffs can be computed using integer products, ceilings and bit lengths. The roles, masks, exact query laws and correctness proof are unchanged. A fixed $s$ gives a constant arbitrarily close to one on the download with the smaller seed and $O(a\log a)$ remainder on the upload.
