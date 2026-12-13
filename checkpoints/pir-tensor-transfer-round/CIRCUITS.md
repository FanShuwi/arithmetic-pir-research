# Costs forced by short relations in a dictionary of displacement functions

This is an alternative test of the one-symbol direction. The exponent of the group can now grow arbitrarily, the field is unrestricted and no Taylor gap is needed. It also explains how small a common list of target coefficients could be in a protocol with nonzero error.

## 1. A tensor identity for the **right decoder columns**

Let $G$ be any finite abelian group and let $K$ be any field. The right seed is $r\in G$, the left query $r+v_i$. The left returns the scalar product with $H(r+v_i)$, a row of $K^N$. Suppose
$$
 H(r+v_i)=e_i+B_r[i,:]                                             \tag{1}
$$
on the good target-seed pairs. All $B_r$ have columns in the **same** space $C\le K^N$ of dimension $t$. The individual right answers need only enable their own $B_r$ and may have readout bases that depend on $r$. For each $i$, allow a fraction $\delta$ of bad seeds under the uniform seed law. In the zero-error case use $\delta=0$. A list selected from $L$ public templates, each of width $b$, permits $t\le Lb$ by taking their joint span. Arbitrarily changing that span with the seed while counting only the width $b$ would not justify this bound.

For fixed $r$ define the $K^N$-valued array
$$
 A_r(i_1,\ldots,i_m)=H\Big(r+\sum_j v_{i_j}\Big)-\sum_j e_{i_j}.
$$
With no failures each mode lies in $C'=C+\langle\mathbf1\rangle$. Indeed with all other inputs fixed, use (1) at the translated seed. Consequently **all** array entries simultaneously lie in the span of the values on a grid of size $u^m$, $u=\dim C'\le 1+t$. Choose $u$ information positions $J$ of $C'$ and interpolate each slot separately. In particular the dimension bound for the span is independent of the size of $G$ and the number of targets.

Suppose there are two lists of functions $i_j(x)$, $j\in[m]$, and $i'_j(x)$, $j\in[m']$, with
$$
 \sum_j v_{i_j(x)}=\sum_j v_{i'_j(x)}.
$$
Let $D$ be the rank of the rows $\sum_j e_{i_j(x)}-\sum_j e_{i'_j(x)}$ as $x$ varies. Then
$$
 D\left(1-\delta\left[m(u+1)^{m}+m'(u+1)^{m'}\right]\right)
                  \le u^m+u^{m'}.                                \tag{2}
$$
For each $x$ from a basis of rows, examine the two tensor grids with each slot enlarged by its input at $x$. In each grid require (1) at every entry, in each mode with the other shifts added to $r$. Every test has failure probability at most $\delta$ because the translate of a uniform seed is uniform, without any independence requirement. Some common $r$ therefore works on at least the indicated fraction of the basis. Interpolation now works on each of the successful grids and all use the same two small sets of reference values. Subtracting the two arrays gives the desired rows up to sign, which proves (2). For equal positive lengths the two small grids of reference values coincide, so the right side can even be replaced by $u^m$.

These are statements about (1), not about general nonlinear decoding. For linear banks over the binary field with the specified subtraction decoder and worst per-database error $\varepsilon$, one may take $\delta=2\varepsilon$ by averaging over the uniform database at each target. A nonzero residual row is wrong half the time. Over any other finite field with bit inputs and an exact field-valued output, a nonzero residual row is wrong at least half the time by conditioning on all but one nonzero coordinate. A decoder that postprocesses the value nonlinearly must establish (1) separately. There is no privacy issue from simultaneous use of the grids. These are auxiliary evaluations in the proof, never extra queries sent to either server.

## 2. Consequence for the total bit bill

Index all $N=2^n$ targets by $x\in\{0,1\}^n$, $a=\log_2 n$. Let the displacement be a sum of arbitrary $G$-valued functions of public key sets $\mathcal A$ of positions. If some $h$ positions are not contained together in a key, then fixing the other $n-h$ bits arbitrarily gives a relation of length $m=m'=2^{h-1}$ on the two parities of these $h$ bits. Each function cancels by a missing bit. The target rows have disjoint supports across the $2^{n-h}$ settings. Consequently
$$
 (1-2m(u+1)^m\delta)\,2^{n-h}\le u^m.                             \tag{3}
$$
For $\log_2(u+1)\le a^c$ with fixed $c\ge1$ and, for example, $\delta\le N^{-1}$, take $h=\lfloor a-c\log_2 a-2\rfloor$. Then $(u+1)^m\le 2^{n/8}$ and (3) is impossible for large $n$. Every $h$-set is thus covered together. If all keys have size at most $a^{c'}$ with $c'$ fixed, one needs
$$
       \log_2|\mathcal A|\ \ge\ h\log_2(n/a^{c'})
                      \ \ge\ a^2-O_{c,c'}(a\log a).               \tag{4}
$$
In particular no $o(a^2)$ log communication is possible **for a full key-table implementation** of this form with one left symbol, one common short list of target coefficients on the right and the indicated error. If $\log_2 C_{\rm bits}<a^2$ then actual payment of $2^{|A|}$ for each key bounds both $|A|$ and the logarithm of the number of keys by $a^2$. For a seed-dependent small list, (3) can be used in reverse to lower-bound the pool of templates needed. The same argument applies when a key costs less if there is another reason to bound both sizes and cardinality. It does not charge a syntactically large description of directions by the number of virtual keys.

A single design identity with a small point-degree cap at the other side has an antecedent in [GLOBAL, Section 1](../pir-shared-stage-round/GLOBAL.md). Here the linear list can have arbitrary target degree, and the array argument counts the number of independent targets, not a degree of an individual correction. It also handles rare failed edges. In contrast to [UNITS](UNITS.md), this test **needs** actual short displacement relations. Random very dense direction coordinates can have none of these relations. It does not constrain the general permutation proposal by $(\max_r\operatorname{rank}B_r)^m$.
