# A split over nonphysical masks, including arbitrary public coefficient spaces

The point of the test is to stop a tempting modification of [the cyclic frequency scheme](ORBIT.md). One could keep a short list of powers in the query and use an arbitrarily scattered list in the reply, with no bound on the numerical value of any reply power. In the regime below this still needs large *dimension*, even when the public coefficient spaces have no description by powers. [The earlier arc bound](ARC.md) on maximum ordinary point degrees would not by itself charge these messages.

## 1. Extension of a two-end identity

Let $I$ be a set of $N$ labels, $\delta:I\to\mathbb F_2^m$ a binary map, and $K$ a characteristic-two field. Suppose that for each bit database $X$ there are functions $P_X(i,Y)$ and $Q_X(i,Y)$ with
$$
              P_X(i,Y)+Q_X(i,Y+\delta(i))=X_i
          \qquad (i\in I,\ Y\in\mathbb F_2^m).                     \tag{1}
$$
At **each** local query, let the functions in $i$ belong to fixed $K$-spaces $A,B$ of dimensions $a,b$ respectively. Values, mask dependence and database dependence of their coefficients are arbitrary. Thus the client can, for example, evaluate two combinations of $a,b$ scalars, with public weights depending on $i$ alone. The actual per-mask answers can be compressed if the required functions can be supplied more cheaply. The bound is on the spaces of controls. It is not automatically a bit lower bound on all such compressions.

Take any $H\in\mathrm{GL}_m(K)$. Split $H\delta(i)=f(i)+g(i)$ into **arbitrary** functions with values in $K^m$. Write $\mathcal S(f)$ for the $K$-span of squarefree products of entries of $f$, including 1, and likewise for $g$. Pointwise multiplication of spaces means the span of all products. Then
$$
     K^I = A\,\mathcal S(f)+B\,\mathcal S(g),\qquad
     N\le a\dim\mathcal S(f)+b\dim\mathcal S(g).                     \tag{2}
$$

To see why nonphysical evaluation is legitimate, on the binary cube use the basis consisting of squarefree products of coordinates of $W=HY$. In homogeneous degree $s$ modulo lower terms, its basis-change matrix is the $s$th exterior power of $H$. Repeated indices drop in degree using $Y_j^2=Y_j$. On distinct indices the permanent equals the determinant in characteristic two. All these blocks are invertible by applying the inverse basis change on exterior powers. Thus every function of $Y$ has a unique expansion in these squarefree products. Its coefficient functions in $i$ remain in their original spaces because the change of basis does not depend on $i$.

For each $i$ translate the right polynomial in $W$ by $H\delta(i)$. It remains squarefree, so its sum with the left polynomial equals the constant $X_i$ **formally**, by uniqueness on $H\mathbb F_2^m$. Substitute $W=f(i)$, with no need for $f(i)$ to be in that set. This gives inclusion of every binary database in the right side of (2). The unit databases span over $K$, as desired. The argument would fail with a general change of variables that did not preserve a basis, or if only some mask values were correct. A fixed translation can always be absorbed at either end.

This applies also after a pullback from any binary linear image of the masks. It is sufficient to verify (1) for the original shifts and **all** masks of that interface. The auxiliary variables used in the proof do not change how many bits a protocol sends.

## 2. Power queries

Put $q=2^n$, $K=\mathbb F_q$ and use any $I\subseteq K$. Suppose the actual shifts are binary affine images of $(t^d)_{d\in D_0}$ in a binary basis of $K$, where $D_0\subseteq[1,q-1]$. Set $S=\sum_{d\in D_0}d$. Take one representative per needed doubling orbit, since raising to powers of two is binary linear. For every integer $0\le r\le n$ the test gives
$$
 \boxed{\quad
 N\le a\bigl(1+(2^r-1)S\bigr)
       +b\bigl(1+(2^{n-r}-1)S\bigr).
 \quad}                                                         \tag{3}
$$
Indeed on each independent auxiliary $Y_d\in K$ use its $n$ conjugates as $W$-coordinates. This is invertible over $K$: a nontrivial linear combination vanishing identically on $K$ would give a nonzero polynomial of degree at most $2^{n-1}$ with $2^n$ roots. Put the coordinates $t^{2^j d}$ with $j<r$ at the first side, zero elsewhere, and use the rest at the second. The first products are ordinary powers of $t$ of degree at most $(2^r-1)S$. The second are powers of $t^{2^r}$ with exponents at most $(2^{n-r}-1)S$. This proves (3), including at $t=0$. For labels $K^\times$ one may also permute the exponents by any common unit modulo $q-1$ before choosing orbit representatives.

If $N=q$ or $q-1$ and $S=2^{o(n)}$, even an exact two-sided implementation with **unrestricted fixed public weight functions** must have $a+b\ge2^{n/2-o(n)}$. There is no pointwise Hamming weight or degree hypothesis on those functions. For $a,b\ge1$ choose the nearest integer to $(n+\log_2(b/a))/2$ whenever it lies in $[0,n]$. This gives $ab=\Omega(N/S^2)$ when $S\ge1$ and $N=\Theta(q)$. Outside that interval the larger dimension already exceeds $q$. The same bound applies to the [cyclic protocol](ORBIT.md) on $M=q-1$ if its doubling orbits have representatives of such small sum. Pull back the length-$j$ orbit mask from $K$ by a binary linear retraction onto the subfield of order $2^j$, fixing all its shifts. Its actual one-round bit counts with scalar coefficient tables are $(|E|,|E|,n|B_L|,n|B_R|)$. Complete role views have TV zero on every fixed database for uniform translated masks. If its two banks passed on every frequency the error would be zero on every seed. In this regime (3) makes the scalar tables too large. For example, $E$ can include the orbits of all odd numbers at most $n^2$, while the cyclic answer exponents may be anywhere at all. This obstruction includes the large binary BCH power list; it does not use a small real set of query endpoints.

The dimension version also applies if the functions in (1) are designed only to recover **binary outputs via trace**: apply the trace first, and use the resulting binary control spaces (or their scalar extensions). One $K$ coefficient with an arbitrary fixed $K$ weight costs at most $n$ binary control dimensions after trace. It does not in general cost only one dimension over $K$ if the identity holds only after trace.

## 3. Sparse high point exponents when only a single equality function is needed

Section 2 tests recovery of a full bank of independent labels. For [ARC (1)](ARC.md) there is only one function $t^{q-1}$ with all $t\in K$. Let $l_P,l_Q$ bound **binary weights** of all point exponents, taking exponents in $[0,q-1]$. Powers with such weights include arbitrary Boolean point polynomials of the corresponding degrees, in any binary basis. This follows from Frobenius linearity, independence of powers on $K$ and the dimension count.

Taking a coefficient of $t^{q-1}$ after the split shows that at least one side must supply an exponent of weight $n$. The first side has weight at most $l_P+r+\lceil\log_2 S\rceil$ and the second at most $l_Q+n-r+\lceil\log_2 S\rceil$ for $S\ge1$. This uses subadditivity of binary weight, also after reducing positive exponents modulo $q-1$ into $[1,q-1]$ by circular carries. Thus
$$
                   n\le l_P+l_Q+2\lceil\log_2 S\rceil+1.           \tag{4}
$$
Otherwise take $r=l_Q+\lceil\log_2 S\rceil+1$.

A mixed version uses the [formal arc](ARC.md). Set $M=q-1$, $D=\max D_0$, $s=\lceil\log_2(S+2)\rceil$. We can suppose $R_P,R_Q<M$ or the weight bound is trivial. Let $u=\lfloor\log_2((M-R_Q)/D)\rfloor$. If $u>s$, in ARC (3) substitute $U_d=(1+Z)^d$ modulo $Z^{2^u}$. Every second term vanishes. Every first term becomes $(1+Z)^{-h-e}$ with $1\le h\le S+1$ and $e$ an actual first point exponent. The powers with exponents from $0$ through $2^u-1$ are a basis by triangularity and exponents reduce modulo $2^u$. Obtaining 1 therefore requires $2^u\mid h+e$ for some such pair. Since $0<h<2^s$, **all digits of $e$ in positions $s,\ldots,u-1$ equal one**. In particular $l_P\ge u-s$, true also for $u\le s$. Since $M-R_Q\ge 2^{n-l_Q}-1$ for $l_Q<n$, this implies
$$
           n\le l_P+l_Q+\lceil\log_2 D\rceil+s+1.                  \tag{5}
$$
Interchanging roles gives the other forced interval. This digit test uses real point exponents, not the highest ordinary degree as a proxy for communication.

## 4. Limit

Neither the virtual masks nor their digit split are claimed to be honest query pairs. They test identities true on **every** honest mask. There is no automatic robustness to statistical error in (2). Dependence on the entire edge through an unrestricted decoder can make $A,B$ enormous even when the replies are short. A direction set with widely separated bits in every good choice of coordinates need not satisfy the small-$S$ condition. There is no lower bound here on arbitrary two-server PIR.
