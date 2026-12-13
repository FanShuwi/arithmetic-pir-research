# A smaller slope with three marked rows at a time

Use the notation of [GROUPS](GROUPS.md). We will get
$$
      b=\left\lceil(11d+31q)/10\right\rceil+2,\qquad
      r\ge(31/10+12/J)h+\log_{1+1/J}D+4J+20 .                    \tag{1}
$$
The left parameter gives the invariant in GROUPS (1) for $d\ge1$ marked rows at accuracy $q\ge0$, of row degree at most $3d+2q$. The right condition suffices for the corresponding middle pass of [PASS](PASS.md), adding at most $2h$ to the row degree. The proof uses the two small doubleton identities of GROUPS and the following additional three finite identities.

## 1. Formal identities

For $r'$ rows, call a position a slot if it supplies **one** of $1,z_{1,l},\ldots,z_{r',l}$ in each term. The variables $C_{ij}$ and $v_j$ are Boolean. Shifting row $i$ adds $v$ to $C_{i,*}$ and 1 to every $z_{i,l}$. Each table is an invariant with leading term $\prod_i C_{ii}$ and with
$$
        \#\mathrm{selected\ slots}-\deg_v\ge j+1
$$
on all other terms. The $z$ are formal. As in GROUPS, a slot is selected when it gives some $z_{i,l}$.

| Rows $r'$ | Level $j$ | Slots $s$ | Orbit list | Orbits | Terms | Max row degree |
|---:|---:|---:|---|---:|---:|---:|
| 2 | 2 | 7 | [row22](row22.txt) | 718 | 5020 | 8 |
| 3 | 0 | 4 | [row30](row30.txt) | 818 | 7132 | 6 |
| 3 | 1 | 6 | [row31](row31.txt) | 13570 | 317212 | 8 |

The following finite verification is part of the proof. It takes just the three lists as input. It is implemented in [triples.py](triples.py) separately from the search.

* Decode each 6-character line as an unsigned integer, most significant digit first, with digits in the order A–Z, a–z, 0–9, plus sign, slash. Each digit carries six bits. Split into $r'+1$ masks $M_0,\ldots,M_{r'}$ in little-endian order, each of $r'+s$ bits. The low $r'$ positions stand for the $v$ variables in mask zero and the entries of row $i$ of $C$ in mask $i$. The $s$ higher positions stand for the slots. A bit in mask zero there means 1, and a bit in mask $i>0$ means the variable of row $i$ at that slot.
* Take distinct translates of each line. For two rows rotate the seven slots cyclically. For three rows rotate the three row names and the three low columns simultaneously. Independently rotate the first three slots, and in the six-slot case independently rotate the last three slots. The same slot permutation acts on every mask. The lists contain the minimal representatives, the orbits are disjoint, and the sizes after expansion are as displayed.
* For every expanded word check exactly one occurrence of each slot, and compute the sum of the weights of masks other than zero for the row degree. Collect all words with weight of mask zero at least $s-j$. In each case the resulting set is just $((2^s-1)2^{r'},1,2,\ldots,2^{r'-1})$ with one power of two for each row. Since the weight in mask zero equals $s-\#\mathrm{selected\ slots}+\deg_v$, this proves the order statement.
* For every positive row $i$ start an empty set. For each word and each nonempty submask $A$ of $M_i$, toggle membership of the word with $M_i$ replaced by $M_i\setminus A$ and $M_0$ by $M_0\cup A$. All eight sets finish empty. This is the distributive shift difference. The only idempotence applied to moved variables is in the low Boolean columns. Thus the identities hold over every binary extension with arbitrary slot values.

One way to find the certificates is to solve homogeneous binary equations for this last test, one variable per allowed orbit, fixing the leading orbit to 1. The checks above do not require the elimination order or any claims about the null spaces.

## 2. All higher levels

For one or two rows keep [GROUPS §2](GROUPS.md), using row22 to reduce the doubleton size at level 2 to seven. Write $a_t$ for the doubleton sizes $3,5,7,4+2t$ at levels $0,1,2,t\ge3$ respectively. At any triple level $j\ge2$, combine a doubleton $A_t$ on the first $a_t$ slots and a singleton $B_{j-t}$ on the last $2+2(j-t)$ slots by
$$
                 \sum_{t=0}^j(A_t+A_{t-1}) B_{j-t},\quad A_{-1}=0 .
$$
Every level of $A$ always uses its own prefix. Nine slots suffice at $j=2$, and $6+2j$ at $j\ge3$. Indeed these upper bound $a_t+2+2(j-t)$. The smaller prefix in each difference fits too. Replacing $B$ by its leading term telescopes to $A_j$ times that term. For the other terms the prefix difference contributes at least $t$ to the order and the suffix error at least $j-t+1$. This proves the desired order, with row degree at most $3r'+2j$ by summing the two degree caps. No two rows share a selected slot within a term.

## 3. Width and accuracy

Split $d$ rows into $g=\lceil d/3\rceil$ consecutive groups, allowing the final group to be shorter. Use [GROUPS §3, (4)–(5)](GROUPS.md) with
$$
        m_1=1,\qquad m_2=4,\qquad m_j=2j+1\quad(j\ge3).
$$
For $r'$ rows the zero level has $r'+1$ slots. Each positive level has $r'+2+m_j$, enough for every size in §§1–2. A shorter group may ignore excess positions at the end. The interiors increase strictly with level. Therefore the lower level in each difference never needs the new last slot. The next pointer, length count and binary carry convention are unchanged.

With $c(k)=\lceil\log_2(k+1)\rceil$ we have
$$
                    c(k)\le (3k+18)/10 .
$$
Check $0,1,2,4,8$, then the starts of the doubling intervals, where the right side increases by at least one. If the path has $s'$ positive levels the run lengths sum to $g+s'$ and there are $s'+1$ runs. Accordingly
$$
 \begin{aligned}
 W(0,g,q)&\le (3g+18)/10+\sum_{j>0\ {\rm on\ path}}(21/10+m_j)\\
         &\le (3g+18+31q)/10
          \le (d+31q)/10+2 .
 \end{aligned}
$$
Take a maximizing path here. The positive cost is $31/10$ at level one, $61/10$ at level two, and $31/10+2j\le31j/10$ for $j\ge3$. Thus $d+W$ fits (1).

For accuracy, the proof of [GROUPS §4](GROUPS.md) only uses one group occurrence per shared position, the order and row-degree inequalities, and strict growth of interior counts. In particular, for a prefix difference of positive level $j$ its higher error can defer the new endpoint at cost one and its lower error has no such endpoint. A zero choice requires no weight from the shared run. A terminal error counts all its selected positions. Disjoint run intervals after carrying therefore give $\operatorname{wt}(B)-\epsilon\ge q+1$, $B\le 2^b-1$ for the exponent sum $B$ and number $\epsilon$ of point factors outside the packed element. This gives the claimed accuracy after clearing denominators, including the zero specialization. Row degree and expansion cost obey the same bounds as there.

Finally in PASS put $q=h-\ell$ with $d\le\ell$. The dimension estimate becomes
$$
 R+\ell+b\le 4+J+\log_{1+1/J}D+
          (2+12/J)\ell+11\ell/10+31(h-\ell)/10
 \le 4+J+\log_{1+1/J}D+(31/10+12/J)h .
$$
This is sufficient under (1), including the temporary donor bound in PASS since $31/10>2$. No marked-row correction is needed at $d=0$. The schedule of [TOTAL](TOTAL.md), when run with this older pass and its corresponding cutoff, uses shrinkage $21/31+O(1/J)$ and has coefficient $1/(2\log_2(31/21))=0.889871484811\ldots$.
