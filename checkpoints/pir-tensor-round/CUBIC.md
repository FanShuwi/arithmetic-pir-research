# Full native records, quadratic and cubic observations

Use the setting of [LOWER](LOWER.md), but with uniform independent **whole-field symbols** as records, $x\in K^N$, $K=\mathbb F_q$. The goal is recovery of one whole symbol. The error hypothesis remains sufficient if made worst case. Each answer is a function of a list of polynomial measurements in the database over $K$, with list lengths $b_L,b_R$. Coefficients may vary arbitrarily with the query. Client decoding can use any representation of the symbols. Assume bit uploads $u_s$ (an upload of $U_s$ native elements means $2^{u_s}=q^{U_s}$). Write
$$
 b=b_L+b_R,\qquad B=1+b+\log_q(1/\eta),\qquad
 \eta=1-2\tau,\qquad \Delta=1-\epsilon/\tau-\zeta_L-\zeta_R>0
$$
as in [LOWER](LOWER.md). We show (5) with $\delta\ge\Delta/2$, $D=2$, and the following absolute parameter bounds, independent of $q$.

| response measurements | characteristic | parameter count $t$ |
|---|---|---|
| degree $\le2$ | odd | $O(B)$ |
| degree $\le3$ | $>3$ | $O(B^2)$ |

In particular if $q=N^{\Theta(1)}$ and the lists are bounded, for constant $\Delta,\eta>0$ **each** upload costs a positive power of $N$, even measured in native symbols. This obstruction allows arbitrary decoding, statistical privacy, small error and varying both response spaces. It includes unconditional local computations which, on all honest queries, factor through the indicated short lists. It does not bound general unrestricted measurements. For polylogarithmic lists the same proof gives $\Omega(\log^2 N/\log\log N)$ per upload in bits, and for $t=O(\log N)$ it gives $\Omega(\log^2 N)$.

## 1. Phase selection and degree two

First trim and retain good tapes as in [LOWER](LOWER.md). For a fixed retained tape let $P(x)$ list the $b$ measurements and let $f$ be the decoded symbol. Fix a nontrivial additive character $\chi$ of $K$. The real part of $\mathbb E_x\chi(f(P(x))-x_i)$ is at least $\eta$, since $\chi(0)=1$. Fourier expansion of the unit-modulus function $\chi\circ f$ on $K^b$ gives $\lambda\in K^b$ with
$$
    g(x)=\lambda\cdot P(x)-x_i,\qquad
    \beta=|\mathbb E_x\chi(g(x))|\ge\eta q^{-b/2}.
$$
This uses the entire edge only for choosing proof witnesses. The polynomial list at each server remains a function of its own name.

For a quadratic $g=c+\ell x+\tfrac12 x^\top Mx$, $M$ symmetric, the squared bias is at most $q^{-\operatorname{rank} M}$, by averaging $\chi(g(x+h)-g(x))$ first over $x$. Moreover nonzero bias forces $\ell$ to vanish on $\ker M$, since translations by any scalar multiple of a radical vector change the phase by a constant. Thus $\operatorname{rank}M\le 2\log_q(1/\beta)$ and there exists a point with $\nabla g=0$.

Take $m=\lceil b+2\log_q(1/\eta)\rceil+2$ independent uniform global vectors and form a matrix $H$ with these columns. For this tape the chance that $MH$ fails to span $\operatorname{im} M$ is at most $q^{-2}$ by a dual union bound. Hence $\nabla(\lambda\cdot P)(H\theta)=e_i$ is attainable. The local maps $(\lambda_s,\theta)\mapsto\nabla(\lambda_s\cdot P_s)(H\theta)$ have parameter degree at most two with $t\le b+m$. Average once to fix $H$ for all tapes, retaining mass at least $\Delta/2$ averaged over targets. Apply (5).

## 2. Degree three and a common space of sample directions

Assume $\operatorname{char}K>3$. Write $T=\partial^3 g$ for the constant symmetric trilinear part (so the top homogeneous part is $T(x,x,x)/6$). Let $V=K^N$. The analytic rank
$$
 \operatorname{ark}(T)=-\log_q\Pr_{u,v}[T(u,v,\cdot)=0]
$$
is at most $8\log_q(1/\beta)$. Indeed serial Cauchy–Schwarz or the $U^3$ inequality gives $\beta^8\le\mathbb E_{u,v,w}\chi(T(u,v,w))$, which has exactly this probability on the right by character orthogonality. To see the inequality directly, for a unit-modulus phase $f$, $|\mathbb E f|^2=\mathbb E_h\mathbb E_x f(x+h)\overline{f(x)}$. Square and bound by the average squared inner expectations, expand again by the same identity, and repeat once more. The third difference of $g$ is $T$.

[Lampert, Theorem 1.2](https://doi.org/10.19086/da.145198) gives a decomposition into at most
$5\operatorname{ark}(T)+4\log_q(\operatorname{ark}(T)+1)+29$
slices over $K$. Intersect the kernels of their one-variable factors (in the common space $V$). Enlarge the resulting space to an inclusion-maximal $W$ with $T(W,W,W)=0$. Then $r=\operatorname{codim} W=O(B)$.

Choose a coset $a+W$ where the conditional phase bias is at least $\beta$ in magnitude. On that coset $g$ has degree at most two, so the rank $r'$ of its Hessian $M_W$ on $W$ is at most $2\log_q(1/\beta)$. Every radical direction of $M_W$ has zero derivative there. Both claims use the degree-two proof on the affine coset.

We use the span $U$ of $m=O(B)$ common independent uniform vectors in $V$. Here are the details of the simultaneous property needed **on a fixed tape**. Let $R$ bound $r,r'$ uniformly and take $m=5R+10$ with integral $R$.

1. With failure at most $q^{r-m}$ the images of the sampled vectors span $V/W$. Condition on any full set of projected values. The $m-r$ combinations indexed by a basis of the kernel of this projection from $K^m$ are independent uniform vectors in $W$, all in $U\cap W$. This follows by writing each lift as a fixed representative plus an independent uniform vector of $W$, then applying a linear map of full row rank. They span the image of $M_W$ after applying $M_W$, with failure at most $q^{r'-(m-r)}$.
2. For each class $z+W$, the bilinear form $T(z,\cdot,\cdot)|_{W^2}$ is independent of the representative. If nonzero, a uniform pair in $W$ detects it with probability at least $(1-1/q)^2$. Use $\lfloor(m-r)/2\rfloor$ independent pairs of the above vectors to detect every such nonzero form, with failure at most $q^r(2/q)^{\lfloor(m-r)/2\rfloor}$. When this bilinear form is zero the linear form $T(z,z,\cdot)|_W$ is also representative-independent. The failure probability for detecting all such nonzero linear forms is at most $q^{r-(m-r)}$.

Since $q\ge5$, the sum of the stated bounds is below $1/2$. For the pair term one can use $q^r(2/q)^{2R+5}\le(4/5)^R(2/5)^5$. Independence between the different tests is unnecessary.

On this event,
$$
           T(z,U,U)=0\ \Longrightarrow\ z\in W . \tag{6}
$$
Indeed the first detection test implies $T(z,W,W)=0$. Write $z=u+w$ with $u\in U,w\in W$, possible by surjectivity. For $h\in U\cap W$, $T(z,z,h)=T(z,u,h)+T(z,w,h)=0$. The linear detection test implies $T(z,z,W)=0$. Expanding $T(z,u,u)=0$ now gives $T(z,z,z)=0$. Thus $W+\langle z\rangle$ is still a space on which $T$ vanishes identically. Maximality of $W$ proves (6).

Consider a vector $z$ annihilating every gradient $\nabla(\lambda\cdot P)(u)$ for $u\in U$. The directional derivative $\partial_z g|_U$ is the constant $-z_i$. Taking a second difference gives $T(z,U,U)=0$, hence $z\in W$. Choose $a'\in U\cap(a+W)$ by surjectivity. Constancy on $a'+(U\cap W)$ implies $M_W(z,U\cap W)=0$. The sampled image property implies $z$ is a radical direction on the whole coset. There $\partial_z g=0$, so $z_i=0$. By duality the gradients on $U$ span $e_i$.

For each local measurement expand $\nabla P_{s,j}(Hy)$ as a polynomial of degree at most two in the $m$ variables $y$. Write $D_{s,j,\alpha}$ for its row coefficients. With the two sets of local parameters $\lambda_s$ and common parameters $\theta_\alpha$ define
$$
     Z_s(\lambda_s,\theta)=
     \sum_{j,\,|\alpha|\le2}\lambda_{s,j}\theta_\alpha D_{s,j,\alpha}.
$$
The span conclusion gives parameters making the sum of the two maps $e_i$, since one may take the corresponding linear combination of the monomial evaluation vectors. These maps have degree two and $t\le b+\binom{m+2}{2}$. A common $H$ retaining average mass at least $\Delta/2$ exists by averaging. This proves the cubic result with arbitrary private query laws as in (5).

## 3. Why the same gradient step is insufficient on binary inputs in characteristic two

On $\mathbb F_2^3$ use the list
$$
     P_1=x_1x_2+x_1x_3+x_2x_3,\qquad
     P_2=x_1+x_2,\qquad P_3=x_1+x_3 .
$$
The value $P_1+P_2P_3$ on bits is $x_1$. Yet all formal gradients at all binary points belong to the even-parity subspace. The derivative of $x_1^2$ is zero in this characteristic. Thus the gradient conclusion itself can fail even on an exact edge with squarefree measurements. The example only tests this inference. It does not obstruct a change of representation, an actual binary protocol, or the strict all-extension polynomial identity argument.
