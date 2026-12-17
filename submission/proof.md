# Computing the sharp planar heat-flow power

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

**Theorem (PC-90250).** Let $f_t$ be the convolution of an arbitrary Borel probability measure on $\mathbb R^2$ with the centered Gaussian of covariance $t\,\mathrm{Id}$, $t>0$. Set $I(t)=\int f_t|\nabla\log f_t|^2$. The following number is computable:
$$
 c_*=\inf_{\mu,t>0}\frac{I(t)I''(t)}{I'(t)^2}.
$$
In particular, **for any positive rational $\epsilon$**, the algorithm in Section 7 terminates with rational $l,u$ satisfying
$$
 l\le c_*\le u,\qquad u-l<\epsilon.
$$
The sharp convexity power is given by $[1-u,1-l]$ to the same precision, since the sign of $(I^\alpha)''$ for $\alpha>0$ is that of $II''-(1-\alpha)(I')^2$.

This is the characterization by arbitrarily narrow certified brackets requested in [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2473). It is an existence and termination result for a specified algorithm, with extremely large bounds, not a new decimal evaluation. We do not claim attainment or an elementary formula.

### Main steps

* A previous reduction to positive trigonometric polynomials gives upper approximations. The obstacle for the reverse approximation is the unrestricted spatial scale.
* A quantitative consequence of the polynomial data of Abu-Ajamieh and Huo [1] controls all error terms in a fold of the density. This localizes a **linear combination** of the three integrals to a prescribed square at computable cost, without using a mass bound.
* On this square, normalize the gradient energy of the square root, compactify its mean, and use a compact ball for the remaining Fourier coefficients. The nonnegative representation from [1] permits continuous tests from below even though the third derivatives have only weak compactness. A recovery argument rules out false limiting obstructions from densities with zeros. Every test can be reduced to finite arithmetic with a prescribed error.

## 1. Periodic formulation

For a smooth positive density $f$ use
$$
 s=\nabla\log f,\quad A=\nabla^2\log f,\quad T=\nabla^3\log f,
 \quad r=|s|^2,\quad q=|A|^2
$$
with full Euclidean tensor norms. Put
$$
 I=\int f r,\qquad Q=\int f q,\qquad D=\int f(|T|^2-2\operatorname{tr} A^3).
$$
On tori every integral uses normalized volume. Multiplication of $f$ by a positive constant scales all three integrals equally. For the plane heat flow $Q=-I'$ and $D=I''$ [1, §2]. In particular $Q>0$, since affine log density is impossible. On a torus we exclude constants when forming the ratio.

We recall the transfer from [our proposal, periodic reduction](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/c95db8db694a3e3f9254a329ff61c628c12947ed/heatjet/periodic.md), following the envelope constructions in [1,2]. The infimum is unchanged if one uses **all positive smooth nonconstant periodic densities on square tori**, or only $f=g^6$ on the square of side $2\pi$ with $g$ a strictly positive nonconstant trigonometric polynomial of rational real sine and cosine coefficients.

Here are details for the class without moment assumptions. For $Y=X+\sqrt t Z$ with $X\sim\mu$ and independent standard Gaussian $Z$, the normalized derivatives $(\partial^\gamma f_t/f_t)(Y)$ are conditional expectations given $Y$ of $(-1)^{|\gamma|}t^{-|\gamma|/2}\operatorname{He}_\gamma(Z)$ by kernel differentiation. Here $\operatorname{He}$ denotes the probabilists' Hermite polynomial. All finite moments of these derivatives are locally uniformly bounded at positive times. This applies to spatial log derivatives of positive order and their time derivatives by the heat equation. To differentiate an expectation of a polynomial $P$ in these derivatives one integrates
$\mathcal L P=\partial_tP-\Delta P/2-s\cdot\nabla P$. Indeed the discarded term is $\operatorname{div}(P\nabla f+f\nabla P)/2$. Use a smooth cutoff of radius $R$ with gradient $O(1/R)$ in the time-integrated identity. Uniform integrability of all terms and uniform tightness of $Y$ on compact positive time intervals give the formula and continuity. Now $\mathcal L s=0,\ \mathcal L A=A^2$ and $\mathcal L(v^2)=2v\mathcal L v-|\nabla v|^2$ give the two identities above.

Wrap $Y$ onto successively larger centered squares, with representative $Y_R$. The normalized derivatives of the resulting smooth density are conditional expectations of the original ones given $Y_R$ (periodize the Gaussian kernel). These conditional expectations converge in every finite $L^p$, $p\ge1$, to the original functions of $Y$: approximate by bounded continuous functions and use $Y_R=Y$ eventually pointwise, together with conditional contractivity. Thus the three integrals converge by Hölder. Scale back to side $2\pi$ since spatial derivative orders $2,4,6$ cancel in the ratio. Approximate the positive sixth root in $C^3$ and then round coefficients.

Conversely use initial plane density proportional to $f(x)e^{-|x|^2/(2R^2)}$ for positive smooth periodic $f$. At time $t$ this is, up to normalization,
$$
 e^{-|x|^2/(2S)}(P_{tR^2/S}f)(R^2 x/S),\qquad S=R^2+t
$$
by completing the square, with $P$ the torus heat semigroup. At fixed $R$ the integrals are continuous down to time zero by Gaussian domination and smooth positive periodic factors. At zero time the log derivatives of the envelope disappear in the limit $R\to\infty$ after rescaling by $R$. Periodic factors average to their constant modes by trigonometric approximation and Gaussian Fourier transform, including in the normalizer. This gives the reverse approximation.

For $0<c<1$ define
$$
 E_c=D-2cQ+cI .
$$
By dilation, $E_c\ge0$ on all square tori is equivalent to $c\le c_*$. Indeed dilation and division by the order-six factor give $D-2c\tau Q+c\tau^2 I\ge0$ for all $\tau>0$, minimized at $\tau=Q/I$.

## 2. Quantitative control from the earlier certificate

Set $c_0=231691/250000$. We use the original certificate of [1, §§3,5], **without** our later Gram adjustment. At the auxiliary parameter $\tau=1$ it gives
$$
 E_{c_0}=\int f\,\mathcal R(s,A,T),\qquad
 \mathcal R=\frac{V^t M V}{H^3},\qquad
 H=(1+r)^2+q+\tfrac14(1+r)\operatorname{tr} A+
                   \tfrac32 s^t A s . \tag{1}
$$
Here $V$ stacks the scalar coordinates of the eleven lists of two-vector features, $M$ uses the corresponding Gram matrices on each coordinate separately. The remaining term in the identity times $f$ is $\operatorname{div}(fJ/H^2)$ and integrates to zero. Since $\sqrt2/4+3/2<1.9$,
$$
 \tfrac1{20}((1+r)^2+q)\le H\le 2((1+r)^2+q).
$$
The sharper elementary upper bound used below follows directly from the formula. By Section 1 and (1), $c_*\ge c_0$; we will also use $c_*<1$ from [1,2].

### A finite lemma on the data

The following additional facts are verified by **submission/check.py**; the data file and exact replay instructions are in the README.

1. All Gram blocks strictly dominate $10^{-8}$ times the identity. Every feature is affine in the third derivatives and has no pure $\tau$ term. With weights $1,2,3,2$ for $s,A,T,\tau$, the features have degree $9$ in the five blocks without an outside factor of $\tau$, and degree $8$ in the other six.
2. Before setting $\tau=1$, write the scalar features in the first five blocks as $C m$ in their distinct monomials. The integer coefficient matrix $C$ is $560$ by $560$, and $2C^tC-\mathrm{Id}$ is positive definite. For **each** $w\in\{\tau,s_1^2,s_2^2,A_{11},A_{12},A_{22}\}$ the list $m$ contains $s_i w^4$ and $T_{ijk} w^3$ for the two score and four independent third-derivative coordinates.

The check expands the identity in [1] in all jet variables, checks each feature exponent, and verifies the shifted matrices by exact positive pivots. For the second matrix one can separate connected components of its nonzero pattern: there are 100 and the largest has size 16. For verification of (1) the program uses the polynomial identity before division, including the fourth derivatives in the divergence. No numerical rank decision is used.

Let $m_0$ be the maximum absolute value in the displayed list for $w$ at $\tau=1$. Then $r\le2m_0,\ q\le4m_0^2,\ H\le21m_0^2$ (the four terms cost at most $9,4,1.5,6$ in these units). Keep the six listed monomials for a maximizing $w$. Each independent third derivative occurs at most three times in the full norm. Thus
$$
 \mathcal R \ \ge\ 10^{-13}\big(r m_0^2+|T|^2\big). \tag{2}
$$
Indeed $6\cdot21^3\cdot10^8<10^{13}$. We also have for some finite $C_1$
$$
 \mathcal R\le C_1\big(r+q+|T|^2+r^3+q^{3/2}\big). \tag{3}
$$
For $m_0>1$, monomials not involving $T$ are bounded by $m_0^{9/2}$, and those involving it by $m_0^3|T|$. Use $H\ge m_0^2/20$. For $m_0=1$ use the absence of constant terms in the spatial derivatives, and $H\ge1/20$.

### A priori estimates

Suppose $c_0<c<1$ and $E_c<0$. From $D\ge c_0 Q^2/I$ we get $Q<3I,\ D<6I$, so $E_{c_0}<7I$. Integration by parts gives
$$
 \int f q^{3/2}
 \le \int f\big(rq+(1+\sqrt2)\sqrt{rq}\,|T|\big)
 \le \int f(3rq+2|T|^2).
$$
Indeed replace $A_{ij}$ in $\sum_{ij}\int f A_{ij}A_{ij}|A|$ by $\partial_i s_j$ in one factor. Differentiating $f$ costs at most $rq$, differentiating the remaining matrix uses $|\operatorname{div}A|\le\sqrt2|T|$, and $|\nabla |A||\le |T|$ almost everywhere. This calculation is valid also by smoothing the norm. Since $r^3,rq\le4r m_0^2$, (2) implies, with a generous integer constant,
$$
 \int f\big(r+q+|T|^2+r^3+rq+q^{3/2}\big)\le K I,\qquad K=10^{16}. \tag{4}
$$
All the periodic estimates so far extend from smooth positive profiles to positive $C^3$ profiles by smoothing. The assumption $E_c<0$ is used only to obtain uniform bounds on potential counterexamples.

## 3. Folding to a prescribed square

Fix rational $0<\eta<1$ and choose an integer $R\ge 10^4 K/\eta$. We claim
$$
 E_c\ge0\text{ on the square of side }2\pi R
 \quad\Longrightarrow\quad
 c_*\ge \frac{c^2}{c+\eta}. \tag{5}
$$
The left side refers to every smooth positive periodic profile.

Take any counterexample to $E_c\ge0$ on any square torus, extended periodically to the plane. There is a $2\pi R$-periodic $C^3$ map $\gamma:\mathbb R\to\mathbb R$ with $|\gamma'|\le1,\ |\gamma''|\le2,\ |\gamma'''|\le8$, and $\gamma'=\pm1$ except on two intervals each of length 2 per period. For example change the derivative from $-1$ to $1$ on $[-1,1]$ with
$$
 p(t)=\tfrac{15}8(t-\tfrac23t^3+\tfrac15t^5),
$$
and use the opposite transition half a period later. The first two derivatives of $p$ vanish at the ends. Take $\gamma'$ anti-periodic over half a period, so it has a periodic primitive.

Test on the prescribed square with $f(a+(\gamma(x_1),\gamma(x_2)))$, averaging over uniform translations $a$ on the original torus. Outside a fraction $\theta\le 8/(2\pi R)<2/R$ the derivatives just undergo orthogonal reflections, so this part averages to $(1-\theta)E_c$. On the exceptional part the transformed log derivatives satisfy
$$
 |s'|\le|s|,\qquad |A'|\le|A|+2|s|,\qquad
 |T'|\le |T|+6|A|+8|s| .
$$
These are the chain rule with diagonal derivative contractions, and the unprimed jets are at the image point. Dropping the negative term in $E_c$, use $|\operatorname{tr}(A'^3)|\le|A'|^3$ and $r^{3/2}\le r+r^3$. The exceptional part contributes at most $1000\theta K I$ by (4), since at each fixed point the translated image is uniform. This estimate has **no total-mass term**.

Under the hypothesis of (5) the average is nonnegative. Hence $E_c\ge-\eta I$ on every square, including of course those profiles with $E_c\ge0$. Dilation gives $D-2c\tau Q+(c+\eta)\tau^2 I\ge0$ for all $\tau>0$; minimize in $\tau$ to get (5).

## 4. Compact tests on the prescribed square

Take a potential smooth positive counterexample with $E_c<0$ on this square. Normalize $I=1$ by mass scaling and write
$$
 v=\sqrt f,\quad w=v-\int v,\quad p=(1+\textstyle\int v)^{-1},
 \quad z=1-p+p w .
$$
Then $z=pv$ and $4\int|\nabla w|^2=1$. Also
$$
 \nabla^3 v=v\left(T/2+\operatorname{sym}_3(A\otimes s)/4+s^{\otimes3}/8\right),
$$
where $\operatorname{sym}_3$ is the **sum** over the three placements. Thus $\int|\nabla^3w|^2\le 4K$ by (4).

Use as ambient compact space $0\le p\le1$ times the ball of real mean-zero functions
$$
 w(x)=\sum_{j\in\mathbb Z^2\setminus\{0\}}w_j e^{i j\cdot x/R},
 \qquad \sum |j|^6|w_j|^2\le B^2,\qquad B=10 K R^3 . \tag{6}
$$
Use coefficientwise convergence. This is compact by diagonal extraction and the finite partial sum conditions. The bound gives uniform convergence of $w,\nabla w$, strong $L^2$ convergence of the Hessian and weak $L^2$ convergence of third derivatives under this topology, by truncation. The variable $p=0$ includes escape of the mean, while the normalization keeps nonzero gradient energy.

### Local expressions

Let $d=\nabla w,\ Y=\nabla^2 w,\ Z=\nabla^3 w$. On $z>0$ put $b=p/z$ and
$$
 S=2d,\qquad A_*=2(Y-b d^{\otimes2}),\qquad
 T_*=2(Z-b\operatorname{sym}_3(Y\otimes d)+2b^2d^{\otimes3}).
$$
For $p>0$ these are $v$ times the log derivatives of $v^2$. Define
$$
 H_*=H(b S,b A_*),\quad
 V_* = V(b S,b A_*,b T_*)/b,\quad
 J_*=b^4 |S|^6+b^2|S|^2 |A_*|^2+b |A_*|^3 .
$$
In $V_*$ first divide the polynomial by $b$, then evaluate even at $b=0$. This is legitimate by Section 2. In particular $V_*$ is affine in $Z$. For positive $v$ we have $|A_*|^2=fq$ and $J_*=f(r^3+rq+q^{3/2})$. Write
$$
 R_* = V_*^t M V_* / H_*^3 .
$$

### Closed conditions

Here and below $\int$ is still a mean, including in sublevel estimates. Use $W_0=100 B$ as a uniform upper bound for $|w|,|d|$ on (6); see Section 6. For each integer $N\ge4$ use $[a]_0^1=\min(1,\max(0,a))$ and set
$$
 l_N=[Nz-1]_0^1,\qquad
 \chi_N=l_N[2-|Y|/N]_0^1 .
$$
Both cutoffs increase to one on $z>0$. Expressions they multiply are taken to be zero for $z\le1/N$; equivalently replace $z$ in $b$ by $\max(z,1/N)$ for these tests. Put
$$
 Q_N^+=\int l_N |A_*|^2+
 K^{2/3}\left(\frac{4(1+W_0)}N\right)^{2/3}.
$$
The following is a countable list of closed tests for a potential counterexample. For every $N$ as above, and every vector $P$ of real trigonometric polynomials on this square of the same dimension as $V$ with rational sine and cosine coefficients, require
$$
 \begin{gathered}
 \min z\ge0,\qquad 4\int |d|^2=1,\qquad \int \chi_N J_*\le K,\\
 \int \chi_N
 \left(2P^t M V_* - H_*^3 P^t M P\right)
 \le (c-c_0)(2Q_N^+-1). \tag{7}
 \end{gathered}
$$
Section 6 proves continuity and effective evaluation. In $Q_N^+$ the Hessian is **not** cut off.

Every smooth positive counterexample passes. In fact on $0<z<2/N$ one has $p\ge1/[2(1+W_0)]$, so $v\le4(1+W_0)/N$. Thus $Q\le Q_N^+$ by
$$
 \int_{\{z<2/N\}} f q
 \le \left(\int f q^{3/2}\right)^{2/3}
      \left(\int_{\{z<2/N\}} f\right)^{1/3}.
$$
The last line of (7) follows by completing the square: its left side is at most $\int R_*=E_{c_0}$, and $E_c<0$ implies $E_{c_0}<(c-c_0)(2Q-1)$. The other conditions follow from (4) and the normalization.

## 5. Why the tests eventually exclude every point when $c<c_*$

Suppose a point of the compact space passes every test. On $\Omega=\{z>0\}$ monotone convergence gives $\int_\Omega J_*\le K$. Also $Q_\infty:=\int_\Omega |A_*|^2$ is finite. For $p=0$ this is immediate, and for $p>0$ use the bound for $b|A_*|^3$ and boundedness of $1/b$ on $\Omega$. Thus $Q_N^+\to Q_\infty$.

For each fixed $N$, the supremum on the left of the last line of (7) over $P$ is $\int\chi_N R_*$. On the nonzero cutoff set $H_*$ is bounded above and bounded away from zero, and $V_*$ is bounded by a constant times $1+|Z|$. Approximate $V_*/H_*^3$, extended by zero outside this set, in $L^2$ by the allowed polynomials. Completing the square gives the assertion. Now let $N$ increase. We have
$$
 \int_\Omega R_*\le(c-c_0)(2Q_\infty-1). \tag{8}
$$

### Recovery for $p>0$

We have a nonnegative $H^3$ function $v=z/p$ with derivatives $d,Y,Z$. (Here $H^3$ as a function space denotes Sobolev regularity.) These derivatives vanish almost everywhere on $\{v=0\}$ by the Sobolev level-set property applied successively. For example a first weak derivative vanishes almost everywhere on a level set by absolute continuity on almost all coordinate lines. Then apply the same argument to each derivative on its own zero set.

Use $v_\delta=v+\delta$ for $\delta>0$. Section 1 and (1) apply to $v_\delta^2$ by positive smooth approximation in $H^3$: mollification preserves the positive floor, gives uniform convergence through first derivatives, strong convergence of second derivatives in $L^3$ and of third derivatives in $L^2$. The Hessian assertion uses the planar Sobolev embedding $H^1\subset L^3$. Alternatively one can pass the identity by pointwise convergence along a subsequence and uniform integrability from (3). We have $I(v_\delta^2)=1$ and
$$
 E_c(v_\delta^2)\ge c_* Q(v_\delta^2)^2-2c Q(v_\delta^2)+c
 \ge c-c^2/c_* . \tag{9}
$$
We detail convergence as $\delta\downarrow0$; no positive minimum of $v$ is assumed. On $\Omega$ we know
$$
 \int_\Omega \left(\frac{|d|^6}{v^4}+\frac{|Y|^3}{v}\right)<\infty .
$$
The first term follows from $J_*$, and the second from $Y=A_*/2+d^{\otimes2}/v$ and the same bound. The mixed term $|d|^2 |Y|^2/v^2$ is integrable by Hölder. In (3) evaluated on $v_\delta^2$, multiplication by $v_\delta^2$ now gives the integrable majorant, up to a fixed constant,
$$
 |d|^2+|Y|^2+|Z|^2+
 |d|^6/v^4+|Y|^3/v+|d|^2|Y|^2/v^2 .
$$
Indeed expand the scaled jets with $1/v_\delta\le1/v$; $|d|^4/v^2\le(|d|^2+|d|^6/v^4)/2$. The same bound applies to the $Q$ integrand. All these integrands are zero almost everywhere outside $\Omega$. Dominated convergence yields
$$
 Q(v_\delta^2)\to Q_\infty,\qquad E_{c_0}(v_\delta^2)\to\int_\Omega R_* .
$$
Consequently (8) gives $\lim E_c(v_\delta^2)\le0$, contradicting (9) for $c<c_*$.

### Recovery at $p=0$

Now $\Omega$ is the whole square. Use $v_m=m+w$ as $m\to\infty$, $m>W_0+1$. The same approximation gives (9). Here $1/v_m\le1$, and the same majorant with all inverse powers replaced by one is integrable since $d$ is bounded and $Y\in L^3$. The scaled expressions converge pointwise to those at $b=0$ by polynomial extension. Thus (8) again contradicts (9) for $c<c_*$. Equivalently the limiting $I,Q,D$ are four times the squared $L^2$ norms of $d,Y,Z$, respectively, and $ID\ge Q^2$ by Fourier Cauchy–Schwarz.

## 6. A finite exclusion search

We give details to make the effectiveness of the characterization precise. Compactness alone without an effective way to recognize a finite exclusion would not suffice. In this section $R$ is fixed and integral. All cutoffs, matrix entries and polynomial coefficients in the tests are explicit. Integer bounds may always be enlarged.

Let $w^{(m)}$ retain $|j|_\infty\le m$. On the ball (6), for $m\ge1$,
$$
 \|w-w^{(m)}\|_\infty+\|d-d^{(m)}\|_\infty\le 10 B/m,\qquad
 \|Y-Y^{(m)}\|_2\le B/m,\qquad \|Z\|_2\le B. \tag{10}
$$
For the first two terms use Cauchy–Schwarz and the $8k$ frequencies at $|j|_\infty=k$, with $|j|\ge k$, $R\ge1$ and $\sum_{k>m}k^{-3}\le1/(2m^2)$. Summing from 1 gives the earlier $W_0$ bound as well. Parseval gives the others, and all derivative $L^2$ norms through order three are at most $B$.

Fix **one** test in (7). Its value as a constraint (left minus right in the direction $\le0$) changes by at most a computable $C/m$ on replacing $w$ by $w^{(m)}$, uniformly. The minimum and the gradient normalization follow from (10). For the other tests:

* The $Q_N^+$ integral is $4\int l_N |Y-b d^{\otimes2}|^2$. Use bounded Lipschitz dependence of $l_N,b,d^{\otimes2}$ on $p,w,d$ in the indicated ranges, with denominator clipped as in Section 4. For example set $B_1=B+N W_0^2$. The two fields inside the norms have $L^2$ norm at most $B_1$. The difference of the integrals is bounded by $4 B_1^2\|\Delta l_N\|_\infty+8 B_1(\|\Delta Y\|_2+\|\Delta(b d^{\otimes2})\|_\infty)$.
* Each of the remaining integrals is of the form
$$
 \int \big(F(x,p,w,d,Y)+G(x,p,w,d,Y)\cdot Z\big). \tag{11}
$$
  Here $G=0$ for the moment test. The coefficients are bounded Lipschitz with computable constants. In evaluating them, clip each Hessian entry to $[-2N,2N]$ before all operations, including the cutoff. This does not change anything: if clipping occurs the cutoff stays zero. Use independent coordinates or full arrays with unused components set to zero. There is no clipping of $Z$.
* For explicit bounds on functions used here, propagate pairs (supremum, Lipschitz bound) componentwise. Add pairs for sums; for products of functions bounded by $(a,l),(b,k)$ use $(ab,ak+bl)$. For a positive denominator bounded below by $h$, its reciprocal uses $(1/h,l/h^2)$. Clipping is nonexpanding; for Euclidean norms one may sum the component bounds by the triangle inequality. Sines and cosines of frequency $j/R$ use $(1,|j|_1/R)$. Start from the coordinate bounds above and Lipschitz constant one for each variable. Use the sum of Euclidean distances on the groups $x,p,w,d,Y$, and sum bounds for the components of a vector. This gives rational upper bounds even for the terms with norms.

In (11), replacing the arguments of $F,G$ by truncated ones costs at most
$11B(\operatorname{Lip}F+B\operatorname{Lip}G)/m$ by (10) and Cauchy–Schwarz. To replace $Z$ as well, denote the truncated coefficient by $G_m$. It has
$$
 \|\nabla G_m\|_2\le 2\operatorname{Lip}G(1+3B)
$$
by the Lipschitz chain bound in each direction (or difference quotients). In its pairing with $Z-Z^{(m)}$ only frequencies outside the retained set matter. Parseval thus bounds the additional cost by
$2 R B\operatorname{Lip}G(1+3B)/m$.
This last estimate avoids any assumption of a uniform **strong** truncation error for the third derivative. The finite-mode constraints are continuous, so uniform approximation also proves the claimed closedness.

### One implementation of a finite stage

Enumerate the tests by increasing finite encodings of $N$ and the rational trigonometric vector $P$. Include both signs of the equality test; use $-\min z\le0$ for positivity. At stage $k\ge1$:

1. Take the first $k$ constraints. Select $m$ large enough that every preceding tail bound for those constraints is at most $1/k$. The constants just described depend on the constraint and the fixed ball, not on $m$.
2. Cover the retained coefficient ellipsoid and $[0,1]$ by a finite rational mesh **inside** the set. Round $p$ down and round real and imaginary parts of each representative Fourier coefficient toward zero in steps of $1/J$, using conjugate values at opposite frequencies. Enumerate all mesh points satisfying (6), with coordinate bounds $B$; this is a rational comparison. Choose $J$ so that moving to a rounded point changes every retained constraint by at most $1/k$. A bound for each change is its finite-variable Lipschitz constant times $(2(2m+1)^2+1)/J$. Such constants follow by the same rules applied to the finite Fourier sums, now including $Z^{(m)}$ (each component of derivative order $a$ uses a frequency factor bounded by $(2m)^a$). Bounds using the full coordinate box are allowed. Taking a mean or a minimum preserves a uniform Lipschitz bound in the parameters.
3. At each mesh point enclose each constraint to absolute error at most $1/k$. This is finite arithmetic. For example, use uniform Riemann sums or grid minima with error at most a spatial Lipschitz bound times the cell diameter, computed as above with one further derivative of the Fourier sums. In coordinates $x=2\pi R y$, $y\in[0,1]^2$, enlarge spatial constants by $7R$. Use rational intervals for $\pi$, Taylor bounds for sine and cosine, and rational bisection for roots. Clipped positive denominators are bounded away from zero. Make grid and arithmetic errors each at most $1/(2k)$.
4. Accept the exclusion if at **each** mesh point some computed constraint value exceeds $3/k$. One may use rational midpoints with the error budget of step 3.

Acceptance proves no point of (6) with $0\le p\le1$ passes all tests, by adding the three errors. This is a finite certificate: the stage, bounds, and finite evaluations can be recomputed. Conversely if no point passes, the open violation sets cover the compact space. Finitely many suffice; the maximum of those finitely many continuous constraints has a strictly positive minimum. Once all are included and $k$ is large enough, even the rounded points, themselves in the compact space, have a violation detected in step 4. No computable estimate of the first successful $k$ is needed.

## 7. Producing the interval

Use these two enumerations together, in finite stages.

* **Upper.** On side $2\pi$ enumerate nonconstant real rational trigonometric polynomials $g$. Search for strict positivity by grid minima with derivative bounds and successively finer arithmetic as in Section 6. For each success use $f=g^6$. The three integrals are rational constant Fourier coefficients: $g^6$ clears all denominators in $f r,f q,f(|T|^2-2\operatorname{tr} A^3)$. Retain the smallest $ID/Q^2$ found, starting with 1.
* **Lower.** Start at $c_0$. Enumerate rational pairs $c_0<c<1,\ 0<\eta<1$. Use $R=\lceil 10^4K/\eta\rceil$. Run the exclusion search of Section 6 on this square for $E_c$. On acceptance retain the larger of the current lower bound and $c^2/(c+\eta)$.

At outer stage $n$ one can take the first $n$ entries of each enumeration and run the first $n$ finite stages of each test, retaining all earlier successes. Thus a trial at an unsuitable threshold or a polynomial with zeros cannot block the rest. Stop when the gap is below the input $\epsilon$.

The upper bounds are valid and converge by Section 1. Every lower success is valid by necessity in Section 4 and (5). For **every** $c$ strictly between $c_0$ and $c_*$, and every allowed $\eta$, the search succeeds by Sections 5–6. Hence lower bounds converge as well, by taking $c\uparrow c_*$ and $\eta\downarrow0$ (if $c_*=c_0$ the initial lower bound suffices). This proves termination for every requested gap. The procedure makes no decision at equality and uses no extremizer.

## References

1. F. Abu-Ajamieh and X. Huo, [An exact computer-assisted lower bound for Fisher-information convexity along the two-dimensional heat flow](https://arxiv.org/abs/2610.20653v1), §§1–6; [v1 source archive](https://arxiv.org/src/2610.20653v1). We rely on their original polynomial identity and verify additional properties of its exact data.
2. J. Zou, L. Fan, J. Gao and J. Wang, [A Hexagonal Counterexample to Log-Convexity of Fisher Information Along the Heat Flow](https://arxiv.org/abs/2605.18081v3), in particular Lemma 8 and §7.3.
3. X. Zhang and Z. Cui, [Physics Commons proposal 2473](https://github.com/OpenRSI-Foundation/physics-commons/issues/2473), [periodic reduction](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/c95db8db694a3e3f9254a329ff61c628c12947ed/heatjet/periodic.md) and [previous lower checker](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/c95db8db694a3e3f9254a329ff61c628c12947ed/heatjet/lower.py).
