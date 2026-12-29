# An empty diamond in a square-lattice Fermi sea

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

Fill all negative energies for spinless free fermions on $\mathbb Z^2$ with hopping $-1$ between nearest neighbors. The dispersion is $-2(\cos p+\cos q)$. The occupied projector has kernel
$$
 K(x,y)=\int_{|p|+|q|<\pi}
 e^{i(x-y)\cdot(p,q)}\,\frac{dp\,dq}{(2\pi)^2}.
$$
At one time measure all occupations in
$$
 D_n=\{x\in\mathbb Z^2:\ |x_1|+|x_2|\le n\}.
$$
The probability of finding the entire region empty is $P_n=\det(I-K|_{D_n})$, using the principal submatrix. Put $N=2n+1$, $v=\log 2$, $Z=\zeta'(-1)$ and
$$
 R_n=\log P_n-\frac{v-1}{3}N^3+\frac N3\log N
          -\left(\frac12+\frac v6+4 Z\right)N .
$$
All logarithms are natural.

**Question.** Does $R_n$ converge to a finite real number as $n\to\infty$? If so, determine it.

## Results for review

We prove $R_n=o(N)$. In particular the stated cubic, logarithmic times linear, and linear terms all hold. At $n=64$ we obtain
$$
             -0.535054088730 < R_{64} < -0.535054088729 .
$$
A finite limit would give a fixed multiplicative factor in the probability. For hole probabilities in continuum Fermi gases see [1,2]. Our geometry permits a reduction to total-degree polynomials on a triangle.

\newpage

# 1. Four triangular determinants

The occupation formula follows by expanding the product of the vacancy indicators and using the determinantal correlations of a Slater state. Equivalently the determinant itself defines the observable. It is positive since a nonzero trigonometric polynomial cannot vanish throughout the open unoccupied band.

The matrix $I-K|_{D_n}$ is the Gram matrix of the exponential modes indexed by $D_n$ on the complement of the occupied band. Their full-torus Gram matrix is identity. A basis change therefore preserves the ratio of Gram determinants.

## Reflections

Split by even and odd reflection in each momentum coordinate. In a coordinate use $\cos(jp)$ for even reflection, $j\ge0$, and $\sin(jp)$ for odd reflection, $j\ge1$. Take products with indices summing to at most $n$. The four resulting spaces are pairwise orthogonal for both Gram matrices by reflection symmetry.

Put $x=(1+\cos p)/2$, $y=(1+\cos q)/2$. The unoccupied band becomes
$$
 \Delta=\{x,y>0:\ x+y<1\}
$$
up to null sets, and the full torus becomes the unit square. Even modes give polynomials of degree $j$ in $x$, and odd modes give $\sin p$ times polynomials of degree $j-1$. The measure in the even case is proportional to $dx/\sqrt{x(1-x)}$, with an extra factor $4x(1-x)$ in the odd Gram matrix.

Write $\sigma,\eta\in\{0,1\}$ for the two reflection labels with one meaning odd, and set
$$
 a=\sigma-\tfrac12,\quad b=\eta-\tfrac12,\quad m=n-\sigma-\eta .
$$
The block is the ratio of monomial Gram determinants of total degree at most $m$ on triangle and square with the same weight
$$
 x^a y^b(1-x)^a(1-y)^b .
$$
Indeed the polynomial changes are triangular by total degree and the constants cancel. We take $n\ge2$ in the asymptotic analysis.

\newpage

# 2. Products with only one extra factor

Let $F(x,y)=\log(1-x)$, $G(x,y)=\log(1-y)$. Write $\Delta_m(a,b;c,d)$ for the log Gram determinant on $\Delta$ with weight
$$
                   x^a y^b e^{cF+dG}.
$$
We use $|c|,|d|\le1$. Integrability holds at each vertex, since $a,b>-1$ and $b+c,a+d>-2$. The single-factor log determinant is $T_m(a,b;c)=\Delta_m(a,b;c,0)$.

For $\alpha,\beta>-1$ let $D_j(\alpha,\beta)$ be the **log** Gram determinant for $1,x,\ldots,x^j$ on $[0,1]$ with weight $x^\alpha(1-x)^\beta$. Let $p_k^{\alpha,\beta}$ be its degree-$k$ orthonormal polynomial with positive leading coefficient. The squared norm of the monic polynomial is
$$
 h_k(\alpha,\beta)=
 \frac{\Gamma(k+1)\Gamma(k+\alpha+1)\Gamma(k+\beta+1)
        \Gamma(k+\alpha+\beta+1)}
 {\Gamma(2k+\alpha+\beta+1)\Gamma(2k+\alpha+\beta+2)} .
 \tag{1}
$$
Use continuity at removable cases, in particular the beta integral at $k=0$. This is the shifted Jacobi formula [3], or follows by $k$ integrations by parts using the derivative of order $k$ of $x^{k+\alpha}(1-x)^{k+\beta}$. Hence $D_j=\sum_{k=0}^j\log h_k$.

## Separation on the triangle

Change variables to $t=y/(1-x)$. An orthonormal basis for the single-factor measure is
$$
 P_{k,j}(x,y)=p_k^{a,B_j}(x)(1-x)^j p_j^{b,0}(t),
 \qquad B_j=2j+1+b+c,\qquad k,j\ge0 .
 \tag{2}
$$

\newpage

Indeed integrate in $t$ first and use the Jacobian $1-x$. This is a polynomial of degree $k+j$. Among monomials with the largest $y$ power $j$, the largest $x$ power is $k$, with coefficient $1/\sqrt{h_k(a,B_j)h_j(b,0)}$. Ordering by $y$ power first proves triangularity. For $k+j\le m$, multiplication of the squared monic norms gives
$$
 T_m(a,b;c)=\sum_{j=0}^m
                  [D_j(b,0)+D_{m-j}(a,2j+1+b+c)] .
 \tag{3}
$$
The first sum uses $\prod_{j=0}^m h_j(b,0)^{m-j+1}$. On the square the corresponding log determinant is
$$
             S_m(a,b)=\sum_{j=0}^m[D_j(a,a)+D_j(b,b)]
 \tag{4}
$$
by the product basis.

## What is needed for the linear term

Define
$$
 A_m(a,b)=T_m(a,b;a)+T_m(b,a;b)-T_m(a,b;0)-S_m(a,b).
$$
We prove that for a single real constant $\kappa$ independent of the signs,
$$
 \Delta_m(a,b;a,b)-S_m(a,b)
           =A_m(a,b)+mab\,\kappa+o(m).
 \tag{5}
$$
Since $\sum_{\sigma,\eta}ab=0$, this gives
$$
 \log P_n=\sum_{\sigma,\eta=0}^1 A_{n-\sigma-\eta}(a,b)+o(n).
 \tag{6}
$$
Only the linear-order interaction cancels by this argument. In particular (5) leaves an error too large for the proposed constant term.

\newpage

# 3. A boundary variance for polynomials

Consider the orthogonal polynomial ensemble on $\Delta$ of size $(m+1)(m+2)/2$ for the weight in (2). Its density relative to independent copies of the measure is proportional to the square of the determinant of the basis values. Put $\Pi$ equal to projection onto total degree at most $m$. If $U$ is a test function and $[U]$ its sum over the points, determinant expansion gives
$$
 \mathbb E e^{s[U]}=\det(\Pi e^{sU}\Pi)|_{\operatorname{ran}\Pi},
 \qquad
 \operatorname{Var}[U]=\|(1-\Pi)U\Pi\|_{\rm HS}^2 .
 \tag{7}
$$
The variance formula is for real $U$. Both formulas follow by replacing the weight in the Gram integral and differentiating at zero. They apply to our logarithms whenever the indicated integrals exist.

For polynomial tests we prove a logarithmic moment limit by computing the recurrence coefficients near the degree cutoff. This uses the principle of Laurent limits in [4]. See also [5] for multivariate fluctuations on product domains.

## Local limits of multiplication

Use the basis (2) indexed by $(d,j)=(k+j,j)$. Multiplication by $x,y$ has bounded bandwidth in both indices. We describe the coefficients at $d=m+O(1)$, $j/m\to\rho\in(0,1)$. A shift in $d$ is represented by a power of $z$ and a shift in $j$ by a power of $w$, both on the unit circle. Put
$$
 u=(1+\rho)/2,\qquad v_0=(1-\rho)/2 .
$$
The limiting Laurent polynomials for $x,y$ are
$$
 \begin{aligned}
 X&=1-(u-v_0 z)(u-v_0 z^{-1}),\\
 Y&=\tfrac12(1-X)+\tfrac14\left[
 wz(u-v_0 z^{-1})^2+w^{-1}z^{-1}(u-v_0 z)^2\right].
 \end{aligned}
 \tag{8}
$$
They are independent of $a,b,c$.

\newpage

To check (8), changing the right exponent of $p_k^{a,B}$ from $B$ to $B+1$ expands the original polynomial in the new basis using degrees $k,k-1$ only. Orthogonality follows on multiplying lower tests by $1-x$. The coefficients are
$$
 \sqrt{\frac{h_k(a,B+1)}{h_k(a,B)}},
 \qquad -\sqrt{\frac{h_k(a,B)}{h_{k-1}(a,B+1)}} .
$$
Use the leading coefficient and the leading term of $(1-x)p_{k-1}^{a,B+1}$ for the two formulas. Omit the second for $k=0$. By (1) at $B=B_j$ or $B_j+1$ these converge to $u,-v_0$ respectively. The convergence is uniform away from the two endpoints of $\rho$. Taking the Gram matrix of the change gives the symbol of $1-x$.

For $y=(1-x)t$ use the tridiagonal recurrence for $t$ in the $p_j^{b,0}$ basis. The diagonal tends to $1/2$ and the two adjacent coefficients to $1/4$, by the same one-step formula for $1-t$ with fixed exponents. The diagonal term multiplies the $x$ test by $1-x$. For $j$ increasing to $j+1$, the $x$ integral uses the weight of exponent $B_j+2$, so two successive changes give coefficients for $k,k-1,k-2$. In the $(d,j)$ indices these have multiplier $wz(u-v_0z^{-1})^2$. The decreasing shift gives its adjoint. This proves the bandwidth and limit assertions, and fixed products follow by summing finitely many paths.

## The limiting form

For a real polynomial $U$ let $U_r(\rho,w)$ be the coefficient of $z^r$ in $U(X,Y)$. Define the symmetric real form by polarization of
$$
 \mathcal V(U,U)=\int_0^1\int_{|w|=1}
                \sum_{r\ge1}r|U_r(\rho,w)|^2\,d\omega(w)\,d\rho ,
 \tag{9}
$$
where $\omega$ is normalized angular measure.

\newpage

Counting the crossing paths in (7) gives
$$
         m^{-1}\operatorname{Var}[U]\to\mathcal V(U,U).
 \tag{10}
$$
Indeed a positive shift $r$ crosses the cut at exactly $r$ initial degrees, and Parseval in $w$ sums over all second-index shifts. On any fixed interior subinterval in $\rho$, convergence follows by a Riemann sum using (8). The omitted fraction near the endpoints is bounded by a constant times its width, since each row has squared norm bounded by $\|U\|_\infty^2$ and only a fixed number of degrees touch the boundary. We use the same reasoning for finite path expressions below.

# 4. Centered exponential moments

For every fixed real polynomial $U$ we claim
$$
 \lim_{m\to\infty}\frac1m\log
 \mathbb E\exp([U]-\mathbb E[U])=\tfrac12\mathcal V(U,U).
 \tag{11}
$$
The claim holds under all single-factor weights (2). We need this exponential moment at fixed argument, where convergence in distribution of a normalized statistic alone would be insufficient.

Write $J$ for multiplication by $U$ and $M(s)=\Pi e^{sJ}\Pi$ on the finite range of $\Pi$. In a complex strip $|\operatorname{Im}s|\|U\|_\infty<\pi/2$ this matrix is invertible, since the real part of the multiplier is positive. On compact subsets its inverse is uniformly bounded by the corresponding positive lower bound. The derivative of the centered log determinant, divided by $m$, is
$$
 \frac1m\operatorname{tr}\left(M(s)^{-1}\Pi e^{sJ}(1-\Pi)J\Pi\right).
 \tag{12}
$$
It is locally bounded independently of $m$, since $(1-\Pi)J\Pi$ has rank $O_U(m)$ and the operator norms are bounded. The zero polynomial case is immediate.

\newpage

Each Taylor coefficient of (12) at zero is a finite path sum around the cut. To see this, expand $e^{sJ}$ and the Neumann series for $M(s)^{-1}$ to that order. Only a bounded number of boundary layers enter because $(1-\Pi)J\Pi$ is the last factor. Therefore by (8) and the Riemann argument after (10), the limiting coefficient equals the integral over $\rho,w$ of the coefficient from the corresponding half-line computation. Taking the trace in the second index selects total shift zero, which is precisely averaging over $w$.

For this computation fix $\rho,w$. On the full integer line take the Laurent matrix with symbol $U(X,Y)$. Reflect the retained degrees into nonnegative indices. In the compression let $J_-$ be its strictly upper triangular part and $J_+$ its lower triangular part including the diagonal. Write $M_\infty(s)$ for the compressed full-line exponential. By the one-sided supports,
$$
 M_\infty(s)=e^{sJ_-}e^{sJ_+}.
$$
Indeed full-line Laurent matrices commute, and the lower triangular factor preserves the retained half-line. Thus the expression corresponding to the trace in (12) before averaging is
$$
 \begin{aligned}
 \operatorname{tr}\left(M_\infty^{-1} M_\infty'-J_--J_+\right)
 &=\operatorname{tr}(e^{-sJ_+}J_-e^{sJ_+}-J_-)\\
 &=s\operatorname{tr}[J_-,J_+]=s\sum_{r\ge1}r|U_r|^2 .
 \end{aligned}
$$
The commutator is finite rank. Integrate its conjugate for the middle equality. For shifts of equal size $r$ in opposite directions its trace contribution is $r$ times their coefficient product, while unequal sizes give zero trace. Reflection of the degree axis does not affect the answer.

Hence the Taylor coefficients of (12) converge to those of $s\mathcal V(U,U)$. Every locally convergent subsequence has that same analytic limit by the identity theorem. Local boundedness and the normal family theorem give convergence on compact subsets of the strip. Integrate from zero to one to obtain (11).

\newpage

# 5. The logarithmic direction

The single-factor formula gives an exact test for extending the form (9) to $F=\log(1-x)$. Under the weight of (2) we have
$$
 \operatorname{Var}_c[F]=\partial_c^2 T_m(a,b;c)
         =\sum_{j=0}^m \partial_B^2 D_{m-j}(a,B_j).
 \tag{13}
$$
This is uniformly $O(m+1)$ for $|c|\le1$. More precisely,
$$
 \lim_{m\to\infty}\frac1m\operatorname{Var}_c[F]
 =\int_0^1\log\frac{(1+\rho)^2}{4\rho}\,d\rho .
 \tag{14}
$$

To verify it, put $\mathscr G(s)=\log G_{\rm B}(s+1)$ with $G_{\rm B}$ the Barnes function. Telescoping (1) gives
$$
 \begin{aligned}
 D_k(a,B)={}&\mathscr G(k+1)+\mathscr G(k+a+1)
             +\mathscr G(k+B+1)\\
 &+\mathscr G(k+a+B+1)-\mathscr G(a)-\mathscr G(B)
             -\mathscr G(2k+a+B+2).
 \end{aligned}
 \tag{15}
$$
By the Barnes expansion [6], $\mathscr G''(s)=\log s+O(1/s)$ for $s\ge1$, with bounded second derivative on the compact remainder used here. Differentiation of the expansion follows from its sectorial form by Cauchy estimates. Alternatively, two derivatives of the finite gamma products give trigamma sums. Inserting $k=m-j$ yields the integrand of (14) as the limit of a summand for $j/m\to\rho\in(0,1)$. All summands are bounded in magnitude by
$$
                  C\left(1+\log\frac{m+1}{j+1}\right)
$$
by (15). This bound permits passage to the Riemann integral uniformly for the indicated $c$.

\newpage

## No variance is lost at the singularity

We prove the following approximation with $F_s=-\sum_{h=1}^s x^h/h$,
$$
 \lim_{s\to\infty}\limsup_{m\to\infty}
 \frac1m\operatorname{Var}_c[F-F_s]=0 .
 \tag{16}
$$
For an interior value of $\rho$ the Laurent function for $F$ is
$$
 \log(1-X)=\log |u-v_0 z|^2 .
$$
Its positive coefficients are $-(v_0/u)^r/r$, $r\ge1$. Their weighted squared sum in (9) is
$$
 -\log(1-(v_0/u)^2)=\log\frac{(1+\rho)^2}{4\rho},
$$
the full variance density in (14). The coefficients for $F_s$ tend to these monotonically in absolute value. Indeed $X=uv_0(2+z+z^{-1})$ has nonnegative coefficients and $|X|\le1-\rho^2$ on the circle. This proves convergence of $F_s$ in the norm from (9) with limiting squared norm (14).

We also need the actual matrix elements of $F$ near the cut. They are diagonal in $j$ and for each fixed shift in degree converge at interior $\rho$ to the Fourier coefficients just computed. To justify this, the Jacobi polynomial in (2) satisfies for $B>0$
$$
 \int_0^1 \frac{(p_k^{a,B}(x))^2}{1-x}\,x^a(1-x)^B dx
       =\frac{2k+a+B+1}{B}.
$$
Integrate the derivative of $x^{a+1}(1-x)^B(p_k^{a,B})^2$. The derivative term with $xp_k'$ pairs to $k$ by its leading coefficient. Thus the displayed integral stays bounded at $B=B_j$ for $j/m$ in compact subsets of $(0,1)$ near the cut. On $1-x<\epsilon$ the integral of $|F|$ against a product of two such basis functions is uniformly small by Cauchy–Schwarz and $\sup_{0<t<\epsilon}t|\log t|\to0$.

\newpage

Truncating $F$ to a continuous bounded function and approximating it uniformly by polynomials therefore gives the matrix element convergence by (8). For any fixed polynomial $U$ the covariance of $[F],[U]$ is the Hilbert–Schmidt pairing of the crossing matrices in (7). Only finitely many boundary layers matter from $U$. The indices $j/m$ near zero or one give arbitrarily small normalized contribution by Cauchy–Schwarz, (13) and the bounded row norms for $U$. In the interior use the matrix element convergence. Hence
$$
 \lim_{m\to\infty}m^{-1}\operatorname{Cov}_c([F],[U])
                  =\mathcal V(F,U).
 \tag{17}
$$
Here $F$ in the form is the limit of $F_s$. Applying (17) to $F_s$ and using (10) and (14) proves (16).

Exchanging coordinates gives the parallel claims for $G$ under a tilt by $G$. The form on polynomials is unchanged by this exchange in the sense $\mathcal V(U(y,x),U(y,x))=\mathcal V(U,U)$, since at $c=0$ we may exchange $a,b$ and (10) is independent of them. Thus $G_s=-\sum_{h=1}^s y^h/h$ also has a limit in the same seminorm completion. We put $\kappa=\mathcal V(F,G)$, finite and independent of the two exponents. This definition suffices without computing $\kappa$.

# 6. Controlling both factors

Under the base ensemble $c=0$ write
$$
 \Lambda_m(H)=\frac1m\log\mathbb E_0\exp([H]-\mathbb E_0[H]).
$$
For any polynomial $U$ and real $|c|\le1$,
$$
 \lim_{m\to\infty}\Lambda_m(cF+U)
                    =\tfrac12\mathcal V(cF+U,cF+U).
 \tag{18}
$$
Indeed first use Taylor's formula with integrated second derivative and (13)–(14) on $\Lambda_m(cF)$. Next apply (11) to the ensemble tilted by $cF$, whose weight is precisely (2).

\newpage

The shift in the centering of $U$ is given by
$$
 \frac{\mathbb E_c[U]-\mathbb E_0[U]}m
     =\frac1m\int_0^c\operatorname{Cov}_t([U],[F])\,dt
     \longrightarrow c\,\mathcal V(U,F).
$$
Dominated convergence uses (13) and the boundary rank bound in (10), uniform on the integration segment. This proves (18). Interchanging coordinates gives the analogous statement for $cG+U$.

## A convexity argument

For $|c|,|d|\le1/2$ and polynomial $U$, put $H=cF+dG+U$. Let $V$ range over polynomials approaching $dG-cF$ in the seminorm (9). Convexity of the log moment gives
$$
 \Lambda_m(H)\le\tfrac12\Lambda_m(2cF+U+V)
                    +\tfrac12\Lambda_m(2dG+U-V).
$$
Take the upper limit in $m$ at fixed $V$, using (18). Then let $V$ approach its target. Both form arguments approach $H$, giving upper bound $\mathcal V(H,H)/2$.

Conversely for any polynomial $W$,
$$
 \Lambda_m(H)\ge2\Lambda_m(W)-\Lambda_m(2W-H).
$$
The preceding upper bound applies to $2W-H$ as well. Applying (11) to $W$ and then letting it approach $H$ in the seminorm gives the matching lower bound. This argument needs only polynomial approximation in the **limiting** seminorm and the single logarithmic tilts up to order one.

Finally take $c=a,d=b,U=0$ and subtract the two single-factor centered log moments. All centering terms cancel. Multiplying by $m$ and using the Gram determinant identity (7) gives exactly the mixed term $mab\,\mathcal V(F,G)+o(m)$ in (5).

\newpage

# 7. Expansion of the explicit products

For completeness we give details of extracting the terms through order $n$ from (6). Set
$$
 H_0=\log(2\pi),\quad U_0=\log G_{\rm B}(1/2),\quad
 Z=\zeta'(-1),\quad v=\log2 .
$$
By [6,7] the functions and constants used here satisfy
$$
 \begin{aligned}
 \mathscr G(s)&=g(s)+O(s^{-2}),\\
 g(s)&=\tfrac12 s^2\log s-\tfrac34s^2+\tfrac12H_0 s
                          -\tfrac1{12}\log s+Z,\\
 U_0&=v/24-(H_0-v)/4+3Z/2 .
 \end{aligned}
 \tag{19}
$$
Use also $\mathscr G(1/2)=U_0+(H_0-v)/2$ by the recurrence.

In a block with $m=n-\sigma-\eta$ write
$$
 W(a,b)=\sum_{j=0}^m D_j(a,b),\qquad
 Y(a,b)=\sum_{j=0}^m D_{m-j}(a,2j+1+b).
$$
Then the expression from (3)–(6) is
$$
 \begin{aligned}
 A_m(a,b)={}&W(a,0)-W(a,a)-W(b,b)\\
 &+Y(a,b+a)+Y(b,a+b)-Y(a,b).
 \end{aligned}
$$
After inserting (15), the constant arguments of $\mathscr G$ are evaluated exactly. The rest are sums over $s=A m+Bj+C$. For $B\ne0$ use
$$
 \frac{\mathcal I(s_m)-\mathcal I(s_0)}{B}
 +\frac{g(s_0)+g(s_m)}2
 +\frac{B}{12}\big(g'(s_m)-g'(s_0)\big)
$$
up to $O(1)$, where $\mathcal I'=g$ and $s_j=A m+Bj+C$. Omit bounded endpoint contributions if the expansion would be singular there.

\newpage

Indeed ignore at most a fixed number of small arguments before using (19), whose inverse-square errors are summable. Apply Euler–Maclaurin through the fourth derivative. The next boundary term is bounded and the integral of $|g^{(4)}|$ above one is finite. For $B=0$ and growing argument use $(m+1)g(s_0)$. A primitive for the formula is
$$
 \mathcal I(s)=\tfrac16s^3\log s-\tfrac{11}{36}s^3
 +\tfrac14 H_0 s^2-\tfrac1{12}s(\log s-1)+Zs .
$$
Expanding each growing endpoint with
$$
 \log(An+D)=\log n+\log A+D/(An)-D^2/(2A^2 n^2)+O(n^{-3})
$$
gives the following contributions to $A_m$, up to $O(\log n)$. Put $J=H_0/2+2U_0-Z-(\log n)/6$.

| $\sigma+\eta$ | $n^3$ coefficient | $n^2$ coefficient | $n$ coefficient |
|:---:|:---:|:---:|:---:|
| 0 | $2(v-1)/3$ | $-1$ | $J-17v/12$ |
| 1 | $2(v-1)/3$ | $v-1$ | $J+7v/12-1/2$ |
| 2 | $2(v-1)/3$ | $2v-1$ | $J-5v/12$ |

The script *expand.py* implements this substitution and checks the sum. Count the middle row twice. Using (19) and (6) gives
$$
 \begin{aligned}
 \log P_n={}&\tfrac83(v-1)n^3+4(v-1)n^2\\
 &+n\left(-\tfrac23\log n+\tfrac53 v+8Z-1\right)+o(n).
 \end{aligned}
$$
Writing this in terms of $N=2n+1$ proves $R_n=o(N)$. The individual Barnes sums in the table are known more accurately than the mixed correction in (5). A convergent remainder would require controlling the latter beyond order $n$.

\newpage

# 8. A different finite-size formula

Use the coordinates $r=x_1+x_2,s=x_1-x_2$. They turn the diamond into the square $[-n,n]^2$ with both coordinates of the same parity. Changing the integration variables in the original kernel to $(p+q)/2,(p-q)/2$ yields
$$
 K(x,y)=\tfrac12\,\operatorname{sinc}(\pi\Delta r/2)
                   \operatorname{sinc}(\pi\Delta s/2),
$$
where $\operatorname{sinc}(t)=\sin(t)/t$ with value one at zero. The two parity blocks have sizes $(n+1)^2$ and $n^2$. Within each block $K$ is half the identity. After diagonal sign changes the cross block is $\tfrac12 C\otimes C$ where
$$
 C_{jk}=\frac{2}{\pi(2j-2k-1)},\qquad 0\le j\le n,\quad 0\le k<n.
$$
Indeed the longer list starts at $-n$ in each coordinate, and the shorter list at $-n+1$. Remove the alternating signs of the two sinc numerators by row and column signs.

Let $\lambda_j$ be the eigenvalues of $C^\top C$. A Schur complement gives
$$
 P_n=2^{-(n+1)^2-n^2}\prod_{j,k=1}^n(1-\lambda_j\lambda_k).
$$
The checker *verify.py* evaluates the logarithm with 1024-bit ball arithmetic. It uses $Z=1/12-\log A_{\rm Gl}$ where $A_{\rm Gl}$ is Glaisher's constant. It checks seven strict intervals in trillionths, including
$$
 \begin{aligned}
 -0.535027136484&<R_{32}<-0.535027136483,\\
 -0.535054088730&<R_{64}<-0.535054088729.
 \end{aligned}
$$
The separate *audit.py* integrates the occupied angular region directly and uses full site determinants through radius eight. It also compares 36 single-factor triangle determinants with beta moments. None of these tests settles the constant term.

\newpage

# References

1. G. Gouraud, P. Le Doussal and G. Schehr, [Hole probability for noninteracting fermions in a d-dimensional trap](https://arxiv.org/abs/2104.08574v1).
2. G. Del Vecchio Del Vecchio, P. Le Doussal and G. Schehr, [A transition in the hole probability at finite temperature for free fermions in d dimensions](https://arxiv.org/abs/2605.05431v1).
3. NIST Digital Library of Mathematical Functions, [Section 18.3](https://dlmf.nist.gov/18.3), Table 18.3.1.
4. J. Breuer and M. Duits, [Central limit theorems for biorthogonal ensembles and asymptotics of recurrence coefficients](https://arxiv.org/abs/1309.6224v2).
5. R. Bardenet and A. Hardy, [Monte Carlo with determinantal point processes](https://arxiv.org/abs/1605.00361v2).
6. NIST Digital Library of Mathematical Functions, [Section 5.17](https://dlmf.nist.gov/5.17), equation (5.17.5) and Stirling's expansion.
7. T. Ehrhardt, [Dyson's constants in the asymptotics of the determinants of Wiener-Hopf-Hankel operators with the sine kernel](https://arxiv.org/abs/math/0605003v2), following equation (43).
