# Certified quote-dependent Heston calibration

## Scope and assumptions

We fix the nuisance parameters $m=(\kappa,\xi,\rho)$ and calibrate $a=(v_0,\theta)$ using the unweighted price loss
$$\Phi(a,y)=\tfrac12\sum_{i=1}^n(P_i(a)-y_i)^2.$$
Each contract has fixed $K_i,T_i>0$, finite constant $r_i$, and initial stock 100. Assume $v_0,\theta,\kappa,\xi>0$, $|\rho|<1$, and $\kappa-\rho\xi/2>0$ on the certified parameter region. The Feller condition is not required. The Fourier appendix establishes price derivatives of every finite order on compact admissible boxes. In particular $P_i$ is $C^4$ here. Floating-point input values are treated as exact binary numbers. Neither data preprocessing nor fixed nuisance estimates are certified as the true market model.

Let $g=\nabla\Phi$, $H=\partial_a g$, $J$ be the matrix with columns $\nabla P_i$, and let subscript 0 mean evaluation at $(c,y_0)$. Choose a fixed symmetric positive definite $2\times2$ matrix $R$ and a fixed $2\times n$ predictor matrix $M$. Define
$$u=y-y_0,\quad |u|\le\Delta,\quad p(y)=c+Mu,\quad d\ge |M|\Delta,\quad e>0,\quad b=d+e.$$
The housing is $B=c+[-b,b]$, contained in the admissible open parameter domain. Absolute values and bounds in the following are componentwise.

Let
$$T_{kjl}=(R\partial_j\partial_l g(c,y_0))_k,$$
$$U_{kjlm}\ge\sup_{a\in B}|(R\partial_j\partial_l\partial_m g(a,y_0))_k|,$$
$$C_{kij}=(R\partial_j\nabla P_i(c))_k,\qquad V_{kijl}\ge\sup_{a\in B}|(R\partial_j\partial_l\nabla P_i(a))_k|.$$
All these are derivative bounds of the full least-squares objective, including nonzero residual terms.

## Lemma 1: objective derivative identity

For any ordered list $I=(i_1,\ldots,i_s)$ with $0\le s\le3$,
$$ (R\partial_I g)_k=\sum_i\sum_{A\subseteq\{1,\ldots,s\}}\partial_{I_A}(P_i-y_i)\sum_{t=1}^2R_{kt}\partial_{t,I_{A^c}}P_i.$$
For an empty derivative list, the first factor is the residual. Repeated coordinate indices remain distinct positions in the subset sum.

**Proof.** The $s=0$ case is $g_t=\sum_i(P_i-y_i)\partial_tP_i$. For each additional derivative the product rule differentiates either factor of each existing term. Thus every subset of the new list appears exactly once, partitioned by whether it contains the last position. Induction proves the identity, including the necessary multiplicities for repeated coordinates. Premultiplication by constant $R$ commutes with differentiation. The largest price derivative order is $s+1\le4$. $\square$

## Lemma 2: centered derivative and predictor-defect bounds

Set
$$E_{kj}=|(I-RH_0)_{kj}|+\sum_l|T_{kjl}|b_l+\tfrac12\sum_{lm}U_{kjlm}b_lb_m+\sum_i\Delta_i\left(|C_{kij}|+\sum_lV_{kijl}b_l\right),$$
$$\eta_k=|(Rg_0)_k|+\sum_i|(RH_0M-RJ_0)_{ki}|\Delta_i+\tfrac12\sum_{jl}|T_{kjl}|d_jd_l+\tfrac16\sum_{jlm}U_{kjlm}d_jd_ld_m$$
$$\hspace{1em}+\sum_i\Delta_i\left(\sum_j|C_{kij}|d_j+\tfrac12\sum_{jl}V_{kijl}d_jd_l\right).$$
Then, for every $a\in B$ and every quote in the stated box,
$$|I-RH(a,y)|\le E,\qquad |Rg(p(y),y)|\le\eta.$$

**Proof.** For $h=a-c$, Taylor-expand $RH(c+h,y_0)$ to first order. Its constant is $RH_0$, its linear coefficient is $T$, and its second-order integral remainder is bounded by $\tfrac12\sum U|h_lh_m|$. Quote dependence gives the exact identity $H(a,y_0+u)=H(a,y_0)-\sum_i u_i P_i''(a)$. Expand $RP_i''(c+h)$ to order zero; its first-order integral remainder is bounded by $\sum_lV_{kijl}|h_l|$. Substitute $|h|\le b$ and $|u|\le\Delta$ to obtain $E$.

For the defect set $h=Mu$, hence $|h|\le d$. Expand $Rg(c+h,y_0)$ to second order: the constant is $Rg_0$, linear term $RH_0h$, quadratic term $\tfrac12 T[h,h]$, and third-order integral remainder bounded by $\tfrac16 U[|h|,|h|,|h|]$. The exact quote identity is $g(c+h,y_0+u)=g(c+h,y_0)-J(c+h)u$. Expand $RJ(c+h)$ to first order; its constant is $RJ_0$, linear coefficients are $C$, and second-order remainder is bounded by $\tfrac12V[|h|,|h|]$ columnwise. Combining the two linear terms gives $(RH_0M-RJ_0)u$. Applying the triangle inequality and the bounds on $h,u$ yields exactly $\eta$. Convexity of $B$ puts every Taylor segment inside the region on which the remainders are bounded. $\square$

In the implementation every formula is evaluated with outward ball arithmetic, then upper endpoints are used for $E,\eta$. A finite tiling of $B$ can supply $U,V$: take the maximum of valid absolute bounds over all tiles. This is sound because each point of $B$ belongs to a tile. It does not restrict the quote uncertainty set.

## Theorem 3: uniform existence, uniqueness and regional minimality

If $\eta+Ee<e$, then every $y\in y_0+[-\Delta,\Delta]$ has a unique stationary point in $B$, contained in $p(y)+[-e,e]$. That point is a strict local minimizer and the unique minimizer over $B$.

**Proof.** Since $E,\eta\ge0$, $q=\max_k(Ee)_k/e_k<1$. Equip $\mathbb R^2$ with $\|z\|_e=\max_k|z_k|/e_k$. For fixed $y$, let $F(a)=a-Rg(a,y)$. Lemma 2 and integration of $F'$ along segments in $B$ show $\|F(a)-F(a')\|_e\le q\|a-a'\|_e$. The nonempty closed box $C_y=p(y)+[-e,e]$ is contained in $B$, since $|p(y)-c|\le d$. For $a\in C_y$,
$$|F(a)-p(y)|\le|Rg(p(y),y)|+E|a-p(y)|\le\eta+Ee<e.$$
So $F$ maps $C_y$ into itself and is a contraction. The contraction theorem yields a unique fixed point there. Since $R$ is invertible, it is a stationary point. Two stationary points anywhere in $B$ would violate the contraction inequality unless identical.

For every point of $B$, the spectral radius of $I-RH$ is at most its induced weighted norm, which is below one. The real symmetric matrix $R^{1/2}HR^{1/2}$ is similar to $RH$. Its eigenvalues are therefore real and lie strictly between zero and two. It is positive definite; congruence implies $H$ is positive definite. Along every nonconstant segment in $B$, the second derivative of $\Phi$ is positive. Thus $\Phi$ is strictly convex on $B$. The stationary point is interior, because the self-map inequality is strict, and it is the unique minimizer on $B$. Positive definite Hessian also gives strict local minimality in the open parameter domain. No claim outside $B$ follows. $\square$

## Theorem 4: individual parameter and output-price certificates

Under Theorem 3, take a particular quote $y$ in the certified box and a candidate $\hat a\in B$. If $r\ge|Rg(\hat a,y)|$, then
$$|\hat a-a^*(y)|\le z:=(I-E)^{-1}r.$$
For an output contract with $|\partial_k P_{\rm out}|\le L_k$ on $B$, and any returned price $\hat p$ satisfying $|\hat p-P_{\rm out}(\hat a)|\le\epsilon$, one has
$$|\hat p-P_{\rm out}(a^*(y))|\le\epsilon+\sum_k L_kz_k.$$

**Proof.** The segment inequality gives $|\hat a-a^*|\le r+E|\hat a-a^*|$. Since $\|E\|_e\le q<1$, the inverse equals the convergent nonnegative Neumann series $\sum_{m\ge0}E^m$. Iterating the preceding inequality and taking limits proves the parameter bound. For price, integrate the gradient along the segment between $a^*$ and $\hat a$ in convex $B$, bound by $\sum L_kz_k$, and add $\epsilon$ by the triangle inequality. $\square$

The price bound may use the validated Fourier oracle directly; it needs no high-resolution reference price or successful floating optimizer. It still depends on the Heston identity and the trusted Arb implementation. An empirical comparison is not substituted for either enclosure.

## Theorem 5: finite automatic grid selection

Let a finite list of PDE configurations be ordered by a declared cost proxy. For each, compute a finite vector of prices, then bound its error against the exact target using Theorem 4 or direct interval Fourier prices. Accept the first configuration satisfying all prescribed bounds; otherwise return UNRESOLVED. Every accepted output obeys the bounds at the evaluated contracts. If all earlier candidates were evaluated, it has minimal proxy among the accepted candidates in this list.

**Proof.** For each candidate, acceptance checks the containing error bound against the tolerance. Theorem 4 supplies soundness. Any earlier acceptable candidate would have been accepted before the chosen one; any later candidate has no smaller proxy by the declared order. There are finitely many candidates, and each subroutine either completes within its numerical work budget or records an unresolved computation, so the algorithm makes only finitely many subroutine calls. This is not a theorem about wall-clock deadlines or all possible grids. $\square$

## Attribution

The contraction argument, interval verification and parametric inclusion framework are established mathematics. The contribution evaluated here is the Heston-specific implementation and comparison of enclosure constructions, not an assertion that these foundational ideas are new. See the bibliography for Ponleitner and Schichl (2021), Rump (2010), Johansson (2018), and Heston (1993). The appendices distinguish a proven domain-expansion error decomposition from an unproved convergence claim for a specific finite-difference scheme.

## Lemma 6: higher-order extension used in the exploratory rescue tests

Suppose prices are $C^5$. In addition to $T$ and $C$, define
$$Q_{kjlm}=(R\partial_j\partial_l\partial_mg(c,y_0))_k,\quad W_{kjlmn}\ge\sup_B|(R\partial_j\partial_l\partial_m\partial_ng(a,y_0))_k|,$$
$$C^{(3)}_{kijl}=(R\partial_j\partial_l\nabla P_i(c))_k,\quad V^{(4)}_{kijlm}\ge\sup_B|(R\partial_j\partial_l\partial_m\nabla P_i(a))_k|.$$
A valid alternative to Lemma 2 is
$$E_{kj}=|(I-RH_0)_{kj}|+\sum_l|T_{kjl}|b_l+\tfrac12\sum_{lm}|Q_{kjlm}|b_lb_m+\tfrac16\sum_{lmn}W_{kjlmn}b_lb_mb_n$$
$$\qquad+\sum_i\Delta_i\left(|C_{kij}|+\sum_l|C^{(3)}_{kijl}|b_l+\tfrac12\sum_{lm}V^{(4)}_{kijlm}b_lb_m\right),$$
$$\eta_k=|(Rg_0)_k|+\sum_i|(RH_0M-RJ_0)_{ki}|\Delta_i+\tfrac12\sum_{jl}|T_{kjl}|d_jd_l+\tfrac16\sum_{jlm}|Q_{kjlm}|d_jd_ld_m$$
$$\qquad+\tfrac1{24}\sum_{jlmn}W_{kjlmn}d_jd_ld_md_n+\sum_i\Delta_i\left(\sum_j|C_{kij}|d_j+\tfrac12\sum_{jl}|C^{(3)}_{kijl}|d_jd_l+\tfrac16\sum_{jlm}V^{(4)}_{kijlm}d_jd_ld_m\right).$$

**Proof.** Taylor's integral formula in a direction $h$ is
$$f(c+h)=\sum_{j=0}^{N-1}\frac{D^jf(c)[h^j]}{j!}+\frac1{(N-1)!}\int_0^1(1-t)^{N-1}D^Nf(c+th)[h^N]dt.$$
Its remainder is bounded componentwise by a bound on $|D^Nf|$ contracted with $|h|^N/N!$. Apply it to $RH(\cdot,y_0)$ with $N=3$, and to $RP_i''$ with $N=2$, in the exact Hessian quote identity used in Lemma 2. This gives the displayed $E$. Apply it to $Rg(\cdot,y_0)$ with $N=4$, and to $R\nabla P_i$ with $N=3$, in the exact gradient quote identity. Subtract the constant quote term $RJ_0u$, combine the remaining linear terms, and use $|h|\le d$. This gives the displayed $\eta$, including all coefficients $1/2,1/6,1/24$. The product-rule proof of Lemma 1 applies with $s=4$ without modification; price derivatives up to five suffice. The same convex segment argument and Theorem 3 then apply. $\square$

The online implementation uses third-degree price Taylor enclosures even when an order-four family certificate is available. Extra center derivatives may be ignored safely: the fourth derivative bounds required for its remainder are still contained in the saved jets. This is a computational choice, not an assertion of the sharper online order.
