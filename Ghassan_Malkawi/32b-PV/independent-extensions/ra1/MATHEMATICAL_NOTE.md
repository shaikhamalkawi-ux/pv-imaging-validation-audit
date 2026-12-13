# Coupled-box assignment regret and loss-specific precision certificates

32b PV — R256 research gate RA-1, 8 December 2026. Author review only. R244-P1 and R255 unchanged.

## 1. Problem and scope

The adopted paper distinguishes the prediction of a multiset of power values from their assignment to observations. We extend the latter task, keeping the predicted multiset fixed. Let $p=(p_1,\ldots,p_n)$ be the forecast multiset, $\pi$ a permutation, $z_i=p_{\pi(i)}$, and $B=\prod_i[L_i,U_i]$ a declared nonempty compact Cartesian set for the measured/true power ratios. This set is a mathematical hypothesis, not a statement of statistical independence. Use $\ell_1(y,p)=|y-p|$ (MAE) or $\ell_2(y,p)=(y-p)^2$ (MSE). Define

$$A_k(y,\pi)=n^{-1}\sum_i\ell_k(y_i,p_{\pi(i)}),\quad R_k(y,\pi)=A_k(y,\pi)-\min_{\sigma\in S_n}A_k(y,\sigma),\quad W_k(B,\pi)=\max_{y\in B}R_k(y,\pi).$$

The oracle rearranges the *same* predicted values. Thus regret is nonnegative but a small regret does not imply a small magnitude error. This note concerns deterministic assignments and their conditional loss guarantee; it does not fit a predictive model or assert that any EL image creates a valid box.

## 2. Proposition 1 — Exact certificate by coupled-loss matching

For each incumbent assignment, form the matrix

$$M_{ij}^{(k)}=\max_{s\in\{L_i,U_i\}}\{\ell_k(s,z_i)-\ell_k(s,p_j)\}.$$

Then

$$\boxed{W_k(B,\pi)=\frac1n\max_{\sigma\in S_n}\sum_i M_{i,\sigma(i)}^{(k)}.}$$

**Proof.** Expand the regret against the optimal comparator as a maximum over all comparator permutations. The two maxima (over the compact box and finite set of permutations) commute. For a fixed comparator, the difference is additive across coordinates, and the Cartesian box allows each coordinate to maximize its own term. For absolute loss, $|y-a|-|y-b|$ is monotone (possibly constant) in $y$, increasing when $a<b$ and decreasing when $a>b$. For squared loss, $(y-a)^2-(y-b)^2=2(b-a)y+a^2-b^2$, an affine function. In both cases a maximum is attained at one interval endpoint. Consequently the remaining maximization is precisely a maximum-weight assignment. Selecting the maximizing endpoint in each row for an optimal comparator yields a jointly feasible adverse scenario; if another comparator improved on it, that would contradict global maximality. Thus the bound is attained, including zero and tied cases. QED.

The $n^2$ weights are calculated directly, followed by a standard polynomial-time linear assignment solve; a cubic-time Hungarian implementation is one option. This eliminates the need for explicit $2^n$ vertices or $n!$ comparator permutations to **evaluate a specified incumbent**. No general-case polynomial claim is made for choosing an optimal incumbent. If an actual joint set lies inside the box, the box result is an upper bound; it need not be sharp on the smaller joint set.

### Why coupling matters

The standard independent cost-entry interval model replaces the common row value by independent cost intervals. Let $c^-_{ij}=\min_{s\in[L_i,U_i]}\ell_k(s,p_j)$ and $c^+_{ij}=\max_{s\in[L_i,U_i]}\ell_k(s,p_j)$. Its corresponding regret matrix is $M^{ind}_{ij}=c^+_{i,\pi(i)}-c^-_{ij}$ for $j\ne\pi(i)$, and zero for $j=\pi(i)$. Pointwise $M^{ind}_{ij}\ge M_{ij}$, so it is an outer relaxation. It can falsely refuse a zero-regret certificate. Example: forecasts 90 and 91, both truth intervals [88,89]. Absolute loss of either assignment is exactly 181 minus the sum of the truths; coupled worst regret is zero. The independent cost rectangle gives mean regret 1, by using mutually inconsistent costs from a row. The synthetic example is not PV field evidence.

## 3. Proposition 2 — Exchange dominance for componentwise ordered intervals

If $L_i\le L_j$, $U_i\le U_j$, and $z_i>z_j$, interchange these two assigned predictions to obtain $\pi'$. Then $W_k(B,\pi')\le W_k(B,\pi)$ for both losses.

**Proof.** Fix any $y\in B$. If $y_i\le y_j$, the ordinary two-point Monge inequality yields $A_k(y,\pi')\le A_k(y,\pi)$; the oracle term is unchanged. If $y_i>y_j$, let $y'$ be $y$ with those two coordinates interchanged. Since $L_i\le L_j\le y_j<y_i\le U_i\le U_j$, the swapped coordinates are still inside their respective intervals. The incumbent at $y'$ has exactly the loss of the interchanged assignment at $y$, and the oracle depends only on the multiset of truths, so $R_k(y,\pi')=R_k(y',\pi)$. In either case the new regret is no larger than the old worst regret. Maximize over $y$. QED.

Corollary: choose a linear extension of the partial order induced by the two interval endpoints, breaking identical-interval ties by index. Starting from an optimal deterministic assignment, repeatedly swap inverted comparable pairs. The sum of (linear-extension position) times (assigned forecast rank) strictly increases for each strict inversion, hence the process terminates and regret never increases. There is a minimax assignment respecting this partial order. If all intervals are componentwise comparable, assigning sorted predictions in the common interval order is minimax. In particular, for common-radius intervals $[c_i-r,c_i+r]$, sorting their centers is minimax for both losses. Ties in forecast values are immaterial. This is a tractable ordered-bound special case, not a solution of the general independent cost-entry robust assignment problem.

Nested unequal intervals may be incomparable. A deterministic midpoint ordering is not generally optimal. For absolute loss, forecast values (0,1), true intervals [-10,2] and [0.2,0.2]: assigning 0 to the first interval gives worst mean regret 0.8; assigning 1 gives 0.2, despite the first center being lower. The negative toy values are arbitrary mathematical units, not powers. For squared loss the test suite also retains explicit three-point counterexamples.

## 4. Proposition 3 — Zero-regret certificates

For every pair with $z_i<z_j$, the necessary and sufficient conditions for $W_k(B,\pi)=0$ are

$$\begin{array}{ll}k=1:&\min(U_i,z_j)\le \max(L_j,z_i),\\k=2:&U_i\le L_j.\end{array}$$

Pairs with identical forecast values impose no constraint.

**Proof (MAE).** At threshold $t$, let $a(t)=\#\{i:y_i>t,z_i\le t\}$ and $b(t)=\#\{j:y_j\le t,z_j>t\}$. The total absolute loss is the integral of $a+b$ by the layer-cake identity for absolute distance. At each threshold the sorted matching simultaneously attains the minimum number of mismatches $|a-b|$. Therefore the total regret is $2\int\min(a,b)\,dt$ (divide by $n$ for mean regret). It is positive iff a pair contributes opposing threshold crossings on an interval of positive length. Such a pair with $z_i<z_j$ can do so for some feasible truth iff $\min(U_i,z_j)>\max(L_j,z_i)$: necessity by bounds and sufficiency by choosing $y_i=U_i,y_j=L_j$. Finite pair count ensures the union of zero-length intersections has zero measure. Thus the stated pairwise condition is equivalent to zero worst regret. QED.

**Proof (MSE).** The cost difference on reversing a strictly inverted pair is $2(z_j-z_i)(y_i-y_j)$ in the summed loss. If $U_i>L_j$ and $z_i<z_j$, choose the two indicated endpoints to obtain a positive improvement. Conversely if every distinct-forecast pair is ordered throughout the box, every feasible truth is matched in nondecreasing order up to ties. Sorting is optimal by the Monge inequality. QED.

This is an $O(n^2)$ zero-regret test requiring neither full assignment solve nor known exact truth ordering. It is loss-specific: ambiguous true ordering can have zero MAE regret even when both predicted values are distinct, whereas the same ambiguity prevents a zero MSE certificate. For two observations, dividing the pair swap loss by two recovers R244's overlap-length and product-of-widths identities for exact observations.

## 5. Corollary — Sharp common-radius boundary

Set $L_i=c_i-r,U_i=c_i+r$ for $r\ge0$, with fixed assigned predictions. Put $\Delta_{ij}=c_j-c_i$. For each pair $z_i<z_j$, positive absolute-loss reversal is possible exactly when all three inequalities hold: $2r>\Delta_{ij}$, $r>z_i-c_i$, and $r>c_j-z_j$. For squared loss, only the first is required. Thus the zero-regret radii are exactly $0\le r\le\rho_k$, where

$$\rho_1=\min_{z_i<z_j}\max\{\Delta_{ij}/2,z_i-c_i,c_j-z_j\},\qquad \rho_2=\min_{z_i<z_j}\Delta_{ij}/2.$$

The minimum over an empty set is $+\infty$; a negative boundary means no admissible nonnegative radius. Equality is certified, unlike strict label uniqueness in R253. Proof follows by substituting the intervals into Proposition 3 and using the equivalence of strict overlap and the three strict inequalities. This sharp threshold concerns *assignment regret*, not class-label stability or an instrument specification.

### Exact positive-tolerance boundary for n=2

Write $z_i<z_j$, $d=z_j-z_i>0$, $\Delta=c_j-c_i$. The two possible assignments differ by the signed interval-overlap term (absolute loss) or $d(y_i-y_j)$ (squared mean loss), so

$$W_1(r)=[\min\{d,2r-\Delta,c_i+r-z_i,z_j-c_j+r\}]_+,\quad W_2(r)=d[2r-\Delta]_+.$$

For any declared mean regret tolerance $\tau\ge0$, absolute loss is certified for all radii if $\tau\ge d$. Otherwise it is certified iff

$$r\le\max\{(\tau+\Delta)/2,\tau+z_i-c_i,\tau+c_j-z_j\}.$$

For squared loss the condition is $r\le(\Delta+\tau/d)/2$. If $d=0$, all radii are admitted for both losses. Again negative thresholds mean an empty nonnegative admissible set; equality is included. The conditions follow directly from the displayed piecewise-linear expressions and apply even when the incumbent is not minimax. In the common-radius box, Proposition 2 shows that sorting the centers is minimax, so these pair thresholds also apply to a minimax assignment with that sorting. For arbitrary $n$ and positive tolerance, $W_k(B_r,\pi)$ is nondecreasing in $r$ and Proposition 1 gives a direct certificate; no closed-form general positive-tolerance radius is asserted.

## 6. Information interpretation

If a justified electrical/optical observation restricts the feasible set to a subset, the worst regret of a fixed assignment cannot increase. A decision maker with an externally justified loss tolerance can stop if the certificate passes, even without full ordering information. Failing a certificate does not mean EL is the right additional measurement; its set-contraction effect, uncertainty, and cost would need independent evidence. A wide box constructed from an uncertain forecast is not automatically a valid error model. If the magnitude forecast changes, this is a different assignment problem and the certificate must be recomputed. No calibrated EL uncertainty or field saving is inferred.
