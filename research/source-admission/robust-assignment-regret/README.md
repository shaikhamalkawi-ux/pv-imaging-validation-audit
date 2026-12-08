# Coupled-box assignment regret (RA-1) — 2026-12-08

**PASS_CONDITIONAL_MATHEMATICS_AND_HISTORICAL_STRESS_ONLY.** R244-P1 and R255 remain unchanged; the independent-evidence gate R256 remains HOLD. This is a research-gate extension, not a promoted manuscript or a worldwide priority claim.

For a fixed multiset of predictions p_j, incumbent assignment z_i=p_pi(i), and true values in declared Cartesian coordinate intervals [L_i,U_i], worst mean MAE/MSE assignment regret is exactly the maximum-weight assignment divided by n, with weights M_ij=max over s in {L_i,U_i} of [loss(s,z_i)-loss(s,p_j)]. This follows by interchanging the two maxima and the endpoint monotonicity of the loss difference. The resulting adverse vertex attains the bound. This evaluates a fixed assignment in polynomial time, not an unrestricted minimax assignment algorithm.

If L_i<=L_j and U_i<=U_j but z_i>z_j, swapping the assigned predictions cannot increase worst regret: when the truths are ordered, apply the Monge inequality; when reversed, the two truths can be swapped within their boxes while preserving the oracle loss. Common-radius boxes therefore admit a center-sorted minimax assignment. Arbitrary nested intervals do not justify midpoint sorting.

For every z_i<z_j, zero worst MAE regret holds iff min(U_i,z_j)<=max(L_j,z_i); zero worst MSE regret holds iff U_i<=L_j. For MAE the threshold-crossing representation gives the necessity and sufficiency; squared loss follows by strict inversion improvement. Coincident forecasts impose no constraint. For intervals [c_i-r,c_i+r], the exact zero-regret radius is min over z_i<z_j of max((c_j-c_i)/2,z_i-c_i,c_j-z_j) for MAE, and min of (c_j-c_i)/2 for MSE. Empty minimum means infinity; negative boundary means no admissible nonnegative radius. Equality is allowed. For n=2, d=z_j-z_i>0 and Delta=c_j-c_i, the tolerance tau>=0 is admitted for all r under MAE if tau>=d; otherwise r<=max((tau+Delta)/2,tau+z_i-c_i,tau+c_j-z_j). For MSE r<=(Delta+tau/d)/2. Zero forecast gap makes both certificates unconditional with respect to the box.

QA: 2,568 synthetic instances; 54,432 fixed assignment comparisons, 133,200 exchange checks, 1,021,824 vertex and 707,616 interior assignment-loss evaluations; 11,590 exact rational radius/tolerance checks. Independent permutation oracle minima checked on 45,504 corner and 120,528 interior scenarios. Eight fixed assignments of size 10, 25, 50 and 100 passed attaining-witness checks. Of 17,088 checks with distinct forecasts, the independent cost-entry outer rectangle strictly overestimated coupled regret in 15,110, including 336 false nonzero certificates. These are finite synthetic checks, not population rates.

Historical stress demonstration: 527 repeated pair appearances (210 distinct pairs, ten modules, 100 dependent rosters); the same retained forecasts are assigned in the measured-center order. Stipulated common radii around measured centers, not calibrated uncertainty or an available predictor without electrical measurements:

| Radius (pp) | Both orders possible | Zero MAE regret | Zero MSE regret | Both orders possible, distinct forecasts, zero MAE |
|---:|---:|---:|---:|---:|
|0|0|527|527|0|
|0.05|17|521|513|8|
|0.1|49|512|487|25|
|0.25|130|468|426|42|
|0.5|203|413|367|46|
|1|296|310|283|27|
|2|355|237|236|1|
|4|398|193|193|0|
|8|463|128|128|0|

All 9,486 conditional loss/box comparisons agree with direct four-corner evaluation, with maximum numeric discrepancy 2.2737367544323206e-13 in the respective loss units. Separate clean replay: 9/9 files byte-identical; controlled archive manifest 21/21, ZIP CRC PASS. No original images, source rows, private data, individual records, or rosters are published here.

Prior art: [Aissi et al. 2005](https://doi.org/10.1016/j.orl.2004.12.002), [Pereira and Averbakh 2011](https://doi.org/10.1016/j.cor.2010.11.009), [Burkard et al. 1996](https://doi.org/10.1016/0166-218X(95)00103-X). The contribution is a proved shared-coordinate specialization and loss-specific precision certificate, not a claim that robust assignment, sorting or Monge methods are new. Exact specialization priority remains HOLD pending focused prior-art review.

No validated instrument bounds, optical information gain, avoided image acquisition, real field saving, or new independent physical cohort established. Zero assignment regret does not mean zero prediction error. A future experiment must independently justify the uncertainty set and whether an additional measurement contracts it. Full proof, code, tests and controlled evidence are preserved in the private project archive; no new scientific manuscript version is promoted.
