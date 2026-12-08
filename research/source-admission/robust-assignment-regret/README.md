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


## RA-2: Loss-aware perfect-readout query certificates — 8 December 2026

Status: PASS_CONDITIONAL_QUERY_MATHEMATICS_ONLY. The exact RA-1 parent and its nested S2-S4 archive were hash-, CRC- and manifest-verified. No refitting or new empirical observations.

For two fixed forecasts a<=b, define f(t)=clip(t,a,b) for MAE and f(t)=(b-a)t for MSE. Set A_i=f(L_i), B_i=f(U_i) for the declared Cartesian truth intervals. Forward mean assignment regret is [f(y_1)-f(y_2)]_+, and reverse regret is its opposite positive part. The optimal deterministic zero-query worst regret is V0=min([B1-A2]_+,[B2-A1]_+). If coordinate i is perfectly revealed and assignment can change, the conditional minimax regret is g_i(t)=min([t-A_j]_+,[B_j-t]_+), where t=f(y_i) and j is the other coordinate. Its maximum over the revealed coordinate is attained at clamp((A_j+B_j)/2,A_i,B_i). Thus the minimum worst-case count to meet a stipulated tolerance is exactly 0, 1 or 2, using V0, min of the two one-query bounds, and zero. If V0>0 and both transformed intervals have positive width, a single reveal cannot ensure zero uniformly. This is an ideal scalar-reveal model, not a model of EL.

Separate fixed-incumbent arbitrary-n verification: if realized assignment regret is zero, force any endpoint whose opposite endpoint's reveal cannot resolve an original RA-1 conflict. The remaining original conflict edges require a minimum-weight vertex cover after removal of forced vertices. This gives exact offline minimum verification cost; if realized regret is positive, zero certification is infeasible. An online unit-cost witness strategy queries both uncertain endpoints of a conflict, or its only uncertain endpoint. Its disjoint witness sets give at most twice the offline minimum count when the incumbent is realized optimal. It rejects a fully revealed conflict; no factor for arbitrary weights, changing assignments or general positive tolerance is claimed. Vertex cover, interval querying and witness-set competitive proofs are established prior art; see Halldorsson and de Lima, TCS 2021, DOI 10.1016/j.tcs.2021.03.021; Chaplick et al., TCS 2021, DOI 10.1016/j.tcs.2021.09.032; Erlebach et al., Algorithmica 2023, DOI 10.1007/s00453-022-01035-6. The exact loss-specific specialization's priority remains HOLD.

QA: 2,250 pair instances, 4,500 zero-query and 9,000 one-query checks, 33,000 direct reveal-grid checks, 27,000 tolerance checks. Separate 504 synthetic n=2..8 cases, 1,008 loss cases, 73,152 query subset checks and 1,416,528 direct scenario evaluations. All 729 feasible cases matched weighted and unit optimum enumeration; all 729 adaptive certificates passed the factor-two check (320 matched optimum; 189 attained ratio two for nonzero optimum). The remaining 279 cases are infeasible, not successes.

Historical stress: 527 repeated pair appearances from 210 distinct pairs, ten modules and 100 dependent rosters. Same measured-center stipulated boxes as RA-1. All 28,458 direct pair checks and 18 RA-1 zero-query count matches passed. At radius 0.5 pp:

| Loss | Tolerance (own units) | Zero / one / two queries |
|---|---:|---:|
| MAE | 0 pp | 413 / 0 / 114 |
| MAE | 0.05 pp | 419 / 8 / 100 |
| MAE | 0.1 pp | 432 / 19 / 76 |
| MSE | 0 pp^2 | 367 / 0 / 160 |
| MSE | 0.05 pp^2 | 378 / 0 / 149 |
| MSE | 0.1 pp^2 | 387 / 5 / 135 |

At 0.5 pp, 98 MAE appearances have a strictly smaller one-query minimax bound. None of the tested historical appearances requires exactly one reveal to guarantee zero uniformly at the tested radii. These are hypothetical worst-case perfect-scalar budgets, not realized image acquisitions, real costs, validated uncertainty or independent experimental observations. Measured centers are retrospective. Clean copied-source replay 7/7 result files byte-identical; controlled archive 17/17 manifest entries, ZIP CRC and Drive SHA-256 verified. No private source rows or archive contents published. R244-P1 and R255 unchanged; R256 independent evidence remains HOLD. Next priority is independently justified information-contraction evidence rather than more post hoc threshold tuning.
