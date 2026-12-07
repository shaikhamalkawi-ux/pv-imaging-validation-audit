# 32b PV — SIM2-H | Empirical reference-code deletion stress test

**PASS_FINITE_REFERENCE_CODE_DELETION_ONLY.** R256 evidence gate, not a promoted scientific manuscript or new physical campaign. Adopted manuscript R244-P1 and latest completed scientific baseline R255 remain unchanged. This analysis follows the model-specific reference-dependent loss result in SIM2-G, but uses existing original Garaj measurement traces rather than simulated curves. The question is deliberately narrower: how do finite sets of *recorded* reference choices affect reference-relative loss and contribution labels? It is not an inverse solution, an actual missing-metadata study, or verification of the CEC model fiber.

## Source and prospective rules
Garaj et al. (2021), DOI [10.17632/vxj8bkkfkg.1](https://doi.org/10.17632/vxj8bkkfkg.1), CC BY 4.0. Twenty single-cell laminates, not full modules. Exact R254 parent and nested parent in R255 verified; all ten source parts and their original IV members verified. Keep the five source irradiation codes a–e as codes (no inferred W/m² or per-record cell temperature). Compare same sample, reference-stage `ref`, same side, same irradiation code with deliberate deletion of the irradiation-code matching restriction. Every reference code is included in the latter finite set; other-code comparisons are intentionally mismatched and not physically admitted healthy references for the original task. These metadata are present in the source. Hold each current trace fixed in the scalar analysis; 3 versus 15 reference trace alternatives. For the joint label-set audit retain all three current traces, hence 9 versus 45 pairs per condition. No fitted model, EL pixels or independently calibrated instrument error. Primary is sampled power on the source voltage grid; sensitivity: piecewise-linear power maximum and source current-grid representation with the parent padding trim. The three stored columns and two grid representations are not independent acquisitions. See PROTOCOL.md.

## Findings
| Quantity | Primary I sampled | I linear | V sampled | V linear |
|---|---:|---:|---:|---:|
| Joint singleton with code | 607/620 | 607/620 | 604/620 | 604/620 |
| Joint singleton with matching restriction deleted | 35/620 | 35/620 | 35/620 | 35/620 |
| Joint singleton restored by code | 572 | 572 | 569 | 569 |
| Nominal label-set changes with a different reference code (2480 comparisons/configuration) | 2067 | 2067 | 2067 | 2067 |
| Nominal positive-to-class-0 crossings | 1186 | 1186 | 1186 | 1186 |
| Nominal class-0-to-positive crossings | 10 | 10 | 10 | 10 |

All 20 samples have at least one restored joint singleton in the primary comparison. The equal-sample mean singleton fraction is 98.4% with the code, 3.5% with the matching restriction deleted; these and the row-level fractions describe the finite clustered catalogue, not population accuracy. For trace 0 with current Pmp fixed, the median half-width of the convex hull of the finite set of reference-relative losses is 0.034507 pp using the matched code versus 120.650228 pp using all five codes, with strict contraction on all 620 keys. Using all three current traces separately yields medians 0.034494 versus 120.609159 pp. The broad deletion hull deliberately includes lower-power references giving large negative losses (apparent gains); the hull is not an interval of physically feasible ageing losses, a calibrated uncertainty bound or a claim that every interior value is attainable. The maximum absolute error of a midpoint estimator relative to these *specified alternatives* equals the half-width because both finite-set extrema are attained. This is a standard minimax interval fact, not a new theorem. The empirical loss definition is 100(1-Pcurrent/Preference) and is distinct from the adopted R244 fixed-nameplate response 100 Pmp/Pnom. The nominal comparison uses reference trace 0 and current trace 0. The original matched labels remain unchanged.

Interpretation: fair modality comparisons should use a shared, justified electrical-reference protocol; this test does NOT imply that a curve or EL image cannot infer the irradiation code, that a real measurement protocol would select arbitrary mismatched references, or that EL does or does not add information. No code-recovery classifier was fitted. This is previously studied source data, not an external held-out cohort or a real sensor-uncertainty assessment. No new scientific version or manuscript integration on the strength of this stress test alone.

## Verification and reproduction
Python 3.13.5, NumPy 2.3.5, pandas 2.2.3. Exact original R254 package SHA-256 `e5125c9f82e6f52665e7b585304e74c764cbaacfcfb74533ea0da57348eb37d4`, R255 package SHA-256 `c93344a0be2e11ae9da11fe80c06732004cf1fbbc5915ea99bace1bb0b75a460`; R255 contains the byte-identical R254 parent. Obtain them from the controlled project archive and the ten existing original source ZIP parts. No raw third-party data is redistributed in the new package. Source hashes checked against R254 provenance. The scripts enforce manifests and trace identities.

```
bash reproduce.sh /path/to/R254.zip /path/to/R255.zip /path/to/Garaj_parts /path/to/new_output
```

The fresh output directory must not exist. Independent verification uses raw CSV extraction and scalar interpolation/segment extrema, then direct ratio-based class determination and finite-set evaluation. It checked 10 original part SHA/CRC, 1,560 IV members, 4,680 trace records (18,720 scalar endpoints), 111,600 comparisons, 59,520 interval scalar checks, 133,920 midpoint-candidate checks, 4,960 joint label sets and 4,712 summary scalars. Matched-parent alternative checks: 22,320; maximum q discrepancy 8.53e-13 log units. Independent raw endpoint maximum absolute difference 7.11e-15 in corresponding units; loss difference 1.65e-12 pp and interval difference 1.60e-12 pp. Eight output files were byte-identical in a separate complete rerun. `results/run/QA_CLEAN_REPLAY.json` records checks. `results/aggregate_summary.csv` is a public-safe derived subset of `summary.csv` excluding the per-sample grouping, not an additional computed study. Public repository receives original code, documentation, QA and this aggregate subset only. Complete individual ledgers remain in the controlled Drive archive. No upstream datasets or wheels are distributed; do not assume open-source reuse rights merely from public readability.

## Parent and source pointers (author-controlled)
- [R254](https://drive.google.com/file/d/1u_nK2x05BOedMQS6UbREXeRtT0WcEAoz/view)
- [R255](https://drive.google.com/file/d/1CdVAKfIdFt0W3eEZuCHhxUlrWiBEoxcm/view)
- [Garaj original parts](https://drive.google.com/drive/folders/15jSczbVl1GTICGr0R4fcCFkcnSdAU9r8)
- [SIM2-G](https://drive.google.com/file/d/1bdkNQR1jwXF9D1VL6qB6WEpi5k58SfO_/view)
- [Project](https://drive.google.com/drive/folders/11P2YQ-sljV_USekXA948BghnaKxDkoSe)

Preserve originals and all unique gate evidence. The next scientific priority is independent matched-condition module-level evidence (INFINITY still requires recovered/verified source), or closure of Sandia raw-feature reproduction, rather than another Garaj model tuning study. Do not conflate reference-code deletion, condition-specific CEC model ambiguity, and actual optical information gain.
