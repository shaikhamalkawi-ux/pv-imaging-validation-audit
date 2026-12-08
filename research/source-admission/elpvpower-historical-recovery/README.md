# ELPVPower historical source and model replay — 8 December 2026

Status: scoped historical reproduction, not independent new validation. R244-P1 and R255 are unchanged; R256 remains HOLD for independent evidence.

The four protected ELPVPower archive parts passed their frozen SHA-256 and CRC checks. The R238 inventory verifier checked 722 manifest files and 721 source records from the retained Dataverse checksum inventory. Using the recovered original R185 feature extraction function, all 719 source PNGs were decoded and their 31,636 float32 feature coordinates reproduced with zero discrepancy. The fresh feature matrix is byte-identical to the archived R185 matrix. The source members were verified against the original inventory; the reconstituted four-part archive is not claimed to be the original monolithic ZIP byte stream.

The original R185 targeted-row and R186 pressure-level holdout rosters were recovered and regenerated exactly. An independent membership audit passed 200 target scenarios and 2,000 matched control lists, including fixed test support, physical-unit exclusion, source stratum matching and R186 pressure-level exclusion. The 100 R186 pressure-level rosters also match the archived R189, R190 and R191 inputs. R185 and R186 executed 2,400 and 3,600 primary fits respectively.

| Historical stage | Registered artifacts compared | Byte-identical |
|---|---:|---:|
| R185 design outputs | 3 | 3 |
| R186 | 8 | 8 |
| R189 | 10 | 10 |
| R190 | 15 | 15 |
| R191 | 13 | 12 |
| Total | 49 | 48 |

The R185 complete 200-row model-error table retained in R186 was also numerically compared. The maximum difference was 0.0000697545 percentage points for EL and 1.06582e-13 percentage points for metadata. The mean EL contrast was 1.3177091383 historically and 1.3177091397 in the rerun. This table is not byte-identical and is not counted among the 49 registered comparisons above. R185's initial archived package was metadata-only.

One R191 verification JSON differs because its historical version contains three supplemental nested-search audit fields not emitted by the recovered original verifier. A separate centered-ridge verification executed 3,960 inner model fits and reproduced all ten historical training-only feature choices; maximum difference in selected inner MAE was 4.44089e-16 percentage points. The original JSON is preserved. R191's registered numerical result tables are unchanged.

These replays concern existing observations and dependent repeated splits of ten target T1 modules. The source-order phase proxy is not authenticated physical load/release. Neither optical calibration nor field-level benefit nor independent external generalization is established. Later R192–R216 stages and other final-manuscript endpoint models have not been exhaustively recovered or rerun by this gate.

The controlled recovery archive contains the five recovered historical packages, current replay outputs, source manifest, execution logs, independent verification script, SHA comparison ledger, and QA. Clean-extraction verification passed 89 manifest entries. No source PNGs, individual source-derived records, rosters, or private archive contents are released on this page.


## Independent reconstruction of selected S2–S4 results — 8 December 2026

The exact R185 feature matrix and R186 pressure-level rosters recovered in the earlier audit were linked to the adopted R244 source. A bounded search did not locate the original R192–R211 executable packages; subsequent historical stages have not been exhaustively searched. The new code is an independent reconstruction from the documented method, not an original historical executable.

All 102 selected displayed numeric/count checks match R244 at the published display precision, including repeated section-specific displays. A clean-extraction replay produced 18/18 byte-identical result files. The reconstructed analysis includes:

- 110 centered normal-equation model comparisons (maximum prediction difference 2.0464e-12 pp).
- 2,400 finite model/roster/swap-budget cells and 112,032 repeated candidate scenarios; exact subset enumeration agrees with the reconstructed budget solver (maximum discrepancy zero). Anchor mean-invariance discrepancy at most 1.4211e-14 pp.
- 527 repeated test-pair appearances (210 distinct pairs from ten T1 modules). The primary pressure-only endpoint MAE is 1.062758 pp, the EL assignment MAE is 1.072905 pp, and 476/527 orderings are correct. The 51 incorrect orderings include 21 with positive absolute-loss overlap and 38 with positive squared-loss penalty.
- The nested reference-threshold envelope uses 4,743 repeated inner residuals and covers 515/527 observed outer pair means; 333 potential first views meet the conditional resolution criterion, with no observed ordering discrepancy. These counts are retrospective, not a calibrated future guarantee.
- Pruned hypothetical access budgets reproduce 659 (one view plus low-pressure reference), 926 (full pair), and 956 (conservative query all ambiguous). All ten displayed S4 secondary budget entries match, including margin-priority MAE 1.0749/1.0734 pp at 757/853 accesses. The 28.83% access-count reduction is not a measured economic or field acquisition saving.

The controlled archive passed all 34 internal manifest entries and Drive SHA-256 readback. No original images, private rosters, row-level outputs or identifiers are published here. Remaining gates include selected alternative S3 assignment methods, other S4 controls, S7/S9 model sensitivities, exact missing historical source packages and independent matched-state physical evidence. R244-P1 and R255 remain unchanged; R256 independent evidence remains HOLD. No new scientific result version is promoted.


## S7/S9 independent reconstruction — 8 December 2026

The adopted R244 text and exact members of the R238 and recovered S2–S4 archives were verified against their parent archives. This is a fresh reconstruction of the documented methods, not recovery of the missing original executable.

S9: 60 configurations, 12,140 calibrated prediction records, 162 primary fits, and 48 additional S7 Ridge fits. Ridge, centered-response RBF Kernel Ridge, and the fixed 256-tree forest used the documented hyperparameters, target-module exclusion, four electrical labels, and IDW/clipped-linear residual calibration. UCF uses the provider crack feature in these comparisons, not the full 44-image-descriptor representation. All 198 selected displayed checks matched R244, including 136 S9 checks, 27 main Table 5 entries, 16 S9 module-table entries and 19 S7 checks; repeated displays are counted separately. Independent kernel prediction discrepancy was at most 6.537e-13 pp, and 36,552 direct scoring checks across both sections differed by at most 1.488e-13 in the corresponding loss units.

ELPVPower IDW pressure-only versus pressure-plus-EL MAE (pp): Ridge 1.0628 versus 1.2815, Kernel Ridge 1.0553 versus 1.7666, Forest 1.0822 versus 1.1146. The forest module-omission influence range crosses zero. UCF primary and shifted pairings reproduce the context-dependent comparison, including unfavorable results.

S7: all four UCF historical strict-ordering count rows are reproduced. R244 does not uniquely enumerate the seven ELPVPower endpoint variants. All eight plausible variants and every seven-variant omission subset were evaluated without selecting a matching subset. Omitting either reference-only comparator reproduces the historical 17/0 MAE and 14/0 MSE common/separate counts out of 21; hence these aggregate counts do not identify the historical roster. Exact seven-variant identity remains HOLD. Across the expanded reconstruction, 6,136 candidate prediction records and 392 contrast intervals were checked using 1,568 explicit extremizing witnesses, with maximum discrepancy 2.274e-13. The pressure-minus-pressure-plus-EL common-assignment interval matches [-0.4458, 0.2492] pp at display precision.

Clean replay: 12/12 result files byte-identical. Controlled archive: 31/31 internal manifest entries and ZIP CRC passed; Drive readback SHA-256 matched. No source-level rows or private archive contents are published here. R244-P1 and R255 remain unchanged. The independent matched-state evidence gate R256 remains HOLD. Remaining historical gaps include alternative S3/S4 methods, exact original executable packages and the exact S7 seven-variant roster; these computations provide no independent physical validation or new field-benefit evidence.
