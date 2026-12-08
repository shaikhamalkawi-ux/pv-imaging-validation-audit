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
