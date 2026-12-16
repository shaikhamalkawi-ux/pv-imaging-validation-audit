# Ghassan Malkawi | 32b PV — research companion

**Electroluminescence for photovoltaic inspection: separating power estimation, observation assignment and module selection**

Original public paper companion: scientific baseline **R256-P18**, editorial baseline **P18-EP1 (File 5)**. This is a public code and aggregate-evidence update, 13 December 2026, not a publication of the author-review manuscript or an accepted article. Project identifier in this URL: `Ghassan_Malkawi`. The final coauthor list, citation metadata, formal software license and journal submission remain author-controlled.

## Current paper: three linked contributions

1. **Matched electrical-reference and physical-unit evaluation:** compare EL with nonimage information on the same admissible support; historical reconstruction code is in [historical recovery](current-paper/historical-recovery/). Four primary module datasets and three distinct laboratory diagnostics are not pooled.
2. **Loss-specific assignment:** for the two permutations of the same predicted endpoints, excess MAE equals the intersection length of the measured/predicted ranges, and excess MSE equals the product of their widths. [Exact rational checks](current-paper/mathematics/proof_checks.py), [archived check counts](current-paper/mathematics/proof_checks.json), [paired-laboratory code](current-paper/laboratory/), and [aggregate readbacks](current-paper/readback/aggregate/) preserve the distinction between own endpoints and fixed nonimage endpoints. These are specialized uses of established ordered matching, not a new general theory.
3. **Conditional inspection choice:** exact fixed-cardinality box-regret calculation and common-radius inversion, with a stress test of invalid empirical intervals. [Inspection replay code](current-paper/inspection-replay/), [failure-case reconstruction](current-paper/figure-audit/audit/reconstruct_failure.py), and [42 aggregate readback checks](current-paper/figure-audit/audit/inputs/sandia_failure_readback_checks.csv). No field-ready certification is established.

### Selected locked evidence (not new experiments)

| Source / scope | Existing contrast | Important qualification |
|---|---|---|
| ELPVPower | 51 wrong orders / 527 dependent appearances; 21 positive MAE and 38 positive MSE penalties | Repeated rosters, not independent devices |
| DTU | 1.5272 to 0.8566 pp MAE, 22 modules | Concentrated in interconnect damage |
| INFINITY | 3.235844 to 1.814611 pp unordered MAE; 3.251770 to 1.888397 pp own assigned MAE | 27 dependent pairs in 11 equally weighted groups; fixed-N MAE regret increases and MSE regret falls |
| Sandia make-group holdout | 2.827 to 1.454 W/slot regret; 4.806 to 8.945 W deficit MAE | Anonymized source make, 238 modules / 52 slots; module holdout worsens both |
| Sandia stopping failure | bound 0, actual 3.006 W/slot; 18/23 covered, 0/5 correct selected | Conditional interval premise failed |

The evidence tables are frozen aggregate readbacks from the archived source, not fresh physical validation. Full scientific reproduction requires controlled input records.

## Independent mathematical extensions — NOT part of the paper

- [RA-1: coupled-box assignment regret](independent-extensions/ra1/) — fixed assignment, MAE/MSE, exact adverse witness, scoped zero-regret and pair-radius analysis.
- [RA-2: ideal perfect-scalar query certificates](independent-extensions/ra2/) — two-observation tolerance and arbitrary-n fixed-incumbent zero verification.
- [RA2-W1: weighted verification](independent-extensions/ra2w1/) — exact graph-specific dynamic program and two-stage weighted verification bound; 2,051 feasible loss cases matched offline optimum, 749 correctly infeasible; optional 48 larger MILP objective comparisons. Not a new general competitive algorithm; priority and physical validation remain HOLD.

## Run the public tools

- [Paired electrical-information calculator](https://shaikhamalkawi-ux.github.io/pv-imaging-validation-audit/)
- [Inspection-list planner](https://shaikhamalkawi-ux.github.io/pv-imaging-validation-audit/inspection/)
- [Separate R253 certificate](https://shaikhamalkawi-ux.github.io/pv-imaging-validation-audit/certificate/)
- [Standalone HTML source suite](../../research/web-suite/) and [original R244 companion](../../research/r244/).

The tools accept user-supplied or synthetic inputs; they are not image-to-power predictors or physical inspection authorization.

## Reproduce and reuse

See [RUN.md](RUN.md), [DATA_AND_SCOPE.md](DATA_AND_SCOPE.md), [source provenance](SOURCE_PROVENANCE.json), and [SHA256SUMS.txt](SHA256SUMS.txt). The source-only empirical scripts retain their original private-input requirements; do not interpret a missing controlled archive as a successful public end-to-end replay. No raw imagery, raw IV curves, private individual ledgers, unrestricted unpublished manuscripts, private author records, or blanket reuse licenses are published in this update. All underlying source licenses and attribution requirements remain.

## R257–R259: versioned extension companion

The [public R257–R259 research companion](r257-r259/) contains original analysis source, selected aggregate outputs, synthetic verification, a source/rights register, and a small-graph full-path realizability calculator. The empirical inputs remain author-controlled; no full public empirical reproduction is asserted. See the [run instructions](r257-r259/RUN.md) and [data and scope register](r257-r259/DATA_AND_SCOPE.md).
