# PV-EL electrical information — R244 research companion

**Manuscript:** When does electroluminescence add electrical information? Separating power magnitude and observation assignment in photovoltaic modules.

**Latest paper-aligned public source and evidence:** [Ghassan_Malkawi / 32b-PV](../../Ghassan_Malkawi/32b-PV/) (P18-EP1 editorial baseline; original R244 calculator retained).

## Interactive applications

- [Electrical information calculator](https://shaikhamalkawi-ux.github.io/pv-imaging-validation-audit/) — paired loss, assignment sensitivity and tolerance planning. Preserved version v0.3, source commit [653dcd2dc862](https://github.com/shaikhamalkawi-ux/pv-imaging-validation-audit/commit/653dcd2dc862ecae838c69c7297d93b2e899e1e5).
- [Inspection-list precision planner](https://shaikhamalkawi-ux.github.io/pv-imaging-validation-audit/inspection/) — conditional minimax shortlist, adverse exchange, regret and required common error radius. Open `index.html` locally as well.

Both tools use synthetic or user-supplied inputs and run in the browser; they do not send inputs to a server.

Independent later research extension: [R253 electrical readout certificate](https://shaikhamalkawi-ux.github.io/pv-imaging-validation-audit/certificate/) ([source and tests](../r253/)). This is not a result incorporated into the adopted manuscript.

## Interface and reproducibility policy

HTML with client-side JavaScript is the primary public application interface. The published HTML tools run locally in the browser without a Python server, installation or account. Python is reserved for scientific data processing, empirical reproduction and verification. Keep mathematical tests and public-safe example inputs alongside the browser tools. Preserve the manuscript's public code and application links in subsequent editorial revisions, and verify deployment before release. Do not publish restricted data, private records, unpublished manuscripts or upstream material with unresolved rights.

## Try the inspection example

`example.csv` is a **synthetic** four-module example. Set K=2 and the tolerance to 0.5 W per slot. The minimax set is A, B. Its maximum regret is 1 W/slot and its separation margin is -2 W. The adverse exchange is B for C. The permitted tolerance is not met. The separate example button supplies disjoint intervals and zero regret.

## Verification

```bash
node test_inspection_core.js
```

The original R244 calculator core and its test file are retained byte-for-byte from the author-review package. The public page embeds the same calculation core with a new explanatory interface. Tests exercise the finite minimax problem and uniform-radius calculation; they are not empirical validation. Floating-point boundary and tie cases need separate review.

## Public materials and limits

| File | Role |
|---|---|
| `inspection_core.js` | R244 mathematical calculation |
| `test_inspection_core.js` | R244 independent enumeration and precision checks |
| `example.csv` | Synthetic example, not measured data |
| `index.html` | Self-contained interactive demonstration |

The original dataset sources are [Sandia PV-IV-EL](https://doi.org/10.11578/3818365), [ELPVPower](https://doi.org/10.26165/JUELICH-DATA/TVWUUP), the UCF workshop release v0.1.0 (as cited in the manuscript), and [DTU v1](https://doi.org/10.11583/DTU.29665346.v1). Obtain original data from their providers and comply with the applicable terms. No third-party images, raw traces, individual research records, private ledgers, unpublished manuscript PDF or restricted datasets are redistributed here.

This public companion is not the complete empirical reproduction archive. Historical raw-source replay gaps and publication-rights checks remain explicit in the manuscript. The research does not establish field-ready EL substitution, validated measurement-error bounds, physical causes, or operational savings. The supplied error radii are assumptions requiring independent justification. Later research extensions remain distinct from the adopted manuscript.

Public viewing of source code is authorized; no blanket reuse license, DOI, or author permission to redistribute upstream material is implied. See the repository's license and data-rights status.
