# Sandia historical raw-feature recovery — R256 evidence gate

This is a historical source-reproduction audit of the existing R244/R255 research lineage, not a new independent validation cohort, fitted model, or promoted R256 scientific result.

- Source: [Sandia PV-IV-EL](https://doi.org/10.11578/3818365). The frozen R53 extraction and R230 verified decoder were recovered from the retained historical package. No extractor change was made.
- The 922 historic image path/hash/size entries agree with the source split manifest. The frozen cohort function again returns 461 of 616 records, representing 337 distinct declared module IDs. The manifest comparison does not prove fresh decoding of all images.
- The 3 previously unsampled parts with the highest target count (0210, 0211 and 0212) were chosen before descriptor comparison. All 36 source members were hash-verified, decoded and replayed. Every one of the 132 descriptors per image exactly matched the retained value: 4,752 checked coordinates, maximum absolute difference 0.
- Previous R230 verified 26 different historical feature vectors. Cumulative distinct verified images: 62/922 (29 complete paired feature rows). The new parts are a concentrated source subset, not an independent or representative sample.
- Full raw-to-feature replay remains HOLD (860 images not yet reverified). A complete run needs 174 of the 213 preserved archive parts. No model was refitted or result changed.

The exact replay code, historical input pointers, verification ledgers, and manifests are retained in the author-controlled Google Drive research archive. The public repository contains aggregate findings only; source-derived individual records, image paths, hashes and feature arrays are not redistributed. Contact the authors for permitted controlled reproducibility access. The adopted manuscript's scientific claims are unchanged. INFINITY database recovery and independent matched-state validation remain open.

The current [HTML research suite](../../web-suite/) remains distinct from the empirical research gate. All public application examples are synthetic.

## Resumable replay extension — 7 December 2026

Six additional source parts were actually downloaded, hash-verified and decoded using the unchanged historical extractor/decoder. All 49 previously unverified target images matched the retained 132-dimensional vectors exactly (6,468 coordinates; maximum absolute difference 0). Cumulative distinct coverage is **111/922 images, 52/461 paired feature rows**. The remaining 811 images occupy 161 target-containing parts. The first five new parts and the sixth resumable checkpoint are separately documented in the controlled archive. Local runner tests verified successful restart without repeating the completed part, and rejected three semantic tamper fixtures (wrong source hash, missing target and excessive descriptor error) even with regenerated manifests. A resumable Colab notebook and verified seed/checkpoint are saved in the author-controlled project folder. Live Colab execution of this continuation is not yet verified. Full historical feature parity remains HOLD until every target has passed; no model refit, new cohort, empirical EL information-gain or field readiness claim. Public source-derived individual records and descriptor vectors remain withheld. R244-P1 and R255 are unchanged.
