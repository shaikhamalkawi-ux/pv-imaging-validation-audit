# Swiss reference-record sensitivity (external-evidence gate)

Source: Quest et al., [Zenodo 14524159](https://doi.org/10.5281/zenodo.14524159), CC BY 4.0. Associated paper: Özkalay et al., [EES Solar (2025)](https://doi.org/10.1039/D4EL00040D).

Run `python public_replay.py /path/Shared_data_results.zip` with the original provider ZIP. Standard library only. The script verifies the source and workbook SHA-256 before computing exact rational comparisons. It prints aggregates only.

The PM worksheet contains 32 record columns. Twelve A/B records have nominal and measured electrical triplets; four additional F records have no nominal triplet. All 16 are compared to six C-block reference-labelled triplets. These are workbook record labels, not authenticated physical-module identities. Nominal labels: 3 I and 9 FF; all six reference-labelled choices agree for each of the 12 A/B records (1 I, 11 FF). Two A-block records change from I to FF relative to their nominal labels for every reference choice. Fifteen of 16 targets are stable across the six recorded references; one has both I and FF possible. All 15 two-record reference subsets preserve the two changes, including the componentwise geometric-mean sensitivity. No fitting or image decoding is performed.

**KEEP_LIMITED only.** The paper describes two stored reference modules; the workbook has six reference-labelled records. The Birg model label and Tiergarten sample allocations also differ between the paper and workbook. No physical mapping is inferred. The switches occur in the A block, and the paper lacks same-unit initial STC measurements. This does not establish physically matched longitudinal degradation, actual instrument uncertainty, causal fault identification, or EL utility. The adopted manuscript and applications remain unchanged; R256 matched-state external validation remains HOLD. No original measurements, images or internal record ledgers are redistributed.

See [primary research companion](../../r244/) and [conditional readout certificate](../../r253/).
