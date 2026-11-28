# PV-EL Electrical Information Calculator v0.3

**Live calculator:** https://shaikhamalkawi-ux.github.io/pv-imaging-validation-audit/

This standalone research companion implements exact bounded decimal calculations for paired photovoltaic electrical measurements, fixed-endpoint assignment regret under MAE and MSE, assignment-tolerance bounds, and common versus separate assignment sensitivity for two models. It is not an image-to-power predictor or a validated field-inspection or safety tool.

## Run or verify

Open `index.html` in a modern browser with BigInt support. No server-side calculations, external JavaScript dependencies, or accounts are needed. The examples and sample CSV are synthetic. The page processes entered values and CSV files locally. An exported JSON report includes the submitted data; keep it private as appropriate.

Run `node test_exact_batch.js` in this directory to verify the embedded core against `exact_batch.js` and direct loss enumeration. The tests cover exact pair losses, tolerance boundaries, grouped assignment extrema, near ties, malformed CSV and consistency of repeated declared physical-pair keys. No research dataset is required for these tests.

Use a consistent power scale. Inputs are nonnegative plain decimals of magnitude at most 1,000,000,000, with up to 12 fractional digits, and positive row weights. CSV header: `pair_id,y1,y2,a1,a2,b1,b2,weight` (`weight` is optional and defaults to 1). Repeated pair identifiers must have identical measured values in the same order. This is a declared-key consistency check, not authentication of physical identity. Weights are normalized over rows. The input limit is 50,000 prediction rows and 10 MB of imported CSV bytes. The finite-data extrema concern fixed endpoints, not sensor uncertainty, population generalization, or the ability of a further image to resolve state.

## Version and scope

The public website was deployed from commit `a77eea15613d5b6862aac772a63b810aa83bad51` (GitHub Actions run `46196592439`). The exact deployed `index.html` SHA-256 is `8a0f10ecab405fa383bac4a345d0852269273c898ccb70c9b2705340519a4331`. This source snapshot contains the same HTML, arithmetic core and original verification tests. The scientific replay archive, third-party data and study-specific ledgers are not included. No software DOI or open-source redistribution license is asserted here; publication of this source for inspection does not confer rights to the original datasets.
