# Reproduction instructions

From this directory, with Python 3.13 (archived environment: 3.13.5):

```sh
python -m pip install -r requirements.txt
python tests/run_public_checks.py
```

The harness uses only generated examples and runs the 500 R257 cases, the R258 360-case rational suite and R259 16,940 Boolean brute-force checks. It copies code into a temporary directory, leaving the repository unmodified. Archived aggregate QA counts are NOT all re-executed by this harness; they document the controlled runs. Open `toolkit/full_path.html` locally for the synthetic/user-supplied graph calculator. Exact rational input accepts finite decimals or fractions (no scientific notation). At most 12 vertices and 40 distinct undirected edges.

## Controlled empirical replay (requires authorized input files)

The original scripts are retained byte-for-byte. The public release deliberately omits `inputs/` and source-derived `results/`. If authorized access is granted, place the exact R257 input CSVs in `parent_replay/inputs/`, the R258 input files (including parent readbacks) in `analysis/inputs/`, and run the following from this directory:

```sh
python parent_replay/run_endpoint_support.py
python analysis/run_r258.py
python analysis/verify_exact.py
python extension/run_r259.py --parent . --out extension/results
```

The R259 script depends on R258's `analysis/results/graph_checks.csv` and `summary.csv` and the frozen predictions/roster keys. The archived aggregate summaries are not substitutes for those inputs. The authors retain the original manifest and replay package, including source provenance and exact file hashes. Public source data must be acquired from the providers under their terms. Full raw-image-to-result regeneration is not claimed. No external download or model refit occurs in these scripts.

Optional browser parity check (local Chromium, synthetic inputs):

```sh
python -m pip install playwright
python -m playwright install chromium
python tests/test_browser.py
```

Set `CHROMIUM_BIN` to a locally installed executable if required. The test loads the self-contained HTML in a browser document without network access. The recorded test covers 121 synthetic graphs and 1,694 exact feasible-set comparisons, plus invalid-input handling and reset. This is not a test of the deployed web URL.
