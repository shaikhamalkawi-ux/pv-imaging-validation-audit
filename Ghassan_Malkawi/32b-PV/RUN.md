# Running the public companion

Run from this directory. Python standard-library tests (no empirical inputs):

```sh
python current-paper/mathematics/proof_checks.py
python independent-extensions/ra2w1/verify_weighted.py
```

RA-1 and RA-2 source-only synthetic checks require the archived numpy/scipy versions listed in their requirements files (RA-2 uses numpy). Run `python independent-extensions/ra1/run_synthetic.py` and `python independent-extensions/ra2/run_synthetic.py` after installing dependencies. The optional weighted MILP check requires numpy and scipy, and rewrites its synthetic JSON in a local working copy. Original inspection JS tests: `node current-paper/inspection-replay/test_inspection_core.js`.

The archived current-paper readback and reconstruction scripts have their original CLI/path structure, dependencies and private-input expectations. They are supplied for inspection and controlled reproduction by authorized researchers, not a self-contained public empirical replay. In particular, R244 `run_all.py`/`verify_manifest.py` require the full controlled original manifest and inputs; P11 readback expects P7 and R244 extracted archives; P13 figure-building expects omitted individual trajectory and figure inputs. Public aggregate readbacks are provided independently. The complete private archive and earlier manifests are preserved elsewhere.

A copy of all source hashes for this public update appears in SHA256SUMS.txt. `python verify_public_manifest.py` checks the uploaded public payload, not the underlying measurements.
