# OptimalPV source-admission audit — external evidence gate (R256 not yet admitted)

Source: Lappalainen et al. (2026), *Photovoltaic module current–voltage curve data from OptimalPV project*, [DOI 10.5281/zenodo.20472706](https://doi.org/10.5281/zenodo.20472706), CC BY 4.0.

## Reproduce
Download the original Current-voltage curve data.zip from its provider. Required archive SHA-256: `4efc849fcdc3fc7073497cce39b3c8ce9941bd26547563d32fc50c0c7b03114a`. Use NumPy 2.3.5 and SciPy 1.17.0.

```bash
python audit_optimalpv.py '/path/Current-voltage curve data.zip' --out audit
python verify_optimalpv.py '/path/Current-voltage curve data.zip' audit
```

## Source structure observed
- 13 MAT files; 1,460 record appearances, 1,360 with finite equal-length multi-point arrays.
- The 1.47-ohm series contains 100 single voltage/current pairs, not the documented 4,000-point traces.
- 53 duplicate timestamp-key groups and 53 excess records. All repeated keys have identical canonical numeric arrays and recorded resistance, irradiance and backsheet temperature; no conflicting group was found.
- 1,407 unique nonconflicting keys (1,307 multi-point); only 148 multi-point records bracket zero on both axes. This is necessary support for bracket-based endpoints, not a claim that all 148 yield physically valid endpoints.
- 260 filename-date versus stored timestamp-date disagreements across three MAT files. Preserve both dates without silently correcting the source.
- For the named NAPS module, 548 unique multi-point baseline records with no added resistor, compared against 200, 99 and 100 records at 0.22, 0.47 and 0.69 ohms respectively. Zero exact matches in recorded irradiance AND backsheet temperature. The 1.47-ohm records are excluded from this comparison because they are single points. The stricter bracketed comparison also has zero matches.
- Independent verification: 1,460 record checks; 53 direct-array duplicate checks; 224,103 exact environment-pair checks across both declared gates; four generated outputs reproduced byte-identically.

**Disposition:** preserve source; HOLD external matched-state EL/IV validation. Do not infer fault causes, instrument uncertainty, physical serial identities, or causal resistance effects from these counts. The exact equality screen is not a universal requirement for environmental comparability; a documented correction or supported uncertainty-aware matching protocol could enable a different question. No such adjustment is assumed here. No EL data are present in this ZIP. No modeling or R256 empirical result is promoted. No raw third-party data or individual measurement ledger is republished.

See also [primary companion](../../r244/) and [conditional certificate](../../r253/).
