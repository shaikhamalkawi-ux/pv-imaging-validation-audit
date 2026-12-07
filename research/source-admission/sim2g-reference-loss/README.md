# 32b PV — SIM2-G: sharp reference-relative power-loss interval on an electrical-parameter orbit

**PASS_CONDITIONAL_ORBIT_ONLY — author-review research-gate extension.** R244-P1 remains the adopted manuscript, R255 remains the latest completed scientific baseline, and R256 is not promoted. No empirical validation, optical calibration, MATLAB/Simscape execution, or instrument uncertainty claim. See `PROTOCOL.md`, `MATHEMATICAL_NOTE.md`, and `LITERATURE_REVIEW.md`.

## Results
The 54 existing SIM2-F constructed aliases are extended to continuous parameter orbits. Under a fixed CEC record and known temperature, exact effective parameter values imply the feasible irradiance interval derived in the note, conditional on allowing both photocurrent and shunt-resistance reduction multipliers in (0,1]. The healthy maximum power is strictly increasing; the loss interval is attained at its endpoints. Its midpoint minimizes worst absolute error; half-width is the sharp conditional minimax error in percentage points. An independent constraint on effective irradiance intersects the orbit. Invariance also persists for a sequence of electrical measurements under a common unknown irradiation scale and fixed multipliers, even if irradiance ratios are known. A known absolute anchor fixes that specific scaling freedom, not all inverse-model ambiguity.

| Model | Full orbit minimax error (min / median / max pp) | Half-width irradiance information (median pp) | Quarter-width information (median pp) |
|---|---:|---:|---:|
| CS5P-220M | 2.367277 / 4.892709 / 10.103298 | 2.440994 | 1.219829 |
| CS6P-220M | 2.379004 / 4.902233 / 10.105378 | 2.445770 | 1.222219 |

For CS5P, G in [800,1000] W/m2, T=25 C, common Pmax about 176.41056 W, the feasible loss interval is [0.65401377,19.79915187]% and minimax error 9.57256905 pp. The nested centered intervals [850,950], [875,925] and {900} give errors 4.73977891, 2.36414519 and 0 pp, respectively. These are stipulated information sets, not instrument specifications. The observed Pmax itself is fixed; the R244 target 100 Pmp/Pnom with fixed Pnom is also fixed. The new loss estimand is distinct.

## Reproduction
Requires the exact SIM2-F parent ZIP (SHA-256 `45e1bd8b2af7f2e5245a26675331e6ad7b324e1b91c27f378f01581aa1ecf9cb`) from the project-controlled archive: https://drive.google.com/file/d/1Mzqca9yjcNBLSK8XqQhu0baNdLWI6N2N/view . No wheel or empirical records are redistributed in this release. The parent archive supplies the verified original pvlib 0.15.0 wheel and parameter register. Dependencies used: Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0, and compatible pvlib runtime dependencies. Use:

```
bash reproduce.sh /path/to/SIM2F.zip /path/to/new_output
```

The output directory must not exist. `run.py` validates parent bytes, ZIP CRC, 16 manifest entries and wheel hash, then runs terminal-coordinate root solving and bounded power maximization versus pvlib Lambert-W. `verify.py` independently reconstructs the loss values in diode coordinates using 50-digit arithmetic and bisection. QA: 54 parent pairs, 594 orbit points, 216 intervals, 2052 rational invariant checks, 324 rational repeated-measurement invariant checks, 540 monotonic adjacent checks, 864 independently checked interval quantities. Maximum independent loss/interval discrepancy 3.9463e-13 pp; max relative pvlib endpoint discrepancy 2.5213e-14. All five numerical/QA outputs are byte-identical on separate replay. The exact interval is established by the analytic argument, not the sampled grid or floating-point tolerance.

## Disposition
Keep this as a targeted model-specific illustration and theoretical synthesis. Literature review is targeted, not exhaustive; no priority claim. Full article integration is not recommended before reconciling the different estimand and completing the empirical evidence gate. No existing result or application altered. Maintain R253–R255 and the irreplaceable parent archives; do not delete older evidence on the basis of this gate package. The public repository contains original code, mathematical note and aggregate results only; it is not the complete controlled evidence archive or a software reuse license.
