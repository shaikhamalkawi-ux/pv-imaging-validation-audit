# SIM1B — conditional photovoltaic circuit and single-diode simulation

This is a synthetic physics illustration for project 32b PV, not an independent physical cohort or a promoted R256 scientific version. The adopted R244-P1 manuscript and R255 scientific results remain unchanged.

## Reproduce
Use a compatible Python 3.13 Linux environment; `pvlib==0.15.0` and `PV-Circuit-Model==0.6.0`, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, Matplotlib 3.10.8, Shapely 2.1.2, mpmath 1.3.0. Obtain packages from their upstream providers and comply with their license terms. The local run used the verified original wheels (SHA-256 pvlib `d40aed5188b75e2ac21299af506a91ea1fac013d837caa73e20e27dd49239c5a`, circuit `5ca23ea18ea96593f73975a2786dadf54566f59bb42ccda6a14011c1b2c46de4`). No upstream executable/wheel or empirical data are redistributed here.

```sh
python simulation.py results_sdm --pvlib
python circuit_stage_fixed.py results_circuit
```
`verify_sim1b.py` is the actual return auditor and requires the original, author-controlled SIM1B Colab ZIPs and two circuit runs. `QA_FINAL.json` records executed checks. The original Colab failure was an overstrict assertion about `draw_cells`' optional `EL_Vint` field, not a failed physical voltage calculation. The corrected script preserves all prospective scenario inputs, treats optional missing values as missing, verifies object identity and correspondence, and checks unaffected cell parameters. The local wheel runtime did not use optional BSON serialization.

## Executed findings
- Three predeclared SDM baselines (one synthetic set, two CEC parameter records), four mechanisms at four matched fractional power-loss targets: 48 perturbations and 72 pair comparisons. Sixty pairs have different unique dominant electrical contribution labels despite equal modeled Pmax. Each baseline contributes 20/24. The earlier synthetic-only 16 cases are included, not extra independent observations.
- Independent 50-digit same-equation computation: 306 endpoint checks; 204 log-contribution checks; 25,551 IV points. Maximum relative endpoint discrepancy 9.1331e-15. The same-equation pvlib crosscheck is a numerical implementation check, not model-form validation.
- Separate 144-half-cell circuit experiment: 4 conditions, 8 dark injection maps (1.4 A and 10 A), 1,152 cell map rows and 2,304 direct V/I correspondence checks. Two runs returned identical daylight and dark-map numeric outputs.
- Lowering the light-current parameter JL of one cell by 20% gives a 4.5055687% modeled daylight power decline but identical dark internal V/I and terminal voltage at the two tested injection currents. This is a consequence within the chosen illumination-dependent circuit model; it is not evidence of identical real EL images or a universal dark-inspection limit. No optional EL_Vint values were returned. Internal voltage maps are not calibrated optical intensity or experimental images. Rs and J01 perturbations are illustrative, not physical fault-cause labels.

Sources: [pvlib SDM](https://pvlib-python.readthedocs.io/en/stable/user_guide/modeling_topics/singlediode.html), [pvlib 0.15.0](https://pypi.org/project/pvlib/0.15.0/), [PV Circuit Model 0.6.0](https://pypi.org/project/PV-Circuit-Model/0.6.0/), [device documentation](https://griddler-j.github.io/PV_circuit_model/api/device/). CEC records are model parameters, not measured reference/current data. No empirical EL transfer, calibrated uncertainty, field safety, or new operational claim. Public viewing does not grant a blanket license. The [HTML research suite](../../web-suite/) remains unchanged.
