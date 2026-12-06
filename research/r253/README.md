# Conditional electrical readout certificate (R253 research extension)

**[Open the HTML application](https://shaikhamalkawi-ux.github.io/pv-imaging-validation-audit/certificate/)**

This independent educational companion implements the exact conditional singleton test for a Cartesian error box around signed log-readouts `q=(i,v,T)`, where each coordinate is 100 ln(reference/current). The derived fill-factor contribution is `f=T-i-v`. Class 0 permits T=0; positive classes require strictly positive total and unique largest signed contribution. For a row h of the class inequalities, the minimum over the box is hq minus the sum of |h_j| epsilon_j. A positive class is certified only when every minimum is strictly positive. The no-net-decline class permits equality.

The example bounds are synthetic and independently supplied. The page does not estimate calibrated instrument uncertainty, establish physical fault causes, or validate EL substitution. R253 is a research extension separate from the adopted R244 manuscript. All calculations run locally as exact bounded-decimal BigInt arithmetic; conversion of physical readouts into log units and the error bounds must account for measurement and rounding uncertainty outside the tool.

## Reproduce the application arithmetic

```sh
node test_certificate_core.js
```

The retained software fixture verifies 9,261 Cartesian boxes using 74,088 corner label evaluations and six decimal/boundary regressions. These are computational tests, not additional measurements. Open `index.html` locally if desired. No research data are redistributed. Python remains reserved for scientific replay and analysis; HTML is the public interface.

Other applications: [paired loss](https://shaikhamalkawi-ux.github.io/pv-imaging-validation-audit/) and [inspection planning](https://shaikhamalkawi-ux.github.io/pv-imaging-validation-audit/inspection/). See the repository's data and license conditions; public readability is not a blanket reuse license.
