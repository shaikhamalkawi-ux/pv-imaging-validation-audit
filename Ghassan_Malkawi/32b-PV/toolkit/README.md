# PV-EL Inspection Toolkit

**Research article:** Electroluminescence for photovoltaic inspection: separating power estimation, observation assignment and module selection

Open **PV_EL_Inspection_Toolkit.html** directly in a recent desktop browser. It is a single self-contained English HTML file, including the example Excel workbook. No server, Python, internet, or external JavaScript is required for calculation. Use the current task's matching worksheet in `PV_EL_Example.xlsx`, retain headers, replace synthetic values, save, and import. CSV import/export is also available. Excel import uses native browser ZIP decompression; if unavailable, save the sheet as CSV. Formula cells and invalid or oversized inputs are rejected; paste values instead. The app accepts up to 5 MB input files. Save the HTML and workbook locally for offline use.

## Scope and contribution mapping

| Task | Paper/extension | Inputs and purpose |
|---|---|---|
| Paired loss | Eqs. (3)–(6), S3/S6 | Measured and predicted endpoints, sorted and assigned MAE/MSE and midpoint losses |
| Compare two models | S7, S14.4 | Own-endpoint and fixed-A assignment scores, common/separate binary assignment contrast extrema; weights normalized; repeated physical pairs share ID |
| View budget | S4/Table 4 | Equal-cost perfect ambiguity-resolution selection using weighted predicted half-widths; midpoint/strict bound |
| Inspection shortlist | Eq. (7), S13 | Signed deficit estimates and justified radii, minimax list and conditional regret, common-radius inversion; original R244 JS core byte-preserved |
| RA-1 | Independent extension | Exact fixed-incumbent Cartesian-box assignment regret and adverse witness via square maximum-weight matching |
| RA-2 | Independent extension | Optimal ideal zero/one/two perfect-scalar reveal bounds for two observations with reassignment |
| RA2-W1 | Independent extension | Graph-specific minimum weighted cover, offline zero certificate and simulated two-batch cost; infeasible cases rejected |

The independent extensions are explicitly separate from the adopted manuscript (R256-P18 / EP2). No prediction from images, uncertainty calibration, physical deployment approval, or empirical refitting is implemented. The archived Sandia and INFINITY aggregate readbacks are embedded from the public companion and shown separately from user calculations. Examples and UI test data are synthetic. Input data remain in the browser; external source links are optional.

## Verification

`node test_toolkit.js` checks the browser ports against direct finite arithmetic, vertices and exhaustive subsets (11,267 checks). `node test_inspection_core.js` checks the unchanged original core (5,910 minimax, 1,900 radius, 4 boundary tests). `python test_browser_final.py` loads the exact standalone HTML bytes and exercises seven calculations, seven actual XLSX worksheet imports, CSV round trips, generated downloads, invalid-input handling and mobile layout (39 checks). Browser sandbox prohibits file:// navigation, so exact HTML bytes were supplied directly with all network requests blocked. Generated Blob bytes were verified; OS-level saving/public GitHub Pages rendering not established by the local test. Numerical computations are floating-point; exact-decimal boundary decisions require independent exact verification.

## Build and files

`python build.py` embeds the frozen aggregate CSVs, the sample XLSX, the original inspection JS and the new app components into the standalone HTML. The workbook was prepared with artifact_tool (`make_excel.py`), no macros or formulas. The two scripts and source files are provided for reproducibility; no runtime setup is needed for the standalone HTML. The complete current paper's public source is available at [Ghassan_Malkawi/32b-PV](https://github.com/shaikhamalkawi-ux/pv-imaging-validation-audit/tree/main/Ghassan_Malkawi/32b-PV). Existing links and earlier apps are retained. No blanket reuse license or final authorship/DOI is implied.
