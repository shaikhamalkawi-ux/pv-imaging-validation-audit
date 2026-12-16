# Ghassan Malkawi | Endpoint-support and full-path realizability

Public-readable companion to **Electroluminescence for photovoltaic inspection: separating power estimation, observation assignment and module selection**. Scientific baseline R259; extends the earlier R256 public companion. No new model fits, physical measurements, or independent field validation. Project-original code and selected configuration-level aggregates only. This is not the manuscript or a release of the controlled empirical archive.

## Files and scope
- `parent_replay/run_endpoint_support.py`: R257 crossed loss and endpoint-support envelope (unchanged archived source).
- `analysis/run_r258.py`, `analysis/verify_exact.py`: R258 observation-generated support, graph tests and synthetic exact validation (unchanged archived source).
- `extension/run_r259.py`: R259 full-path feasibility with exact rational propagation (unchanged archived source).
- `aggregate/`: archived configuration-level summaries and QA counts, not individual records. R259 roster summaries exclude exact rational endpoints and isolated-point values; measures are floating-point reporting values only.
- `tests/run_public_checks.py`: self-contained synthetic replay harness; it runs the inherited synthetic suites in an isolated temporary directory without the empirical inputs. `tests/public_check_log.txt` records the executed checks. See `RUN.md`.
- `toolkit/full_path.html`: separate browser-local exact-rational educational calculator on small user-supplied graphs. It uses a deliberately simpler full affine-label crossing enumeration, not a claim of the efficiency of the archived propagation algorithm. No upload or external script.

## Interpretation
The R257 and R258 loss envelopes are analytic piecewise-affine extrema evaluated in floating point. R259 feasibility uses exact rational arithmetic on serialized decimals. Two rules realizable separately at a common blend do not necessarily share one assignment; a tied score requires both global orientations for a fair marginal on every nondegenerate tied edge. Own prediction losses remain distinct from crossed pair losses. A conditional graph result is not physical validation, measurement uncertainty, or inspection authorization. Source-specific units and physical-group dependence remain as in the paper.

## Access and rights
See `DATA_AND_SCOPE.md`. No raw data, individual forecasts, measured rows, source-derived witnesses, images, model fit ledgers, or unpublished manuscript are included. The full original archive remains author-controlled and is required for empirical replay. Public readability does not establish an open-source license; follow the repository's author-controlled LICENSE_STATUS.md. Cite exact commit and original source providers. No repository DOI is asserted. All scientific and author/journal approval gates are unchanged.
