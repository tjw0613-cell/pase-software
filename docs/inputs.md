# Preparing an AnnData object

## Expression and library size

`adata.X` (or `adata.layers[layer]`) contains transformed expression, with cells
as rows and genes as columns. Gene names must be unique. PASE extracts the
requested genes and densifies only that submatrix if the input is sparse.
It does not normalize, select variable genes, or modify the input.

For count data, calculate library sizes from all measured genes, then apply
CP10K and log1p. Do this before restricting the object to the anchor and targets:

```python
import numpy as np
from scipy import sparse

counts = adata.layers["counts"].astype(float).copy()
totals = np.asarray(counts.sum(axis=1)).ravel()
if np.any(totals <= 0):
    raise ValueError("Handle zero-library cells before normalization.")
if sparse.issparse(counts):
    transformed = counts.multiply((10000 / totals)[:, None]).tocsr()
    transformed.data = np.log1p(transformed.data)
else:
    transformed = np.log1p(counts * (10000 / totals)[:, None])
adata.layers["log1p_cp10k"] = transformed
adata.obs["log_depth"] = np.log1p(totals)
```

Use `layer="log1p_cp10k"` in the analysis. If a shared sample or library has
other normalization requirements, choose and document preprocessing before
calling PASE.

## Patients and cells

`patient_key` identifies the independent patient, not a specimen, sequencing
lane or individual cell. Resolve repeated specimens in the study design and
retain one inference unit per independent patient. Missing IDs are an error.

`cell_mask` is either a boolean `obs` column or a boolean vector in the same
order as the cells. Strings such as `"False"`, numeric 0/1 values and missing
mask values are rejected. All observed patient IDs remain in the output even
when none of their cells satisfy the mask. Use `patient_ids` to retain patients
whose cells were removed before calling PASE.

## Scores, covariates and missing values

A string target selects one transformed gene. A list creates a score by
standardizing each component within the patient using its sample standard
deviation (`ddof=1`) and averaging the z scores. A measured gene that is
constant in the standardization population contributes zero. Missing genes
raise an error.

By default, `standardize_before_mask=True` uses all cells in each patient's
input with finite anchor and target expression to calculate means and standard
deviations. The mask then defines which cells enter the association fit. Use
this order to compare the ungated and gated associations on the same score.
For example, provide an AnnData object already restricted to quality-filtered
myeloid cells, and pass the outcome-detection gate as `cell_mask`. Include
absent patients with `patient_ids` when you prefilter the reference population.

Set `standardize_before_mask=False` to compute the score only from the
mask-selected finite-expression cells, as in PASE 1.1.x. This is useful when
the mask defines the population in which you want to standardize. The two
settings agree for ungated fits and for single-gene string targets.

In both orders, covariate complete-case filtering follows standardization.
PASE residualizes the anchor and score on the same numeric covariates and
intercept within each patient, then correlates the residuals and applies the
eligibility rules. The caller supplies any outcome-detection gate. PASE accepts
numeric covariates, including explicit dummy variables.
For a categorical covariate, create numeric dummy variables with a reference
category. Passing integer labels such as 0, 1 and 2 instead fits a numeric trend.
Within each patient's complete cases, nuisance columns are centered and scaled
for numerical stability. Constant nuisance columns are omitted; the intercept
is retained. Rank-deficient designs use their numerical rank. Nonfinite values are counted
in the patient output instead of being silently replaced with zero.

## Eligibility

The selected method requires at least `min_cells` complete cells and at least
three residual degrees of freedom. Constant residual vectors are not estimable.
Fisher methods additionally require `abs(r) < 1` and `n - k - 3 > 0`.
Here `k` is the nuisance design rank minus one (the intercept).

Equal and Fisher summaries can therefore have different eligible patients.
Inspect `equal_eligible`, `fisher_eligible` and both exclusion-reason columns
before comparing summaries. Small-cell patients are not automatically rescued
by weighting; the caller must lower `min_cells` explicitly and justify doing so.

