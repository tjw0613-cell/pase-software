# PASE

PASE estimates molecular associations within individual patients and summarizes them across a single-cell cohort.

Read the [online documentation](https://pase-software.readthedocs.io/en/latest/)
for installation, the API and the statistical meaning of each parameter.

## Installation

Use Python 3.10 or later in a fresh environment. Install the published release
from [PyPI](https://pypi.org/project/pase-framework/1.2.1/).

Windows PowerShell:

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install pase-framework==1.2.1
```

macOS or Linux:

```bash
python3 -m venv .venv
.venv/bin/python -m pip install pase-framework==1.2.1
```

These commands run Python directly from the new environment.

The distribution is named **pase-framework**, but the Python import is `pase`.
The unrelated audio package named `pase` on PyPI uses the same import name;
do not install both in one environment. The
[v1.2.1 release](https://github.com/tjw0613-cell/pase-software/releases/tag/v1.2.1)
is also available on GitHub. For development, clone this repository and use
`python -m pip install -e ".[test]"`.

## Quick example

Save this as `quickstart.py`:

```python
import pase
adata = pase.datasets.load_gse234933_demo()
res = pase.associate(
    adata, anchor="LILRB4", target=["MMP14", "MMP9", "SPP1", "APOE"],
    patient_key="donor", covariates=["log_depth"], cell_mask="myeloid",
    aggregate="equal", min_cells=30,
)
print(res.summary().to_string(index=False))
print(res.patients[["patient_id", "n_cells", "r", "eligible", "reason"]])
ax = res.plot_forest()
ax.figure.savefig("association.pdf", bbox_inches="tight")
```

Run it with `.\.venv\Scripts\python.exe quickstart.py` on Windows or
`.venv/bin/python quickstart.py` on macOS/Linux. It prints the cohort summary
and patient table and saves a forest plot as `association.pdf`.

The example uses four genes from the bundled GSE234933 teaching dataset.
The [tutorial notebook](https://github.com/tjw0613-cell/pase-software/blob/v1.2.1/examples/gse234933_quickstart.ipynb)
uses the manuscript's 15-gene score on the same subset. For the complete
cohort analyses, use the [RNA workflow](https://github.com/tjw0613-cell/pase-reproducibility/tree/workflow-v3.0.1/workflows/rna).
See the [quick-start guide](https://pase-software.readthedocs.io/en/latest/quickstart.html)
for notebook installation and execution.

## Input format

Supply an AnnData object with cells in rows and unique gene names in
`adata.var_names`. `adata.X`, or the requested `layer`, must already contain
transformed expression. For count data, the tutorial uses
`log1p(10000 * count / total_counts)` with totals calculated **before** selecting
genes. `associate` does not normalize raw counts.

| Input | Meaning |
|---|---|
| `adata.obs["donor"]` | Independent patient ID, with no missing values. Repeated samples from one patient must share an ID. |
| `adata.obs["log_depth"]` | Numeric covariate; the tutorial uses `log1p(total_counts)` from the full matrix. |
| `adata.obs["myeloid"]` | Boolean cell-selection column. Patients with no selected cells remain in the output. |
| `anchor` | One gene name. |
| `target` | One gene name, or a list whose within-patient gene z scores are averaged. |
| `standardize_before_mask` | `True` uses all input cells with complete expression in each patient as the standardization reference. `False` uses the mask-selected cells. |

For the gated manuscript analysis, supply the ungated myeloid population as
the input and pass the detection gate as `cell_mask`. Since version 1.2.0 the
module score uses the same reference population in the ungated and gated fits
by default. Set `standardize_before_mask=False` to recover the masked-score
behavior of PASE 1.1.x. This option changes only the scaling of masked gene
lists. See [score construction](https://pase-software.readthedocs.io/en/latest/inputs.html#scores-covariates-and-missing-values).

Covariates enter a separate least-squares model for each patient, with an
intercept. Encode categorical covariates as numeric dummy variables; integer
labels such as 0, 1 and 2 are otherwise treated as a numeric covariate.
Patients absent from the object can be retained using `patient_ids`.
See [the input guide](https://pase-software.readthedocs.io/en/latest/inputs.html)
for missing values and eligibility rules.

## Outputs and choice of summary

`res.patients` reports every patient, cell counts, observed correlation,
eligibility, exclusion reasons and, where applicable, weights or shrunken effects.
`res.summary()` returns one row with the selected method, target, estimate,
interval, P value and status. `res.metadata` records the analysis settings and
warnings. `res.plot_forest()` returns a Matplotlib Axes.

| `aggregate` | What it reports |
|---|---|
| `"equal"` | Arithmetic mean of eligible patients' observed correlations, with a t interval. Each eligible patient has equal weight. |
| `"re_hksj"` | REML random-effects mean on the Fisher-z scale, back-transformed for display, with a classical HKSJ interval. It has a different target from the arithmetic mean. |
| `"eb"` | Individual patient effects shrunk toward the fitted Fisher-z population mean. Conditional intervals exclude uncertainty in fitted population parameters; no cohort P value is returned. |

REML means restricted maximum likelihood; HKSJ is the
Hartung–Knapp–Sidik–Jonkman interval adjustment; EB means empirical Bayes.
See [the output guide](https://pase-software.readthedocs.io/en/latest/outputs.html)
for field definitions and warning codes.

`min_cells=30` is adjustable. Version 1.1.0 changes the default
`min_patients` from 2 to **6**. Below the selected method's eligible-patient
threshold, PASE returns observed patient correlations, descriptive summaries
and exclusion reasons, but withholds inferential estimates, intervals and
P values. An explicit lower threshold is allowed and recorded as an override.

Reported cohort inference receives a small-cohort warning below 20 eligible patients
and a precision warning when the full correlation-scale interval is wider
than `max_ci_width=0.2`. Warnings retain the interval. The patient boundaries
are result-informed reporting choices, and 0.2 is a configurable practical
tolerance; none guarantees calibrated coverage. See the
[reporting policy and its evidence](https://pase-software.readthedocs.io/en/latest/reporting-policy.html).

**Assess heterogeneity before interpreting an interval.** Version 1.2.1 adds
`sd_r`, the sample SD of eligible raw patient correlations. Fisher-based
summaries also give `i2` (percent) and `q_pvalue` (Cochran's Q test)
alongside `tau2`. The new `heterogeneity_not_assessed` warning accompanies
every reported cohort interval and individual EB result. PASE leaves the
qualitative categories in Box 1 to the analyst. For example, with eight
contributors and opposing patient effects, PASE can return a t interval
with warnings even when Box 1 recommends descriptive summaries alone.
Inspect the patient plot, direction counts and prior evidence for subgroups.
Low observed dispersion can occur by chance.

For the equal-patient mean, an externally specified `planning_sd` enables a
model-based minimum detectable effect (MDE). Record its origin with
`planning_sd_source`; set `minimum_relevant_effect` to compare the MDE with a
scientifically meaningful effect. This is a planning calculation, not achieved
power, and is not provided for Fisher or EB targets.

## Reproduce the manuscript

Use the software and the workflow that correspond to the analysis.

| Task | Version and inputs |
|---|---|
| Verify the RNA results | The [original workflow](https://github.com/tjw0613-cell/pase-reproducibility/tree/workflow-v3.0.1) pins [PASE 1.2.0](https://pypi.org/project/pase-framework/1.2.0/). Follow the [GEO and cache instructions](https://github.com/tjw0613-cell/pase-reproducibility/tree/workflow-v3.0.1/workflows/h) before running the [API example](https://github.com/tjw0613-cell/pase-reproducibility/blob/workflow-v3.0.1/workflows/h/public_api_example.py). |
| Inspect the reporting update | [PASE 1.2.1](https://pypi.org/project/pase-framework/1.2.1/) adds diagnostics and a reminder to assess heterogeneity. Keep this check in a separate environment. The estimators and interval calculations are unchanged. |
| Check the original simulations | [Protocol 2.0.0](https://doi.org/10.5281/zenodo.24010816) defines the design. [Results v2](https://doi.org/10.5281/zenodo.24015713) includes the historical 1.1.0 distribution, the count and RNA archives, and balanced benchmarks. |
| Reproduce comparison and validation tables | [Protocol 3.0](https://doi.org/10.5281/zenodo.24979657) and [results v3](https://doi.org/10.5281/zenodo.25390936) cover 344,000 comparison cohorts and 504,000 independent validation cohorts. Data File 4 records the designs and runs. |
| Check the post hoc heterogeneity analysis | Use [workflow-v3.0.2](https://github.com/tjw0613-cell/pase-reproducibility/tree/workflow-v3.0.2) with Data File 31 from the revised submission. This check reconstructs Table S3J from archived summaries. It reuses a different set of 504,000 original cohorts. |

The v3 results deposit includes Data Files 1–30. Data Files 1 and 2 contain the detection-matched gene analysis and the unequal-yield benchmark, respectively. The submitted Data File 3 groups tumour stages for 16 patients. The v3 deposit retains the original categories. Use the checksums for the edition in hand. Data File 31 is supplied separately from that deposit.

See the [reproduction guide](docs/reproducibility.md) and [Heterogeneity and Box 1](docs/reporting-policy.md#heterogeneity-and-box-1). The packaged README on PyPI predates this documentation revision.

## Citation

For this code, cite the authors, PASE software version **1.2.1**, and its
[release URL](https://github.com/tjw0613-cell/pase-software/releases/tag/v1.2.1).
Machine-readable author information is in
[CITATION.cff](https://github.com/tjw0613-cell/pase-software/blob/v1.2.1/CITATION.cff).

Code is distributed under the MIT License. The real-data example retains its
source attribution and third-party terms; see
[THIRD_PARTY_DATA.md](https://github.com/tjw0613-cell/pase-software/blob/v1.2.1/THIRD_PARTY_DATA.md).
Report software problems through [GitHub Issues](https://github.com/tjw0613-cell/pase-software/issues).

