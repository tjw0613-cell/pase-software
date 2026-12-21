# Software tests and manuscript reproduction

This repository supplies the software API, tests and a teaching dataset.
The separate [pase-reproducibility repository](https://github.com/tjw0613-cell/pase-reproducibility/tree/workflow-v3.0.1) supplies manuscript figure
scripts and the inputs used by those scripts.

## Find the right materials

| Material | Where to find it | What it covers |
|---|---|---|
| PASE 1.2.1 reporting update | [GitHub release](https://github.com/tjw0613-cell/pase-software/releases/tag/v1.2.1) and [PyPI](https://pypi.org/project/pase-framework/1.2.1/) | Adds the sample SD, Fisher diagnostics and a reminder to assess heterogeneity. Keep the archived workflow in a separate 1.2.0 environment. |
| Additional validation | [Protocol 3.0](https://doi.org/10.5281/zenodo.24979657) and [data files](https://doi.org/10.5281/zenodo.25390936) | Independent designs for assessing the reporting rules. |
| PASE 1.2.0 software | [GitHub release](https://github.com/tjw0613-cell/pase-software/releases/tag/v1.2.0) and [PyPI](https://pypi.org/project/pase-framework/1.2.0/) | The reusable API and teaching dataset. The public API supports the manuscript's reference population and score-then-gate order. |
| Simulation protocol 2.0.0 | [Zenodo 24010816](https://doi.org/10.5281/zenodo.24010816) | The design archived before the formal simulations. |
| Core results and reproduction materials | [Zenodo 24015713](https://doi.org/10.5281/zenodo.24015713) | The subsequent software and results deposit; it includes PASE 1.1.0. |
| Full 15-gene RNA analyses | [RNA workflow](https://github.com/tjw0613-cell/pase-reproducibility/tree/workflow-v3.0.1/workflows/rna) | Input downloads, signature source, preprocessing, fitting and result comparisons for the three cohorts. |
| Public API reproduction | [Example script](https://github.com/tjw0613-cell/pase-reproducibility/blob/workflow-v3.0.1/workflows/h/public_api_example.py) and [workflow instructions](https://github.com/tjw0613-cell/pase-reproducibility/tree/workflow-v3.0.1/workflows/h) | Compares the public API with archived patient effects and cohort summaries using caches built from the GEO data. |
| Data Files 1–30 | [Results v3](https://doi.org/10.5281/zenodo.25390936) | Files 1 and 2 contain detection-matched gene controls and the unequal-yield benchmark. File 3 in this deposit contains the original stages. File 4 holds protocol 3.0 and results. |
| Grouped Data File 3 and additional Data File 31 | Revised submission and [workflow-v3.0.2](https://github.com/tjw0613-cell/pase-reproducibility/tree/workflow-v3.0.2) | The submitted File 3 retains the two stage groups for 16 patients. File 31 provides the post hoc heterogeneity checks and results. The v3 deposit predates both changes. |

The archived workflow retains its original dependency on 1.2.0. Use the
workflow instructions for the edition you downloaded. Match File 3 to the
corresponding manifest. For Table S3J, run this command from the
workflow-v3.0.2 checkout in its locked environment with the supplied ZIP.

~~~bash
python -m snakemake table_s3j --cores 1 --config data_file_31=/path/to/Data_File_31.zip
~~~

This target checks the summary tables in Data File 31. It does not rerun
the study simulations. The reporting changes in 1.2.1 can be checked in a
separate software environment using the same prepared inputs.

The four-gene README example demonstrates the interface. The notebook uses
the 15-gene list on a small subset; neither example reproduces the full RNA
cohort analyses. Use the RNA workflow for those results.

## Test the software

In a repository checkout, using its Python environment:

```bash
python -m pip install ".[test]"
python -m pytest
```

Tests cover independent calculation examples, sparse/dense parity, patient
exclusions, cell duplication, model boundaries, input validation and lack of
input mutation. The CI configuration requests Linux, macOS and Windows runs
across Python versions. See the [CI run logs](https://github.com/tjw0613-cell/pase-software/actions/workflows/tests.yml).

## Run the tutorial

From the same checkout and environment:

```bash
python -m pip install ".[tutorial]"
python scripts/run_tutorial.py --output tutorial-output
```

The runner launches a kernel using the current Python executable and writes an
executed notebook and measured runtime. Installation time and reconstruction
of the teaching subset from original study files are separate from notebook
execution time. The runner fails if execution exceeds ten minutes or any cell
raises an error.

## Rebuild paper figures

In the separate repository, `python reproduce.py fig2` is a portable equivalent
of `make fig2`. Each figure command documents whether it recreates a plot from
archived summary inputs or repeats the upstream analysis. Figure inputs must match the manuscript revision being reproduced. The
software release and teaching subset do not bundle the full formal simulation
archive. A missing input is reported as missing, not replaced by a synthetic chart.
The bundled notebook does not reproduce all manuscript results.


## Reporting-policy evidence

The original 293 conditions comprised 3,302,000 cohorts under
[protocol 2.0.0](https://doi.org/10.5281/zenodo.24010816). The defaults
were chosen after examining these results. The revision used
[protocol 3.0](https://doi.org/10.5281/zenodo.24979657) for a further
848,000 cohorts in 212 conditions that met the reference precision criterion.
These comprised 344,000 comparison cohorts and 504,000 independent validation
cohorts. See [Reporting policy](reporting-policy.md) for the timing of the
public deposit and the limits of these recommendations.
