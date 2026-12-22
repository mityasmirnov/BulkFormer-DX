# BulkFormer DX Reports

Reports document preprocessing, anomaly scoring, calibration, and benchmark metrics for the demo pipeline.

## Report Files

| Report | Description |
| --- | --- |
| `bulkformer_dx_demo_report.md` | Demo pipeline (37M): preprocess, spike inject, anomaly score, calibrate, benchmark metrics |
| `HARMONIZED_REPORT_TEMPLATE.md` | Canonical section order and tables for demo / method-comparison reporting |

## Benchmarking Fields

When spike recovery is run (`scripts/spike_recovery_metrics.py`), reports include:

- **AUROC**: Area under ROC curve for detecting injected outliers
- **AUPRC**: Area under precision-recall curve
- **Recall at FDR 0.05 / 0.10**: Fraction of injected genes recovered at given FDR
- **Precision at top 100**: Fraction of top-100 ranked genes that are injected
- **Spike recovery table**: `spike_recovery.tsv` with base vs spiked ranks, scores, significance

## Generating Reports

```bash
# Demo (full pipeline)
bash scripts/run_demo_37M.sh

# Report-only (after the pipeline has run)
PYTHONPATH=. python scripts/generate_demo_report.py
```

## Figures

- `figures/preprocess_*.png` – Preprocess QC
- `figures/spike_*.png` – Spike recovery (PR curve, p-value QQ, histograms)

## Notebooks

- `notebooks/bulkformer_dx_demo_37M.ipynb` – Reproduces demo pipeline

Run notebooks from repo root with `PYTHONPATH=.` so `bulkformer_dx` is importable.

## Harmonized reporting format

Use `reports/HARMONIZED_REPORT_TEMPLATE.md` as the default structure for new reports so metrics, methods, and caveats are comparable across runs.
