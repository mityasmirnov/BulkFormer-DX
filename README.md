# BulkFormer-DX: diagnostics toolkit for the BulkFormer foundation model

BulkFormer-DX (DX = diagnostics) turns the masked expression predictions of the BulkFormer foundation model into calibrated per-gene outlier calls for bulk RNA-seq (and RNA-to-protein prediction), and validates the methods by spike injection on the upstream demo data.

![BulkFormer-DX schema](docs/bulkformer-dx/bulkformer_dx.png)

*A gene's expression is predicted from the rest of the sample with the frozen BulkFormer model; the gap to the measured value is calibrated into an outlier call. Schema: [SVG](docs/bulkformer-dx/bulkformer_dx.svg).*

BulkFormer-DX extends [BulkFormer](https://github.com/KangBoming/BulkFormer) (Kang, Fan, Yi, Cui, Cui; MIT licence). The toolkit lives in `bulkformer_dx/`, `scripts/` and `docs/bulkformer-dx/`; the upstream README is kept at the end of this file as [Upstream BulkFormer](#upstream-bulkformer-kang-et-al).

## What it does

- **`preprocess`**: raw counts to TPM and log1p(TPM), aligned to the 20,010 genes of the BulkFormer vocabulary, with an OUTRIDER-like expression filter, a validity mask and a report.
- **`anomaly score`**: Monte Carlo masking of the valid genes; BulkFormer predicts each masked gene from the rest of the sample, and the residuals are aggregated into per-sample ranked anomaly tables (`residual` score, or a pseudo-likelihood `nll` score).
- **`anomaly calibrate`**: gene-wise centering and a robust (MAD) scale across the cohort give z scores and two-sided p-values (normal or Student-t); p-values are adjusted within each sample by Benjamini-Yekutieli. Empirical cohort-tail p-values and optional negative-binomial count-space tests are available.
- **`anomaly head`**: small heads on frozen BulkFormer gene embeddings (sigma-NLL, or a classifier trained on injected outliers).
- **Spike-injection benchmark**: controlled outliers are injected into a matrix and recovery is measured (AUROC, AUPRC, recall at FDR, rank shift, PR and QQ plots), with a generated report.
- **`tissue`**: BulkFormer embeddings with optional PCA and random-forest tissue prediction.
- **`proteomics`**: frozen-backbone RNA-to-protein heads, residual ranking and optional Benjamini-Yekutieli-adjusted protein calls.
- A command-line interface (`python -m bulkformer_dx.cli`), a Python API for loading the model and extracting embeddings, and Markdown reports.

## Installation

The environments pin Python 3.12.7, PyTorch 2.5.1 and PyTorch Geometric 2.6.1 (`envs/`, `docs/INSTALL_linux_cuda.md`); CUDA is the default device, Apple Silicon (MPS) and CPU also work.

```bash
git clone https://github.com/mityasmirnov/BulkFormer-DX.git
cd BulkFormer-DX
mamba env create -f envs/bulkformer_linux_cuda.yaml          # Apple Silicon: envs/bulkformer_macos_mps.yaml
./scripts/dev/bootstrap_env.sh bulkformer-cuda linux-cuda     # Apple Silicon: bulkformer-mps macos-mps
./scripts/dev/verify_env.sh bulkformer-cuda linux-cuda
conda activate bulkformer-cuda
python -m bulkformer_dx.cli --help
```

Model weights and resource files are not in this repository. Download the weights as described in `model/README.md` and the resource files (graph, ESM2 gene features, demo data) as described in `data/README.md` (Zenodo record 10.5281/zenodo.15744294). Platform notes: `docs/INSTALL_mac_m1.md`, `docs/INSTALL_linux_server.md`, `docs/installation.md`.

## Usage

All commands run from the repository root.

### Quick start without downloads: preprocess a toy count table

Preprocessing needs only files that are in this repository (`data/bulkformer_gene_info.csv`, `data/gene_length_df.csv`). Copy and paste:

```bash
cat > toy_counts.csv <<'EOF'
gene_id,sample_1,sample_2,sample_3
ENSG00000000003,120,95,240
ENSG00000000419,860,910,700
ENSG00000000457,35,41,12
ENSG00000000460,15,9,30
EOF
python -m bulkformer_dx.cli preprocess --counts toy_counts.csv --annotation data/gene_length_df.csv \
  --output-dir toy_out --counts-orientation genes-by-samples
```

Expected output:

```text
Wrote preprocessing outputs to toy_out
BulkFormer-valid genes: 4/20010
Scored genes (expression filter applied): 4/4
```

`toy_out/log1p_tpm.tsv` (values rounded to two decimals):

| sample_id | ENSG00000000003 | ENSG00000000419 | ENSG00000000457 | ENSG00000000460 |
|---|---|---|---|---|
| sample_1 | 12.25 | 13.50 | 10.60 | 9.89 |
| sample_2 | 12.02 | 13.56 | 10.76 | 9.39 |
| sample_3 | 12.88 | 13.23 | 9.46 | 10.52 |

`toy_out/aligned_log1p_tpm.tsv` holds the same values on all 20,010 BulkFormer genes; genes absent from the input get the fill value -10, and `toy_out/valid_gene_mask.tsv` marks the four present genes as valid.

### Demo pipeline with spike injection

After you have downloaded the 37M weights and the upstream demo data (see Installation), one script runs preprocessing, spike injection, anomaly scoring of the original and the spiked matrix, calibration, recovery metrics and the report:

```bash
bash scripts/run_demo_37M.sh                       # CUDA, conda env bulkformer-cuda
CONDA_ENV=bulkformer-mps bash scripts/run_demo_37M.sh   # macOS; the script's --device cuda must then be changed to mps (or cpu)
```

Expected result: the tables of `reports/bulkformer_dx_demo_report.md`, which is shipped in this repository (see Benchmarks); the last digits can differ between devices.

The commands behind the first steps (copied from the script):

```bash
python -m bulkformer_dx.cli preprocess --counts data/demo_count_data.csv --annotation data/gene_length_df.csv \
  --output-dir runs/demo_preprocess_37M --counts-orientation samples-by-genes
python -m bulkformer_dx.cli anomaly score --input runs/demo_preprocess_37M/aligned_log1p_tpm.tsv \
  --valid-gene-mask runs/demo_preprocess_37M/valid_gene_mask.tsv --output-dir runs/demo_anomaly_score_37M \
  --variant 37M --device cuda --mask-schedule deterministic --K-target 5 --mask-prob 0.10
python -m bulkformer_dx.cli anomaly calibrate --scores runs/demo_anomaly_score_37M \
  --output-dir runs/demo_anomaly_calibrated_37M --alpha 0.05
```

### Python API

```python
from bulkformer_dx.bulkformer_model import extract_sample_embeddings, load_bulkformer_model

loaded = load_bulkformer_model(variant="37M", device="cuda")
embeddings = extract_sample_embeddings(loaded.model, expression_matrix, batch_size=8,
                                       aggregation="mean", device=loaded.device)
```

The loader resolves the pretrained checkpoint and the required graph and feature assets, strips common checkpoint wrapper prefixes such as `module.`, and reuses the repository's `utils/BulkFormer.py`.

### Scripts, notebooks and reports

- `scripts/run_demo_37M.sh`: the demo pipeline above.
- `scripts/demo_spike_inject.py`: inject controlled outliers into the aligned demo matrix.
- `scripts/spike_recovery_metrics.py`: AUROC, AUPRC, recall at FDR, `spike_recovery.tsv` and the benchmark figures.
- `scripts/generate_demo_report.py`: write `reports/bulkformer_dx_demo_report.md`.
- `notebooks/bulkformer_dx_demo_37M.ipynb`: the demo pipeline as a notebook (run from the repository root with `PYTHONPATH=.`); `notebooks/bulkformer_dx_end2end_demo_37M.ipynb` and `notebooks/bulkformer_dx_benchmark_summary.ipynb` are further demo notebooks.
- `reports/README.md` and `reports/HARMONIZED_REPORT_TEMPLATE.md`: report layout.
- Plots (`bulkformer_dx/benchmark/plots.py`): precision-recall curve, p-value histogram and QQ plot.

### Documentation

- Architecture: `docs/bulkformer-dx/architecture.md`; implementation summary: `docs/bulkformer-dx/implementation-summary.md`.
- Command-line reference: `docs/bulkformer-dx/cli-reference.md`; per workflow: `docs/bulkformer-dx/preprocess.md`, `anomaly.md`, `tissue.md`, `proteomics.md`.
- Pipelines: `docs/PIPELINE_rna_anomaly.md`, `docs/PIPELINE_proteomics.md`.
- Module map: `bulkformer_dx/README.md`.

## Inputs and outputs

| command | inputs | outputs |
|---|---|---|
| `preprocess` | raw counts table (genes by samples, or samples by genes; Ensembl gene ids, version suffixes are trimmed); gene length table (`data/gene_length_df.csv`) | `tpm.tsv`, `log1p_tpm.tsv`, `aligned_log1p_tpm.tsv` (samples by 20,010 BulkFormer genes), `valid_gene_mask.tsv`, `expression_filter.tsv`, `sample_scaling.tsv`, `preprocess_report.json` |
| `anomaly score` | `aligned_log1p_tpm.tsv`, `valid_gene_mask.tsv`, BulkFormer weights and assets | `cohort_scores.tsv`, `gene_qc.tsv`, `ranked_genes/<sample>.tsv`, `anomaly_run.json` |
| `anomaly calibrate` | the `anomaly score` output folder | calibrated `ranked_genes/<sample>.tsv` (`empirical_p_value`, `by_q_value`), `absolute_outliers.tsv`, `calibration_summary.tsv`, `calibration_run.json` |
| `anomaly head` | as `anomaly score` | `<mode>_head.pt`, `training_metrics.json` |
| `tissue`, `proteomics` | embeddings or expression tables, see `docs/bulkformer-dx/tissue.md` and `proteomics.md` | trained models and predictions, see the same documents |

`absolute_outliers.tsv` has one row per sample and gene: `sample_id`, `gene`, `observed_log1p_tpm`, `expected_mu`, `expected_sigma`, `z_score`, `raw_p_value`, `by_adj_p_value`, `is_significant`. The score is `z = (Y - mu - center_g) / (sigma + 1e-6)`: `Y` is the observed log1p(TPM), `mu` the BulkFormer expectation, `center_g` the cohort median residual of the gene and `sigma` a robust (MAD) residual scale; `raw_p_value = 2 * sf(|z|)` (normal, or Student-t with `--student-t`) and `by_adj_p_value` is the Benjamini-Yekutieli adjustment within the sample. Details: `docs/bulkformer-dx/anomaly.md`.

## Data sources

| Source | Version / date | Licence | What this repository redistributes | Link | Citation |
|---|---|---|---|---|---|
| BulkFormer gene table `data/bulkformer_gene_info.csv` (20,010 genes: Ensembl id, symbol, gene type, length, protein id and sequence) | as in the upstream repository | MIT (upstream repository) | raw copy (12.8 MB) | [upstream repository](https://github.com/KangBoming/BulkFormer) | Kang et al. 2025 |
| Gene lengths `data/gene_length_df.csv` (78,932 genes: Ensembl id, length) | as in the upstream repository | MIT (upstream repository) | raw copy | [upstream repository](https://github.com/KangBoming/BulkFormer) | Kang et al. 2025 |
| Pretrained BulkFormer weights (37M to 147M parameters) | upstream releases | upstream repository MIT; no separate licence statement for the weights | none: download from the links in `model/README.md` | `model/README.md` | Kang et al. 2025 |
| TCGA gene co-expression graph (`G_tcga.pt`, `G_tcga_weight.pt`), ESM2 gene features (`esm2_feature_concat.pt`), demo matrices (`demo_count_data.csv`, `demo_normalized_data.csv`, `demo_count_adata.h5ad`) | Zenodo record 10.5281/zenodo.15744294 (always use the latest version) | CC BY 4.0 (Zenodo record) | none: download as described in `data/README.md` | [Zenodo](https://doi.org/10.5281/zenodo.15744294) | Kang et al. 2025; ESM2: Lin et al. 2023 |
| Preprint text `docs/paper.md` and two upstream figures (`bulkformer_overview.png`, `scaling_law_log_fit_curve.png`) | bioRxiv 2025.06.11.659222, version 1 (2025-06-17) | CC0: the authors placed the preprint in the public domain | copy of the text and of the two figures | [bioRxiv](https://doi.org/10.1101/2025.06.11.659222) | Kang et al. 2025 |
| Demo outputs: `runs/demo_*` (4 files), `reports/figures/` (15 figures), `reports/spike_recovery.tsv`, `reports/*.json`, `reports/bulkformer_dx_demo_report.md` | generated in March 2026 from the upstream demo count matrix by `scripts/run_demo_37M.sh` | MIT (this repository); inputs as above | derived tables and figures of the demo run (sample names are the demo's own `sample_N`) | not applicable | not applicable |

Code: the upstream BulkFormer code (`model/`, `utils/`, `bulkformer_extract_feature.ipynb`) is redistributed under its MIT licence; `bulkformer_dx/`, `scripts/`, `tests/` and `docs/bulkformer-dx/` are the additions of this repository.

## Benchmarks

**Dataset.** The upstream demo count matrix (100 samples, 20,010 genes) with 40 injected outlier sample-gene pairs (36 of them scored), BulkFormer-37M, a deterministic masking schedule (each gene masked at least 5 times), calibration at alpha 0.05. Metrics are computed over all sample-gene pairs against the injected pairs. Source: `reports/bulkformer_dx_demo_report.md` and `reports/anomaly_qc_summary.json` (generated March 2026).

| Metric | Value |
|---|---|
| AUROC | 0.7104 |
| AUPRC | 0.0001 |
| Precision at top 100 | 0.0000 |
| Recall at FDR 0.05 / 0.10 | 0.375 / 0.425 |
| Injected targets significant before / after injection | 1 / 15 (of 40) |
| Injected targets in the top 100 before / after | 0 / 3 |
| Median rank improvement of the injected targets | 3460 |
| Mean significant genes per sample, empirical BY / normalized absolute calls (unspiked matrix) | 0.0 / 438 |

![Rank of the injected genes before and after injection](reports/figures/spike_rank_shift.png)

*Rank of each injected target gene (x axis: rank among the sample's genes, lower is better; y axis: the injected genes of the sample) before injection (blue) and after injection (red), for two example samples.*

This is a small demonstration of the validation harness, not a performance claim: 40 injected pairs among about 2 million sample-gene pairs, one model size, and no comparison with other outlier callers. With 100 samples the smallest possible empirical p-value is about 0.01, far above the Benjamini-Yekutieli threshold for 20,010 genes, so zero empirical calls is expected here; the normalized absolute calls flag a mean of 438 genes per sample on the unspiked matrix, so they are liberal at the default settings.

## Citation

Please cite BulkFormer (Kang et al.) and, when you use the diagnostics toolkit, this repository (see [CITATION.cff](CITATION.cff); GitHub shows a "Cite this repository" button).

## References

1. Kang B, Fan R, Yi M, Cui C, Cui Q. A large-scale foundation model for bulk transcriptomes. *bioRxiv* 2025. doi:[10.1101/2025.06.11.659222](https://doi.org/10.1101/2025.06.11.659222) (upstream repository: https://github.com/KangBoming/BulkFormer).
2. Brechtmann F, Mertes C, Matusevičiūtė A, et al. OUTRIDER: a statistical method for detecting aberrantly expressed genes in RNA sequencing data. *Am J Hum Genet* 2018;103(6):907-917. doi:[10.1016/j.ajhg.2018.10.025](https://doi.org/10.1016/j.ajhg.2018.10.025) (expression filter and the count-space negative-binomial test follow OUTRIDER).
3. Benjamini Y, Yekutieli D. The control of the false discovery rate in multiple testing under dependency. *Ann Stat* 2001;29(4):1165-1188. doi:[10.1214/aos/1013699998](https://doi.org/10.1214/aos/1013699998) (p-value adjustment within each sample).
4. Lin Z, Akin H, Rao R, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. *Science* 2023;379(6637):1123-1130. doi:[10.1126/science.ade2574](https://doi.org/10.1126/science.ade2574) (ESM2 gene features used by BulkFormer).
5. Fey M, Lenssen JE. Fast graph representation learning with PyTorch Geometric. *ICLR 2019 Workshop on Representation Learning on Graphs and Manifolds*. arXiv:[1903.02428](https://arxiv.org/abs/1903.02428) (graph layers of the BulkFormer model).
6. Hollmann N, Müller S, Purucker L, et al. Accurate predictions on small data with a tabular foundation model. *Nature* 2025;637:319-326. doi:[10.1038/s41586-024-08328-6](https://doi.org/10.1038/s41586-024-08328-6) (the pseudo-likelihood `nll` score is TabPFN-style).

## Licence

MIT, see [LICENSE](LICENSE). The licence file keeps the upstream copyright notice.

## Contributing and contact

Issues and pull requests are welcome on GitHub; the tests run with `python -m pytest` (the model test needs `torch_geometric`). Questions about the upstream model go to https://github.com/KangBoming/BulkFormer/issues.

Diagnostics toolkit (`bulkformer_dx`): Dmitrii Smirnov.

### Development notes

<details>
<summary>Cursor / VS Code workspace and the Ralph rollout loop (for contributors)</summary>

#### Cursor / VS Code workspace

To point Cursor / VS Code at the `bulkformer-mps` interpreter, put this in `.vscode/settings.json`:

```json
{
  "python.defaultInterpreterPath": "<conda prefix>/envs/bulkformer-mps/bin/python",
  "python.terminal.activateEnvironment": true
}
```

That makes the environment available directly inside this project after the env has been created
and bootstrapped. If your local conda installation lives somewhere else, either:

- update `.vscode/settings.json` to your interpreter path, or
- use `conda run -n bulkformer-mps ...` in the integrated terminal.

Recommended first-use flow in this project:

```bash
mamba env create -f envs/bulkformer_macos_mps.yaml
./scripts/dev/bootstrap_env.sh bulkformer-mps macos-mps
./scripts/dev/verify_env.sh bulkformer-mps macos-mps
conda activate bulkformer-mps
python -m bulkformer_dx.cli --help
```

#### Developer workflow (Ralph, Cursor by default)

Ralph is the **default** way to run autonomous rollout work in this repo: fresh-context iterations with **Cursor CLI** and **external verification** (the loop stops only when quality checks and `prd.json` say all stories are done, not when the LLM says "done").

##### Usage

**One-time setup**

1. Install [Cursor CLI](https://cursor.com/docs/cli/installation): `curl https://cursor.com/install -fsSL | bash`
2. Authenticate: `agent login` (or set `CURSOR_API_KEY`)
3. Copy templates and set your rollout branch:
   ```bash
   cp scripts/ralph/prd.template.json scripts/ralph/prd.json
   cp scripts/ralph/progress.template.txt scripts/ralph/progress.txt
   ```
   Edit `scripts/ralph/prd.json` and set `branchName` to a dedicated branch (e.g. `ralph/bulkformer-dx-toolkit`). Create that branch from `main` and run Ralph from it.

**Run the loop**

```bash
./scripts/ralph/ralph.sh 10
```

- Default backend is Cursor (`agent`). Optional: `--model grok` for a cheaper model, or `--tool amp` / `--tool claude` for other backends.
- The script exits only when **external verification** passes: pytest (or compileall) and all stories in `prd.json` have `passes: true`. It does not stop just because the agent says "done".

**Check status**

- Which stories are done: `cat scripts/ralph/prd.json | jq '.userStories[] | {id, title, passes}'`
- Run log: `cat scripts/ralph/progress.txt`

**More detail**

- `scripts/ralph/README.md` — options, verification, and backends
- `docs/README.md` and `docs/development/ralph-workflow.md` — branch discipline and philosophy

Keep `main` untouched; each iteration should land one focused commit on the branch named in `prd.json`.

</details>

## Upstream BulkFormer (Kang et al.)

The text below is the upstream BulkFormer README (Kang, Fan, Yi, Cui, Cui) as it was when this repository was forked, with the clone path adapted, the entry on the anomaly benchmark moved to "What it does", and the upstream licence and contact blocks replaced by pointers (the licence is in the Licence section above). The model, the code in `model/` and `utils/` and the pretrained weights are the upstream authors' work.

### BulkFormer: A Large-Scale Foundation Model for Human Bulk Transcriptomes



###  What’s New (Last Updated: 2026-03-12)

**All previous code files, data files and  pretrained model weights have also been comprehensively updated—please refer to the latest release for the correct and up-to-date version of BulkFormer.**

#### 🔹 1. Removed compound perturbation prediction task  
After careful reconsideration, we decided to **remove the compound perturbation prediction benchmark** from the BulkFormer evaluation suite. In the original version, we directly applied BulkFormer to extract features from the **LINCS** perturbation dataset. However, the LINCS transcriptional profiles are **not generated by bulk RNA-seq**, but by a distinct assay platform with a different measurement modality and gene coverage. This creates a substantial **modality mismatch** between BulkFormer’s pretraining data (bulk RNA-seq) and the perturbation data, making the previous evaluation setting conceptually inconsistent. To avoid misleading usage and over-interpretation, we have therefore removed this task from the main benchmark table and current release.

#### 🔹 2. Updated model feature extraction utilities  
The file `bulkformer_extract_feature.py` has been streamlined and improved:
- Added support for **ESM2 fusion** at the gene-level feature stage  
- Improved **GPU memory efficiency** for large-cohort inference  

#### 🔹 3. Updated model architecture implementation  
For each input sample, we now compute and feed three explicit **global summary features** into the model:  
  - **Gene missing rate** (proportion of genes absent relative to the pretrained vocabulary)  
  - **Mean gene expression level**  
  - **Proportion of non-zero genes**  
These summary statistics help BulkFormer better model heterogeneous bulk RNA-seq samples, especially when gene coverage or sparsity varies across datasets.



---



### 📘 Abstract
Large language models have emerged as powerful foundation models that are transforming transcriptome analysis. However, existing RNA-seq foundation models are all pretrained on sparse scRNA-seq data, which typically detects only ~3000 genes per cell. This thus creates a critical gap in models (especially clinical models) specifically designed for bulk transcriptomes, a fundamentally different modality capable of profiling ~16,000 genes per sample. Here we propose BulkFormer, a large-scale foundation model for bulk transcriptome analysis. With ~150 million parameters covering about 20,000 protein-coding genes, BulkFormer is pretrained on over 500,000 human bulk RNA-seq profiles. BulkFormer incorporates a hybrid encoder architecture, combining a graph neural network to capture explicit gene-gene interactions and a performer module to model global expression dependencies. As a result, despite incurring substantially lower training costs than single-cell foundation models, BulkFormer consistently outperforms them in five downstream tasks: transcriptome imputation, disease annotation, prognosis modeling, drug response prediction, and gene essentiality prediction. Moreover, through a series of experiments, we demonstrate that the modality of the pretraining data exerts a critical influence on foundation model performance. Collectively, these results demonstrate BulkFormer’s power as a versatile and robust framework for bulk transcriptome modeling and biomedical discovery.

---

### 🧬 Overview
![Overview](bulkformer_overview.png)


---

### 📊 Results
| Task (Metric)                                   | BulkFormer | Geneformer | GeneCompass | scGPT | scFoundation | scLong | State | Cell2Sentence |
|-------------------------------------------------|-----------:|-----------:|------------:|------:|-------------:|-------:|------:|--------------:|
| Bulk RNA-seq Data Imputation (PCC ↑)            | **0.954**  | NA* | NA*         | NA*   | 0.142        | 0.041  | NA*   | NA*           |
| DiSignAtlas classification (weighted F1 ↑)      | **0.949**  | 0.749| 0.882       | 0.885 | 0.874        | 0.810  | 0.909 | 0.890         |
| CVD classification (weighted F1 ↑)              | **0.978**  | 0.884 | 0.937       | 0.953 | 0.955        | 0.892  | 0.944 | 0.943         |
| TCGA classification (weighted F1 ↑)             | **0.907**  | 0.528      | 0.774       | 0.813 | 0.791        | 0.514  | 0.851 | 0.770         |
| GETX classification (weighted F1 ↑)             | **0.969**  | 0.848      | 0.919       | 0.936 | 0.939        | 0.678  | 0.926 | 0.940         |
| Drug Response Prediction (mean PCC ↑)           | **0.373**  | 0.246      | 0.300       | 0.356 | 0.303        | 0.238  | 0.336 | 0.328         |
| Gene Essentiality Prediction (mean PCC ↑)       | **0.186**  | 0.104      | 0.123       | 0.143 | 0.155        | 0.111  | 0.137 | 0.118         |

**Note**  
1. The best-performing values for each task are highlighted in bold.  
2. NA*: Geneformer, GeneCompass, scGPT, State and Cell2Sentence were not directly pretrained to model gene expression values, and therefore cannot perform transcriptome imputation tasks.

---


### 🏋️ BulkFormer Model Variants

We trained and released **five BulkFormer models** at different parameter scales to support diverse research and deployment scenarios.

| Model Name          | Parameters | Hidden Dim | Layers | Heads | Download |
|---------------------|-----------:|-----------:|-------:|------:|:--------:|
| **BulkFormer-37M**  | 37M        | 128        | 1      | 8     | [Download](https://drive.google.com/file/d/1qY2qaXfKfDot9EMcOF9gr8T0jghrH7km/view?usp=drive_link)  |
| **BulkFormer-50M**  | 50M        | 256        | 2      | 8     | [Download](https://drive.google.com/file/d/12ZYGYrZIQJyodaVicrJpnY_8_JG-hamK/view?usp=drive_link)  |
| **BulkFormer-93M**  | 93M        | 512        | 6      | 8     | [Download](https://drive.google.com/file/d/1s_3XoMaHiBfxi5C8D3bgwwzNrihafaIk/view?usp=drive_link)  |
| **BulkFormer-127M** | 127M       | 640        | 8      | 8     | [Download](https://drive.google.com/file/d/1-5AdgIpkm8dOm9tuwOXcqS1sUyGN6vHg/view?usp=drive_link) |
| **BulkFormer-147M** | 147M       | 640        | 12     | 8     | [Download](https://drive.google.com/file/d/1UtqN_vCh3669Fs-GU5CTE7F7UnuQCAzN/view?usp=drive_link) |


![Scaling law fit curve](scaling_law_log_fit_curve.png)

*Figure: Scaling law fitting curve across BulkFormer model scales.*


---

### 📦 Main requirements
* python=3.12.7
* pytorch=2.5.1
* scikit-learn=1.5.2
* pandas=2.2.3
* numpy=2.0.2
* performer-pytorch=1.1.4

Platform-specific install entry points for new setups:

- `envs/bulkformer_macos_mps.yaml` for macOS Apple Silicon
- `envs/bulkformer_linux_cuda.yaml` for Linux CUDA 11.8
- `docs/installation.md` for the canonical `mamba`/`conda`, bootstrap, and verification flow
- `docs/INSTALL_linux_server.md` for a Linux server bring-up checklist that explicitly verifies `torch_sparse` and `SparseTensor`

### 🚀 Quick start
**Step1: clone the repo**
```
git clone https://github.com/mityasmirnov/BulkFormer-DX.git
cd BulkFormer-DX
```
**Step2: create, bootstrap, and verify the environment**
```
mamba env create -f envs/bulkformer_linux_cuda.yaml
./scripts/dev/bootstrap_env.sh bulkformer-cuda linux-cuda
./scripts/dev/verify_env.sh bulkformer-cuda linux-cuda
```

On Apple Silicon Macs, use `envs/bulkformer_macos_mps.yaml` plus `./scripts/dev/bootstrap_env.sh bulkformer-mps macos-mps` and `./scripts/dev/verify_env.sh bulkformer-mps macos-mps` instead. The full platform-specific commands, CI-style `conda run` examples, and verification steps are documented in `docs/installation.md`. The legacy `bulkformer.yaml` is still kept in the repo for compatibility with older setups, but it is no longer the recommended path for new installs.

For Linux GPU servers, use `docs/INSTALL_linux_server.md` as the starting point. That guide includes the exact environment name (`bulkformer-cuda`), bootstrap commands, `torch_sparse` and `SparseTensor` verification, asset placement, the `37M` smoke test, and first demo-run commands.
**Step3: download pretrained model and data**
- Pretrained model: follow `model/README.md`.
- Related data: follow `data/README.md`.

**Step4: model inference**
Open `bulkformer_extract_feature.ipynb` in the repository root and follow it.

### 📄 Publication
A large-scale foundation model for human bulk transcriptomes (Kang et al., bioRxiv 2025, doi:10.1101/2025.06.11.659222).

### Contact
Questions about the upstream model: https://github.com/KangBoming/BulkFormer/issues (authors: Boming Kang, Qinghua Cui).
