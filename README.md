# GuideSpan

GuideSpan predicts on-target sgRNA activity and estimates prediction uncertainty on *Escherichia coli* K-12 benchmarks. The main model combines a 33-nt one-hot input with NTv3 embeddings at the same 33 target-site positions.

<p align="center">
  <a href="assets/guidespan-overview.svg">
    <img src="assets/guidespan-overview.svg" alt="GuideSpan workflow for context-aware sgRNA activity prediction and uncertainty estimation" width="920">
  </a>
</p>

[Requirements](#0-requirements) · [Use GuideSpan](#1-use-guidespan) · [Running options](#2-running-options) · [Data and checkpoints](#3-data-and-checkpoints) · [Citations](#4-citations)

## 0. Requirements

The archived GuideSpan training runs used this environment.

```text
Python 3.12
PyTorch 2.7.1
```

Create an environment and install the dependencies from the repository root.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

On Windows PowerShell, use `py -3.12 -m venv .venv` to create the environment and `.\.venv\Scripts\Activate.ps1` to activate it. For GPU use, install a PyTorch build matching your CUDA setup. [PyTorch installation](https://pytorch.org/get-started/locally/)

Run the bundled synthetic example to check the installation on CPU.

```bash
python train.py --dataset sample --device cpu
python predict.py --dataset sample --weights-source trained --device cpu
```

The precomputed embeddings use the core environment above. To generate new NTv3 embeddings, also install `transformers` and `accelerate` and obtain a local copy of the original pretrained checkpoint. [NTv3-100M checkpoint and setup](https://huggingface.co/InstaDeepAI/NTv3_100M_pre)

## 1. Use GuideSpan

### Predict the fixed test set and reproduce its performance

Use the released weights and the matching NTv3 feature archive for the selected dataset and split. This example predicts all eSpCas9 test samples in the original three-way split and saves per-sample scores, uncertainty and test metrics in one Excel workbook.

```bash
python predict.py --dataset eSpCas9 --split 3 --lm ntv3 --window 423 --weights-source published
```

Use [`test.py`](test.py) with the same selection arguments for the metrics-only report. To evaluate weights from a local training run, use `--weights-source trained`. To evaluate only one checkpoint, add `--weight-seed 43`.

### Predict your own sequences with the released weights

Create an `.xlsx` workbook with a sheet named `Samples`. Add one row per query with a unique text `sample_id` and the target-oriented DNA sequence in `spacer20`. Choose the released checkpoint and archived features for the benchmark that corresponds to the model you want to use.

```bash
python predict.py --dataset eSpCas9 --split 3 --lm ntv3 --window 423 --input my_guides.xlsx --output my_predictions.xlsx
```

GuideSpan first looks for the 20-nt sequence in the selected benchmark workbook. For a unique match, it reuses the archived 33-nt input and cached embedding. If more than one archived row matches, provide its `archive_sample_id` or the exact `context423` to distinguish the records.

For a query absent from the archive, use [`prepare_ntv3.py`](prepare_ntv3.py) to match it on both strands of the MG1655 reference chromosome `NC_000913.3`. For multiple reference matches, supply the 0-based `protospacer_start_0based` and `strand` in the query workbook. The script checks for an NGG PAM, extracts and orients the 423-nt window, and generates NTv3 features for the same 33 positions. Download and extract the RefSeq FASTA for assembly `GCF_000005845.2`. [NCBI MG1655 reference assembly](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000005845.2/)

```bash
python prepare_ntv3.py --input new_guides.xlsx --reference-fasta reference/GCF_000005845.2_ASM584v2_genomic.fna --ntv3-model-dir models/NTv3_100M_pre --output new_guides_prepared.xlsx --features-dir features/new_guides
python predict.py --dataset eSpCas9 --split 3 --lm ntv3 --window 423 --input new_guides_prepared.xlsx --features-dir features/new_guides --output new_predictions.xlsx
```

Use `prepare_ntv3.py` on the rows that need new features. To predict archived and new queries together, combine the original archived queries and the prepared new rows in one `Samples` sheet and pass the new feature directory to `predict.py`. The model reports predictions on the activity scale stored with the checkpoint. Evaluation against measured activity uses a labeled test set.

### Train a new model on your own labeled data

Prepare an `.xlsx` workbook with a `Samples` sheet. Include `sample_id`, `spacer20`, `local33`, `context423`, a numeric measured activity `score`, and `split3` with `train`, `validation` and `test` assignments. `prepare_ntv3.py` generates sequence windows and may carry through existing `score` and `split3` columns from the input workbook. Use one matching feature file per sample.

Copy [`config.json`](config.json) as `my_config.json`. Add a new key under `datasets` for your data and set its sample workbook, feature directory and split. For example, the `datasets.my_data` value can contain the following.

```json
{
  "samples": "data/my_data.xlsx",
  "features": {
    "ntv3": {
      "423": {
        "directory": "features/my_data",
        "embedding_dim": 768,
        "target_start": 200
      }
    }
  },
  "splits": {
    "random3": {}
  }
}
```

```bash
python train.py --config my_config.json --dataset my_data --split 3 --lm ntv3 --window 423
python predict.py --config my_config.json --dataset my_data --split 3 --lm ntv3 --window 423 --weights-source trained
```

Training fits the score scaler on the training rows and selects the best checkpoint for each seed by validation Spearman correlation. The test rows supply the final performance estimate.

## 2. Running options

```bash
python predict.py --help
python prepare_ntv3.py --help
python train.py --help
python test.py --help
```

### Select the model and configuration

```text
--config PATH
--dataset NAME
--split {3,4,random3,random4,genomic}
--lm NAME
--window NT
--device {cpu,cuda:0}
```

- `--config` defaults to `config.json` in the script directory. Relative paths inside it are resolved from that file's directory.
- `--dataset` selects a key under `datasets`. Released keys include `Cas9`, `eSpCas9` and `Cas9_recA`. Use a new key for custom training data.
- `--split` defaults to `random3`. Use `4` for the four-way benchmark or `genomic` for the eSpCas9 chromosome-block split.
- `--lm` uses `default_lm` from the configuration when omitted. The main model is `ntv3`.
- `--window` selects the encoding length. When omitted, the scripts select the largest configured window for that model and split.
- `--device` accepts `cpu` or a CUDA device, such as `cuda:0`. The default is the first available CUDA device, with CPU as the fallback.

### Set input, feature and checkpoint paths

```text
predict.py
  --input PATH.xlsx
  --features-dir DIRECTORY
  --weights-source {published,trained}
  --weight-seed INTEGER

prepare_ntv3.py
  --input PATH.xlsx
  --reference-fasta PATH.fna
  --ntv3-model-dir DIRECTORY
  --features-dir DIRECTORY
```

- **Prediction input.** Omit `--input` to use the fixed test set. For custom predictions, provide `sample_id` and `spacer20` in the `Samples` sheet. Optional inputs are `archive_sample_id`, `local33` and `context423`. Supply `context423` and `--features-dir` for queries with newly generated features. Activity scores are required for training and held-out evaluation.
- **Reference and feature preparation.** `--reference-fasta` points to the NCBI `NC_000913.3` FASTA. Use `--ntv3-model-dir` for the local pretrained model and `--features-dir` for the output directory of the embeddings. Supply both options to generate embeddings. Omit both for coordinate and sequence preparation only.
- **Benchmark input.** Set `datasets.<dataset>.samples` for the Excel workbook and `datasets.<dataset>.features.<lm>.<window>.directory` for the feature directory. The genomic split defines its own `samples` and `features` entries under `datasets.eSpCas9.splits.genomic`.
- **Checkpoint input.** `predict.py` defaults to `published` and `test.py` defaults to `trained`. The published directory is configured under `datasets.<dataset>.splits.<split>.weights.<lm>.<window>.published`. Trained weights default to the configured run directory. To use a different directory, set `trained` alongside `published`. With `--weight-seed` omitted, the scripts load all available `seed_*.pt` files.

### Set training and output paths

```text
train.py
  --seeds INTEGER [INTEGER ...]
  --epochs INTEGER

predict.py / prepare_ntv3.py
  --output PATH.xlsx
```

- **Training.** The defaults are seeds 43–47 and up to 100 epochs per seed. The synthetic example defaults to one seed and one epoch. `runs_dir` sets the output root. Each run writes `seed_*.pt` files and `validation.json`, which stores the selected epoch, validation Spearman and per-epoch training history. Set a new `runs_dir` for a repeat run.
- **Prediction.** `--output` sets the Excel path. By default the workbook is saved under `results_dir/<dataset>/<split>/<lm>_<window>nt/`. The `Predictions` sheet contains `sample_id`, `archive_sample_id` where applicable, `predicted_score`, `aleatoric_sd`, `epistemic_sd`, `total_sd` and `members`. For the fixed test set the workbook also includes `observed_score` and a `Metrics` sheet with Spearman, Pearson and MSE for each checkpoint and the ensemble. The uncertainty columns are model-based standard deviations on the original activity scale. With one checkpoint, the ensemble-based epistemic estimate is zero by construction. Calibrated prediction intervals require a separate calibration step.
- **Metrics-only evaluation.** `test.py` writes `test_<trained-or-published>_<all-or-seed>.xlsx` under the same configured results path.
- **Reference preparation.** `prepare_ntv3.py --output` writes a workbook with `local33`, `context423`, the reference accession, the strand and the coordinates. When requested, per-sample `.npz` files are written to the supplied `--features-dir`.

### Model inputs

| Model branch | Input stored or constructed |
| --- | --- |
| Local sequence | A 33-nt DNA string containing the protospacer, PAM and 10 nt immediately downstream of the PAM. The loader converts it to a 33 × 4 one-hot matrix. |
| Language model | One `<sample_id>.npz` file per input. The main model uses 33 × 768 embeddings obtained at the same positions after NTv3 encodes the 423-nt window. |

An NTv3 cache file stores `embedding`, `sample_id`, `target_33nt_dna`, `input_length_nt` and `target_start_in_input`. For newly prepared query features, the loader also verifies `input_sequence_sha256` against the provided context. Keep any supplied `run_metadata.json` with the archive.

## 3. Data and checkpoints

### Benchmark datasets and partitions

The benchmark workbooks contain the original activity scores and the fixed per-sample assignments derived from the study by Guo et al. [Source study and data](https://pubmed.ncbi.nlm.nih.gov/29982721/)

| Split | Workbook and assignment column | Partitions |
| --- | --- | --- |
| `3` or `random3` | `data/<dataset>.xlsx`, `split3` | Training, validation and test |
| `4` or `random4` | `data/<dataset>.xlsx`, `split4` | Training, validation, calibration and test |
| `genomic` | `data/eSpCas9_genomic_split.xlsx`, `split` | Training, validation and test by chromosome block |

The genomic split uses block 3 for validation and block 5 for testing. The workbook has 33,081 training, 4,119 validation and 4,208 test samples, plus 57 excluded samples whose 423-nt windows crossed their assigned block boundary. Coordinates use zero-based starts and exclusive ends on `NC_000913.3`. Context extraction uses the NCBI reference FASTA directly. [Reference genome](https://www.ncbi.nlm.nih.gov/bioproject/57779)

### Precomputed features and released weights

**Zenodo record** · DOI and download link pending.

Download the feature archive for the selected dataset and model, then extract it under `features/`. For the eSpCas9 random split with NTv3 423 nt, set `datasets.eSpCas9.features.ntv3.423.directory` in [`config.json`](config.json) to the extracted directory that directly contains the `<sample_id>.npz` files. For example, use `features/eSpCas9/ntv3-100m-pre_context423_target33` if that is the extracted directory. For the genomic split, set the matching `directory` under `datasets.eSpCas9.splits.genomic.features`.

Place the released weights in the configured `published` directories. For example, the eSpCas9 random three-way baseline expects `weights/eSpCas9/split3/` to contain the released `seed_*.pt` files.

| `--lm` | Encoding window (nt) | Stored embedding shape |
| --- | ---: | ---: |
| `ntv3` | 423 | 33 × 768 |
| `evo2` | 2,023 | 33 × 4,096 |
| `rna-fm` | 1,000 | 33 × 640 |
| `rnaernie` | 423 | 33 × 768 |
| `ernie-rna` | 1,023 | 33 × 768 |
| `rinalmo-giga` | 3,023 | 33 × 1,280 |

The five alternative language models are configured for eSpCas9. The genomic split also supports the eSpCas9 one-hot baseline via `--lm onehot` and local NTv3 embeddings via `--lm ntv3 --window 33`.

To reproduce the three genomic-split configurations, run:

```bash
python train.py --dataset eSpCas9 --split genomic --lm onehot
python train.py --dataset eSpCas9 --split genomic --lm ntv3 --window 33
python train.py --dataset eSpCas9 --split genomic --lm ntv3 --window 423
```

Use the same selection in `predict.py` with `--weights-source trained` to evaluate each run.

## 4. Citations

- Guo, J. et al. Improved sgRNA design in bacteria via genome-wide activity profiling. *Nucleic Acids Research* 46, 7052–7069 (2018). [DOI](https://doi.org/10.1093/nar/gky572)
- Nucleotide Transformer v3. A multispecies foundation model for genome function prediction, gene annotation and sequence design. [Preprint](https://www.biorxiv.org/content/10.64898/2025.12.22.695963v2) · [NTv3-100M model checkpoint](https://huggingface.co/InstaDeepAI/NTv3_100M_pre)
- Paszke, A. et al. PyTorch: An Imperative Style, High-Performance Deep Learning Library. *Advances in Neural Information Processing Systems* 32 (2019). [Paper](https://proceedings.neurips.cc/paper_files/paper/2019/hash/bdbca288fee7f92f2bfa9f7012727740-Abstract.html)
- Virtanen, P. et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nature Methods* 17, 261–272 (2020). [DOI](https://doi.org/10.1038/s41592-019-0686-2)

## 5. How to cite GuideSpan

<!-- GuideSpan manuscript URL and citation will be added here. -->
