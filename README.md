# GuideSpan

GuideSpan predicts on-target sgRNA activity on three *Escherichia coli* K-12 benchmarks. The main model combines a 33-nt one-hot input with NTv3-100M embeddings at the same positions. NTv3 encodes a 423-nt genomic window before the 33 target-site embeddings are retained.

<p align="center">
  <a href="assets/guidespan-overview.png">
    <img src="assets/guidespan-overview.svg" alt="GuideSpan workflow for context-aware sgRNA activity prediction and uncertainty estimation" width="920">
  </a>
</p>

[Quick start](#quick-start) · [Data and checkpoints](#data-and-checkpoints) · [Train](#train) · [Evaluate](#evaluate) · [Reproduce the genomic split experiments](#reproduce-the-genomic-split-experiments)

<!-- Add the paper and archive links here when available. -->

## Quick start

From the repository root, use Python 3.12 to install the dependencies and run a short CPU check with the bundled synthetic example.

```bash
python -m pip install -r requirements.txt
python train.py --dataset sample --device cpu
python test.py --dataset sample --weights-source trained --device cpu
```

## Data and checkpoints

The benchmark workbooks for `Cas9`, `eSpCas9` and `Cas9_recA` belong in `data/`. Each workbook contains per-sample sequences, activity scores and fixed partition assignments. The genomic split workbook also records the coordinates of the 20-nt protospacer and 423-nt window on reference chromosome `NC_000913.3`. [Source activity data](https://doi.org/10.1093/nar/gky572) · [NCBI reference chromosome](https://www.ncbi.nlm.nih.gov/nuccore/NC_000913.3)

| `--split` | Partitions | Datasets |
| --- | --- | --- |
| `3` or `random3` | Train, validation and test | Cas9, eSpCas9, Cas9(ΔrecA) |
| `4` or `random4` | Train, validation, calibration and test | Cas9, eSpCas9, Cas9(ΔrecA) |
| `genomic` | Train, validation and test with separate chromosome blocks | eSpCas9 |

Unpack the precomputed feature and checkpoint archives separately. Update the corresponding entries in [`config.json`](config.json). The feature directory directly contains the per-sample `<sample_id>.npz` files. The checkpoint directory directly contains the `seed_*.pt` files. Relative paths are interpreted from the directory containing the configuration file.

For eSpCas9, NTv3 and the random three-way split, the relevant entries are

- Features under `datasets.eSpCas9.features.ntv3.423.directory`
- Released checkpoints under `datasets.eSpCas9.splits.random3.weights.ntv3.423.published`

To point to a custom checkpoint directory, add a `trained` entry alongside `published` for the selected split, model and window. By default, `trained` loads checkpoints from the run directory.

The main model uses `--lm ntv3 --window 423`. The following alternative embeddings are configured for eSpCas9.

| `--lm` | Encoding window (nt) | Stored embedding shape |
| --- | ---: | ---: |
| `evo2` | 2,023 | 33 × 4,096 |
| `rna-fm` | 1,000 | 33 × 640 |
| `rnaernie` | 423 | 33 × 768 |
| `ernie-rna` | 1,023 | 33 × 768 |
| `rinalmo-giga` | 3,023 | 33 × 1,280 |

## Train

```bash
python train.py --dataset eSpCas9 --split 3 --lm ntv3 --window 423
```

By default, training uses seeds 43–47 and selects the checkpoint for each seed by validation Spearman correlation. The script writes checkpoints and `validation.json` to `runs/eSpCas9/random3/ntv3_423nt/`. Use `--device` to select a device explicitly and `--config` to use a different configuration file.

## Evaluate

Evaluate the released models on the fixed test set.

```bash
python test.py --dataset eSpCas9 --split 3 --lm ntv3 --window 423 --weights-source published
```

Evaluate the models from a local training run.

```bash
python test.py --dataset eSpCas9 --split 3 --lm ntv3 --window 423 --weights-source trained
```

By default, the script evaluates every available checkpoint and averages their predictions per sample to evaluate the ensemble when multiple checkpoints are available. Add `--weight-seed 43` to evaluate that checkpoint alone. It saves an Excel workbook with Spearman correlation, Pearson correlation and MSE under `results/eSpCas9/random3/ntv3_423nt/`. The `ensemble` row contains the GS-5 result when all five checkpoints are used.

## Reproduce the genomic split experiments

The eSpCas9 genomic split holds out chromosome blocks 3 and 5 for validation and testing, respectively. The `Samples` sheet contains 33,081 training samples, 4,119 validation samples and 4,208 test samples. The `Excluded` sheet records the 57 samples whose 423-nt windows crossed their assigned block boundary.

```bash
python train.py --dataset eSpCas9 --split genomic --lm onehot
python train.py --dataset eSpCas9 --split genomic --lm ntv3 --window 33
python train.py --dataset eSpCas9 --split genomic --lm ntv3 --window 423
```

For each configuration, run `test.py` with the same dataset, split, model and window arguments and set `--weights-source trained` to evaluate the trained checkpoints.

## Repository layout

| File or directory | Contents |
| --- | --- |
| [`train.py`](train.py) | Model training and checkpoint selection |
| [`test.py`](test.py) | Single-model and ensemble evaluation |
| [`model.py`](model.py) | GuideSpan architecture and training loss |
| [`processing.py`](processing.py) | Dataset loading and checks for sample–feature alignment |
| [`config.json`](config.json) | Input paths, window settings and output directories |
| [`requirements.txt`](requirements.txt) | Python dependencies |
| [`data/`](data/) | Benchmark and synthetic example workbooks |

<!-- Add the GuideSpan citation once the bibliographic details are available. -->
