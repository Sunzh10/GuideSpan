# GuideSpan

GuideSpan predicts on-target sgRNA activity and estimates prediction uncertainty on *Escherichia coli* K-12 benchmarks. The main model combines a 33-nt one-hot input with NTv3 embeddings at the same 33 target-site positions.

<p align="center">
  <a href="data/Figure1.png">
    <img src="data/Figure1.png" alt="GuideSpan workflow for context-aware sgRNA activity prediction and uncertainty estimation" width="920">
  </a>
</p>

## 0. Requirements

The archived GuideSpan runs used the following versions.

```text
Python 3.12
PyTorch 2.7.1
```

Install the dependencies in your Python environment.

```bash
python -m pip install -r requirements.txt
```

For GPU support, choose a [PyTorch build compatible with your CUDA setup](https://pytorch.org/get-started/locally/).

Precomputed embeddings require only the dependencies above. Generating new NTv3 embeddings also requires transformers, accelerate and a local copy of the [NTv3-100M checkpoint](https://huggingface.co/InstaDeepAI/NTv3_100M_pre).

## 1. Command-line options

```text
python predict.py [options]
python test.py [options]
python train.py [options]
python prepare_ntv3.py [options]
```

| Script | Purpose |
| --- | --- |
| `predict.py` | Predict individual scores and uncertainties. Include performance metrics for the fixed test set. |
| `test.py` | Report test metrics only. |
| `train.py` | Train a model and save checkpoints. |
| `prepare_ntv3.py` | Prepare sequence windows and optional NTv3 embeddings. |

[Required arguments by task](#required-arguments-by-task)

### Dataset and model

These options apply to predict.py, test.py and train.py.

```text
--dataset NAME
```

**Required.** Select a key under datasets in the configuration file. The supplied keys are Cas9, eSpCas9, Cas9_recA and sample. The last one selects the bundled synthetic dataset.

```text
--config PATH.json
```

**Optional.** Use a different configuration file. The default is [config.json](config.json) beside the scripts. Relative paths inside the JSON file start from its directory. Relative paths supplied on the command line start from the current working directory.

```text
--split {3,4,random,random3,random4,genomic}
```

The default is random3.

| Split | Accepted values | Partitions |
| --- | --- | --- |
| Three-way | 3, random, random3 | Training, validation and test |
| Four-way | 4, random4 | Training, validation, calibration and test |
| Genomic blocks | genomic | Training, validation and test for eSpCas9 |

```text
--lm {ntv3,evo2,rna-fm,rnaernie,ernie-rna,rinalmo-giga,onehot}
```

The default_lm setting in the configuration file selects ntv3 by default. Choose a model configured for the selected dataset and split. The onehot baseline uses only the local sequence. See [available feature archives](#precomputed-features-and-released-weights).

```text
--window NT
```

By default, GuideSpan selects the largest encoding window configured for the model and split. For NTv3, this is 423 nt. The window specifies how many nucleotides the language model encodes. GuideSpan retains 33 positions. Omit this option for onehot.

### Device and help

All four scripts accept the following options.

```text
--device DEVICE
```

The default device is cuda:0 when CUDA is available and cpu otherwise. Select cpu or a specific CUDA device such as cuda:1.

```text
-h, --help
```

Print the options accepted by the selected script and exit.

### Checkpoints for prediction and evaluation

These options apply to predict.py and test.py.

```text
--weights-source {published,trained}
```

The two scripts use different default checkpoint sources. Select the same source to compare their results.

| Source | Default for | Checkpoint location |
| --- | --- | --- |
| `published` | `predict.py` | `datasets.<dataset>.splits.<split>.weights.<lm>.<window>.published` |
| `trained` | `test.py` | The run directory, unless the configuration specifies a separate trained directory alongside published. |

```text
--weight-seed INTEGER
```

**Optional.** Select one checkpoint, such as seed_43.pt for seed 43. By default, both scripts load all available seed_\*.pt files in the selected directory. With multiple checkpoints, the ensemble score is the mean prediction for each sample.

### Input and output files

The following three options apply to predict.py and prepare_ntv3.py. Their roles differ between scripts.

```text
--input PATH.xlsx
```

**Prediction** accepts a custom workbook or uses the fixed test set when this option is omitted. **Preparation** requires a workbook. Use a sheet named Samples with one row per query.

| Column | When to include it |
| --- | --- |
| `sample_id` | Required. A unique text identifier for the query. |
| `spacer20` | Required. The 20-nt DNA sequence in target orientation. |
| `archive_sample_id` | Optional for custom prediction. If several records match, enter the sample_id of the intended benchmark row. |
| `local33` | Optional. The corresponding 33-nt target-site sequence. |
| `context423` | Required for prediction when a query has no archive match. Can also distinguish archived records. |

```text
--output PATH.xlsx
```

**Prediction** accepts an optional output path. **Preparation** requires a separate output workbook for the sequences and coordinates. Use a different filename from the input workbook.

The following filenames are relative to the configured results directory. Only predict.py accepts an output path override.

| Setting | Value |
| --- | --- |
| Default subdirectory | `<dataset>/<split>/<lm>_<window>nt/` |
| One-hot subdirectory | `<dataset>/<split>/onehot/` |
| Prediction filename | `predictions_<source>_<selection>.xlsx` |
| Metrics-only filename | `test_<source>_<selection>.xlsx` |
| Source | published or trained |
| Selection | `all or seed_<number>` |

| Sheet | Contents |
| --- | --- |
| `Predictions` | One row per sample. The columns are described below. |
| `Metrics` | Test sample count, Spearman correlation, Pearson correlation and MSE for each checkpoint and, when multiple checkpoints are loaded, the ensemble. |

| Prediction column | Meaning |
| --- | --- |
| `sample_id` | Identifier supplied by the user or read from the test set. |
| `archive_sample_id` | Identifier of the matching benchmark record, blank for a new query. |
| `predicted_score` | Mean predicted activity across the selected checkpoints. |
| `aleatoric_sd` | Estimated standard deviation associated with observation noise. |
| `epistemic_sd` | Standard deviation of the checkpoint predictions. This is zero for a single checkpoint. |
| `total_sd` | Square root of the sum of the two variance estimates. |
| `members` | Number of checkpoints used. |
| `observed_score` | Measured activity, included only for the fixed test set. |

Custom prediction produces only the Predictions sheet. Fixed test prediction produces both sheets. Standard deviations are reported in the original activity units. Calibrated prediction intervals require a separate calibration step.

```text
--features-dir DIRECTORY
```

**Prediction** reads new NTv3 feature files from this directory for queries without an archive match. **Preparation** writes one &lt;sample_id&gt;.npz file per query here when generating embeddings. Archived features are read from the configuration file.

### Reference and feature preparation

These two options apply only to prepare_ntv3.py.

```text
--reference-fasta PATH.fna
```

**Required.** Path to the uncompressed reference FASTA for NC_000913.3. Archived predictions with precomputed embeddings do not require this file.

```text
--ntv3-model-dir DIRECTORY
```

**Required for embedding generation.** Select the local pretrained NTv3 directory and provide --features-dir as the destination. Omit both options to prepare only the sequence and coordinate workbook.

### Training

These two options apply only to train.py.

```text
--seeds INTEGER [INTEGER ...]
```

**Default** 43, 44, 45, 46 and 47 for benchmark runs, or 43 for sample. Supply distinct integers separated by spaces. Training saves one checkpoint per seed.

```text
--epochs INTEGER
```

**Default** up to 100 epochs per seed, or one epoch for sample. Supply a positive integer to change the limit.

### Paths in the configuration file

| Setting | Purpose |
| --- | --- |
| `datasets.<dataset>.samples` | Workbook with measured scores and partition assignments. Training and fixed test evaluation read this file directly. Custom prediction also uses it for archive lookup and score scaling. |
| `datasets.<dataset>.features.<lm>.<window>.directory` | Directory containing the unpacked feature files. The genomic split uses its own samples and features entries under datasets.eSpCas9.splits.genomic. |
| `runs_dir` | Training output root. Each run saves seed_\*.pt and validation.json with the best epoch, validation Spearman correlation and training history. Choose a new output root to repeat a run if its directory is occupied. |
| `results_dir` | Default output root for predictions and test metrics. |

### Model inputs

| Model branch | Input stored or constructed |
| --- | --- |
| Local sequence | A 33-nt DNA string containing the protospacer, PAM and 10 nt immediately downstream of the PAM. The loader converts it to a 33 × 4 one-hot matrix. |
| Language model | `One <sample_id>.npz file per input. The main model uses 33 × 768 embeddings obtained at the same positions after NTv3 encodes the 423-nt window.` |

Each NTv3 cache file contains the following fields.

```text
embedding
sample_id
target_33nt_dna
input_length_nt
target_start_in_input
```

For new queries, the loader also checks input_sequence_sha256 against the supplied context. Keep run_metadata.json with the archive if provided.

### Required arguments by task

The table assumes the supplied defaults. A dataset still needs the corresponding workbook, features and, for evaluation, checkpoints. If your dataset is registered in a separate JSON file, also pass --config.

| Task | Script | Arguments to supply |
| --- | --- | --- |
| Predict the fixed test set with released weights | `predict.py` | --dataset only. Omit --input to include test metrics. |
| Predict queries that match the archive | `predict.py` | --dataset, --input |
| Predict queries with new NTv3 features | `predict.py` | --dataset, --input, --features-dir |
| Predict with locally trained weights | `predict.py` | Add --weights-source trained to the relevant prediction command. |
| Report test metrics only | `test.py` | --dataset for trained weights. Add --weights-source published for released weights. |
| Train on a configured dataset | `train.py` | `--dataset` |
| Prepare a workbook of sequences and coordinates | `prepare_ntv3.py` | --input, --reference-fasta, --output |
| Prepare the workbook and generate embeddings | `prepare_ntv3.py` | The same three arguments plus --ntv3-model-dir and --features-dir |

## 2. Usage examples

### Check the installation on CPU

The bundled synthetic dataset includes its own features. This example trains one model for one epoch, then evaluates the saved checkpoint. It requires no external downloads after installation.

```bash
python train.py --dataset sample --device cpu
python predict.py --dataset sample --weights-source trained --device cpu
```

With the supplied configuration, check results/sample/random3/ntv3_423nt/predictions_trained_all.xlsx for the Predictions and Metrics sheets.

### Evaluate the fixed test set

Once the [released weights and precomputed features](#precomputed-features-and-released-weights) are in place, use the default settings to evaluate the eSpCas9 three-way split.

```bash
python predict.py --dataset eSpCas9
```

This writes per-sample predictions and metrics to results/eSpCas9/random3/ntv3_423nt/predictions_published_all.xlsx. To save only the metrics, explicitly select the released weights in test.py.

```bash
python test.py --dataset eSpCas9 --weights-source published
```

### Predict your own sequences with the released weights

Create an .xlsx workbook with a sheet named Samples. Add one row per query with a unique text sample_id and the target-oriented DNA sequence in spacer20. Choose the released checkpoint and archived features for the benchmark that corresponds to the model you want to use.

```bash
python predict.py --dataset eSpCas9 --input my_guides.xlsx --output my_predictions.xlsx
```

GuideSpan first looks for the 20-nt sequence in the selected benchmark workbook. For a unique match, it reuses the archived 33-nt input and cached embedding. If more than one archived row matches, provide its archive_sample_id or the exact context423 to distinguish the records.

For a query absent from the archive, use [prepare_ntv3.py](prepare_ntv3.py) to match it on both strands of the MG1655 reference chromosome NC_000913.3. For multiple reference matches, supply the 0-based protospacer_start_0based and strand in the query workbook. The script checks for an NGG PAM, extracts and orients the 423-nt window, and generates NTv3 features for the same 33 positions. Download and extract the RefSeq FASTA for assembly GCF_000005845.2. [NCBI MG1655 reference assembly](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000005845.2/)

```bash
python prepare_ntv3.py --input new_guides.xlsx --reference-fasta reference/GCF_000005845.2_ASM584v2_genomic.fna --ntv3-model-dir models/NTv3_100M_pre --output new_guides_prepared.xlsx --features-dir features/new_guides
python predict.py --dataset eSpCas9 --input new_guides_prepared.xlsx --features-dir features/new_guides --output new_predictions.xlsx
```

Use prepare_ntv3.py on the rows that need new features. To predict archived and new queries together, combine the original archived queries and the prepared new rows in one Samples sheet and pass the new feature directory to predict.py. The model reports predictions on the activity scale stored with the checkpoint. Evaluation against measured activity uses a labeled test set.

### Train a new model on your own labeled data

Prepare an Excel workbook containing a worksheet named Samples. For three-way training with NTv3, include the following columns.

| Column | Required content |
| --- | --- |
| sample_id | A unique text identifier for each sample. |
| spacer20 | The 20-nt protospacer DNA sequence in target orientation. |
| local33 | The 20-nt protospacer, 3-nt PAM and 10 nt immediately downstream of the PAM. |
| context423 | The 423-nt genomic window in target orientation, including 200 nt on each side of the protospacer–PAM segment. |
| score | A numeric experimentally measured activity value. |
| split3 | The assigned partition, using exactly train, validation or test. |

Provide one matching NTv3 feature file per sample. Its filename must be the sample identifier with the .npz extension.

For sequences from the MG1655 reference chromosome NC_000913.3, the preparation script can generate the sequence windows and embeddings. Include the measured scores and partition assignments in the input workbook so that they are retained in the prepared workbook. Assign the partitions yourself before training. The preparation script does not create activity labels or split assignments.

Copy [config.json](config.json) as my_config.json. Add a new key under datasets for your data and set its sample workbook, feature directory and split. For example, the datasets.my_data value can contain the following.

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
python train.py --config my_config.json --dataset my_data
python predict.py --config my_config.json --dataset my_data --weights-source trained
```

Training fits the score scaler on the training rows and selects the best checkpoint for each seed by validation Spearman correlation. The test rows supply the final performance estimate.

### Reproduce the genomic split experiments

The following commands train the three eSpCas9 configurations on the genomic split.

```bash
python train.py --dataset eSpCas9 --split genomic --lm onehot
python train.py --dataset eSpCas9 --split genomic --lm ntv3 --window 33
python train.py --dataset eSpCas9 --split genomic --lm ntv3 --window 423
```

Use the same selection in predict.py with --weights-source trained to evaluate each run.

## 3. Data and checkpoints

### Benchmark datasets and partitions

The benchmark workbooks contain the original activity scores and the fixed per-sample assignments derived from the study by Guo et al. [Source study and data](https://pubmed.ncbi.nlm.nih.gov/29982721/)

| Split | Workbook and assignment column | Partitions |
| --- | --- | --- |
| 3 or random3 | `data/<dataset>.xlsx, split3` | Training, validation and test |
| 4 or random4 | `data/<dataset>.xlsx, split4` | Training, validation, calibration and test |
| `genomic` | data/eSpCas9_genomic_split.xlsx, split | Training, validation and test by chromosome block |

The genomic split uses block 3 for validation and block 5 for testing. The workbook has 33,081 training, 4,119 validation and 4,208 test samples, plus 57 excluded samples whose 423-nt windows crossed their assigned block boundary. Coordinates use zero-based starts and exclusive ends on NC_000913.3. Context extraction uses the NCBI reference FASTA directly. [Reference genome](https://www.ncbi.nlm.nih.gov/bioproject/57779)

### Precomputed features and released weights

**Zenodo record** · [10.5281/zenodo.24996172](https://doi.org/10.5281/zenodo.24996172)

Extract the feature archive under features/. In [config.json](config.json), set the appropriate directory to the folder that directly contains the per-sample NPZ files.

| eSpCas9 setting | Configuration key or example path |
| --- | --- |
| Random splits | datasets.eSpCas9.features.ntv3.423.directory |
| Genomic split | datasets.eSpCas9.splits.genomic.features.ntv3.423.directory |
| Example feature folder | features/eSpCas9/ntv3-100m-pre_context423_target33 |

Place the released weights in the configured published directories. For example, the eSpCas9 random three-way baseline expects weights/eSpCas9/split3/ to contain the released seed_\*.pt files.

| `--lm` | Encoding window (nt) | Stored embedding shape |
| --- | ---: | ---: |
| `ntv3` | 423 | 33 × 768 |
| `evo2` | 2,023 | 33 × 4,096 |
| `rna-fm` | 1,000 | 33 × 640 |
| `rnaernie` | 423 | 33 × 768 |
| `ernie-rna` | 1,023 | 33 × 768 |
| `rinalmo-giga` | 3,023 | 33 × 1,280 |

All windows are oriented from 5′ to 3′ along the target sequence, with the protospacer followed by the PAM. Upstream and downstream lengths below are measured relative to the 23-nt protospacer–PAM segment. Downstream flanks exclude the PAM itself.

- **NTv3** uses 423 nt = 200 nt upstream + 20 nt protospacer + 3 nt PAM + 200 nt downstream.
- **Evo2** uses 2,023 nt = 1,000 nt upstream + 20 nt protospacer + 3 nt PAM + 1,000 nt downstream.
- **RNA-FM** uses 1,000 nt = 488 nt upstream + 20 nt protospacer + 3 nt PAM + 489 nt downstream.
- **RNAErnie** uses 423 nt = 200 nt upstream + 20 nt protospacer + 3 nt PAM + 200 nt downstream.
- **ERNIE-RNA** uses 1,023 nt = 500 nt upstream + 20 nt protospacer + 3 nt PAM + 500 nt downstream.
- **RiNALMo-giga** uses 3,023 nt = 1,500 nt upstream + 20 nt protospacer + 3 nt PAM + 1,500 nt downstream.

Each feature archive retains embeddings for the same 33 nt = 20 nt protospacer + 3 nt PAM + 10 nt immediately downstream of the PAM. The Evo2 features were already cropped to these 33 positions during extraction. All fusion configurations use this same 33-nt sequence for the one-hot branch, regardless of the language model encoding window. For NTv3, padding the token input to 512 positions does not extend the 423-nt genomic window.

The five alternative language models are configured for eSpCas9. The genomic split also supports the eSpCas9 one-hot baseline via --lm onehot and local NTv3 embeddings via --lm ntv3 --window 33.

## 4. Citations

- Guo, J. et al. Improved sgRNA design in bacteria via genome-wide activity profiling. *Nucleic Acids Research* 46, 7052–7069 (2018). [DOI](https://doi.org/10.1093/nar/gky572)
- Nucleotide Transformer v3. A multispecies foundation model for genome function prediction, gene annotation and sequence design. [Preprint](https://www.biorxiv.org/content/10.64898/2025.12.22.695963v2) · [NTv3-100M model checkpoint](https://huggingface.co/InstaDeepAI/NTv3_100M_pre)
- Paszke, A. et al. PyTorch: An Imperative Style, High-Performance Deep Learning Library. *Advances in Neural Information Processing Systems* 32 (2019). [Paper](https://proceedings.neurips.cc/paper_files/paper/2019/hash/bdbca288fee7f92f2bfa9f7012727740-Abstract.html)
- Virtanen, P. et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nature Methods* 17, 261–272 (2020). [DOI](https://doi.org/10.1038/s41592-019-0686-2)

## 5. How to cite GuideSpan

<!-- GuideSpan manuscript URL and citation will be added here. -->
