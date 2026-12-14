"""Read GuideSpan configuration, benchmark samples and aligned cached features."""

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import torch
from openpyxl import load_workbook
from torch.utils.data import DataLoader, Dataset


PROJECT = Path(__file__).resolve().parent
SEEDS = (43, 44, 45, 46, 47)
SPLITS = {"3": "random3", "4": "random4", "random": "random3",
          "random3": "random3", "random4": "random4", "genomic": "genomic"}
LM_NAMES = {"ntv3": "ntv3-100m-pre", "rna-fm": "rnafm", "rnaernie": "rnaernie",
            "ernie-rna": "ernierna", "rinalmo-giga": "rinalmo-giga", "evo2": "evo2"}
EXPECTED_COUNTS = {"Cas9": (40518, 4051, 4053), "eSpCas9": (41465, 4146, 4147),
                   "Cas9_recA": (44199, 4419, 4421)}
SAMPLE_COLUMNS = ("sample_id", "spacer20", "local33", "context423", "score")


@dataclass(frozen=True)
class Features:
    lm: str
    window: int
    dimension: int
    start: int
    directory: Path | None

    @property
    def identity(self):
        return {"lm": self.lm, "encoding_window_nt": self.window, "embedding_dim": self.dimension}

    def validate_directory(self):
        if self.directory is None:
            return
        if not self.directory.is_dir():
            raise FileNotFoundError(f"Set the unpacked {self.lm} feature directory in config.json: {self.directory}")
        meta_path = self.directory / "run_metadata.json"
        if self.lm == "evo2" or (self.lm == "ntv3" and not meta_path.is_file()):
            return
        metadata = json.loads(meta_path.read_text(encoding="utf-8-sig"))
        protocol = metadata.get("protocol", {})
        expected = {"model": LM_NAMES[self.lm], "target_start_in_input": self.start,
                    "hidden_dim": self.dimension}
        if metadata.get("status") != "complete" or any(protocol.get(k) != v for k, v in expected.items()):
            raise ValueError(f"Feature archive metadata does not match {self.identity}: {meta_path}")

    def read(self, sample_id, target):
        if self.directory is None:
            return np.empty((33, 0), dtype=np.float32)
        path = self.directory / f"{sample_id}.npz"
        with np.load(path, allow_pickle=False) as saved:
            if self.lm == "evo2":
                tags = {"sequence": target}
            else:
                tags = {"sample_id": sample_id, "target_33nt_dna": target,
                        "input_length_nt": self.window, "target_start_in_input": self.start}
            if any(key not in saved or saved[key].item() != value for key, value in tags.items()):
                raise ValueError(f"{self.lm} feature record does not match {sample_id}: {path}")
            embedding = saved["embedding"]
        if self.lm == "evo2" and embedding.shape == (1, 33, self.dimension):
            embedding = embedding[0]
        if (embedding.shape != (33, self.dimension) or embedding.dtype.kind != "f"
                or not np.isfinite(embedding).all()):
            raise ValueError(f"Invalid {self.lm} feature matrix for {sample_id}: {path}")
        return embedding.astype(np.float32, copy=False)


@dataclass(frozen=True)
class Benchmark:
    name: str
    split: str
    samples: Path
    features: Features
    run_dir: Path
    results_dir: Path
    published_weights: Path | None
    trained_weights: Path


def selection_arguments(parser):
    parser.add_argument("--config", type=Path, default=PROJECT / "config.json",
                        help="JSON configuration. Paths inside it are relative to its folder.")
    parser.add_argument("--dataset", required=True, help="Dataset key in config.json.")
    parser.add_argument("--split", choices=SPLITS, default="random3",
                        help="Use random3 (3), random4 (4) or genomic. Default: random3.")
    parser.add_argument("--lm", choices=(*LM_NAMES, "onehot"), help="Language model. Default: config default.")
    parser.add_argument("--window", type=int, help="Select a configured encoding length for the language model.")
    parser.add_argument("--device", default="cuda:0" if torch.cuda.is_available() else "cpu",
                        help="PyTorch device. Defaults to the first GPU when available.")


def load_config(args):
    config_path = args.config.resolve()
    data = json.loads(config_path.read_text(encoding="utf-8-sig"))
    split = SPLITS[args.split]
    name = args.dataset
    lm = args.lm or data.get("default_lm", "ntv3")

    def resolve(value):
        return (config_path.parent / value).resolve()

    try:
        dataset = data["datasets"][name]
    except KeyError:
        raise ValueError(f"Dataset {name!r} is not configured in {config_path}") from None
    try:
        fold = dataset["splits"][split]
    except KeyError:
        raise ValueError(f"Split {split!r} is not configured for {name}") from None
    models = fold.get("features", dataset["features"])
    if lm not in models:
        raise ValueError(f"{lm!r} is not configured for {name}/{split}. Available: {', '.join(models)}")
    lengths = models[lm]
    window = args.window if args.window is not None else max(map(int, lengths))
    if str(window) not in lengths:
        raise ValueError(f"No {window}-nt configuration for {name}/{split}/{lm}. Available: {', '.join(lengths)}")
    if split == "genomic" and window > 423:
        raise ValueError("The released genomic split was audited for windows up to 423 nt")
    entry = lengths[str(window)]
    dimension = entry["embedding_dim"]
    start = entry.get("target_start", 0)
    if lm == "onehot":
        if window != 0 or dimension != 0:
            raise ValueError("The one-hot configuration must use window 0 and embedding_dim 0")
        directory = None
    else:
        if (type(dimension) is not int or dimension <= 0 or type(start) is not int
                or not 0 <= start <= window - 33 or lm not in LM_NAMES):
            raise ValueError(f"Invalid feature settings for {name}/{split}/{lm}/{window}")
        directory = resolve(entry["directory"])
    scope = Path(name) / split / (lm if lm == "onehot" else f"{lm}_{window}nt")
    run_dir = resolve(data["runs_dir"]) / scope
    weights = fold.get("weights", {}).get(lm, {}).get(str(window), {})
    return Benchmark(name, split, resolve(fold.get("samples", dataset["samples"])),
                     Features(lm, window, dimension, start, directory), run_dir,
                     resolve(data["results_dir"]) / scope,
                     resolve(weights["published"]) if "published" in weights else None,
                     resolve(weights["trained"]) if "trained" in weights else run_dir)


def load_samples(benchmark):
    split = benchmark.split
    partition = {"random3": "split3", "random4": "split4", "genomic": "split"}[split]
    workbook = load_workbook(benchmark.samples, read_only=True, data_only=True)
    try:
        cells = workbook["Samples"].values
        header = tuple(next(cells))
        columns = [header.index(name) for name in (*SAMPLE_COLUMNS, partition)]
        coordinates = []
        if split == "genomic":
            coordinates = [header.index(name) for name in
                           ("reference_contig", "strand", "protospacer_start_0based",
                            "protospacer_end_exclusive", "window423_start_0based",
                            "window423_end_exclusive", "block")]
        rows = []
        for cells_in_row in cells:
            if not any(value is not None for value in cells_in_row):
                continue
            row = tuple(cells_in_row[i] for i in columns)
            if coordinates:
                validate_block(row[0], row[-1], *(cells_in_row[i] for i in coordinates))
            rows.append(row)
    finally:
        workbook.close()

    allowed = {"train", "validation", "test"}
    if split == "random4":
        allowed.add("calibration")
    seen = set()
    for sample_id, spacer, local, context, score, label in rows:
        if (not isinstance(sample_id, str) or not sample_id or sample_id in {".", ".."}
                or any(c in sample_id for c in "/\\:") or sample_id in seen):
            raise ValueError(f"Invalid or duplicate sample ID: {sample_id!r}")
        seen.add(sample_id)
        if (not all(isinstance(v, str) for v in (spacer, local, context))
                or (len(spacer), len(local), len(context)) != (20, 33, 423)
                or not local.startswith(spacer) or context[200:220] != spacer
                or (split == "genomic" and context[200:233] != local)):
            raise ValueError(f"Invalid local or genomic sequence for {sample_id}")
        if not isinstance(score, (int, float)) or not np.isfinite(score) or label not in allowed:
            raise ValueError(f"Invalid activity score or partition for {sample_id}")

    counts = {label: sum(row[-1] == label for row in rows) for label in allowed}
    if split == "genomic":
        if counts != {"train": 33081, "validation": 4119, "test": 4208}:
            raise ValueError(f"Unexpected genomic split counts: {counts}")
    elif benchmark.name in EXPECTED_COUNTS:
        totals = len(rows), counts["validation"], counts["test"]
        if totals != EXPECTED_COUNTS[benchmark.name] or not all(counts.values()):
            raise ValueError(f"Unexpected sample or partition counts: {benchmark.samples}")
    return rows


def validate_block(sample_id, partition, reference, strand, spacer_start, spacer_end, start, end, block):
    if (reference != "NC_000913.3" or strand not in {"+", "-"}
            or not all(type(value) is int for value in (spacer_start, spacer_end, start, end, block))
            or not 1 <= block <= 10):
        raise ValueError(f"Invalid reference coordinates for {sample_id}")
    left, right = (block - 1) * 4641652 // 10, block * 4641652 // 10
    expected = {3: "validation", 5: "test"}.get(block, "train")
    offset = 200 if strand == "+" else 203
    if (partition != expected or spacer_end != spacer_start + 20 or start != spacer_start - offset
            or end != start + 423 or not left <= start < end <= right):
        raise ValueError(f"The 423-nt window or partition disagrees with genomic block {block} for {sample_id}")


def target_scaler(rows):
    train = np.asarray([row[4] for row in rows if row[5] == "train"], dtype=np.float32)
    if not train.size or not np.isfinite(train).all() or train.std() <= 0:
        raise ValueError("Training labels must have a positive finite standard deviation")
    return {"mean": float(train.mean()), "std": float(train.std(ddof=0))}


class SampleDataset(Dataset):
    def __init__(self, rows, partition, features, scaler):
        self.rows = [row for row in rows if row[5] == partition]
        self.features = features
        self.scaler = scaler
        if not self.rows:
            raise ValueError(f"The {partition} partition is empty")
        if features.directory is not None:
            missing = [row[0] for row in self.rows if not (features.directory / f"{row[0]}.npz").is_file()]
            if missing:
                raise FileNotFoundError(f"Missing {len(missing)} {partition} feature files in "
                                        f"{features.directory}. First sample: {missing[0]}")
        self.one_hot = []
        for sample_id, _, local, *_ in self.rows:
            bases = np.asarray(list(local), dtype="S1")
            matrix = bases[:, None] == np.array([b"A", b"C", b"G", b"T"])
            if not matrix.any(axis=1).all():
                raise ValueError(f"Invalid nucleotide in the one-hot input for {sample_id}")
            self.one_hot.append(matrix.astype(np.float32))

    def __len__(self):
        return len(self.rows)

    def __getitem__(self, index):
        sample_id, _, _, context, score, _ = self.rows[index]
        embedding = self.features.read(sample_id, context[200:233])
        observed = np.float32(score)
        standardized = np.float32((float(observed) - self.scaler["mean"]) / self.scaler["std"])
        return self.one_hot[index], embedding, standardized, observed


def make_loader(dataset, seed, shuffle, device):
    return DataLoader(dataset, batch_size=64, shuffle=shuffle,
                      generator=torch.Generator().manual_seed(seed), num_workers=0,
                      pin_memory=device.type == "cuda")
