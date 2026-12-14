"""Evaluate one GuideSpan checkpoint or an ensemble on the fixed test set."""

import argparse
import json

import numpy as np
import torch
from openpyxl import Workbook
from scipy.stats import pearsonr, spearmanr

from model import GuideSpan
from processing import (SPLITS, SampleDataset, load_config, load_samples, make_loader,
                        selection_arguments, target_scaler)


def load_checkpoint(path, benchmark, expected_scaler, device):
    data = torch.load(path, map_location="cpu", weights_only=True)
    required = {"state_dict", "scaler", "dataset", "split"}
    if not isinstance(data, dict) or not required.issubset(data):
        raise ValueError(f"Use a GuideSpan checkpoint from train.py or the released weights: {path}")
    if (data["dataset"], SPLITS.get(str(data["split"]))) != (benchmark.name, benchmark.split):
        raise ValueError(f"The checkpoint and the specified benchmark do not match: {path}")
    features = benchmark.features
    identity = {key: data.get(key) for key in features.identity}
    if all(value is None for value in identity.values()):
        if data["split"] not in (3, 4):
            raise ValueError(f"Missing language-model metadata in checkpoint: {path}")
        identity = {"lm": "ntv3", "encoding_window_nt": 423, "embedding_dim": 768}
    if identity != features.identity:
        raise ValueError(f"Checkpoint features {identity} differ from the selected {features.identity}: {path}")
    scaler = data["scaler"]
    for name in ("mean", "std"):
        if not np.isclose(scaler[name], expected_scaler[name], rtol=1e-6, atol=1e-6):
            raise ValueError(f"The checkpoint's target scaler disagrees with the training partition: {path}")
    model = GuideSpan(features.dimension)
    model.load_state_dict(data["state_dict"])
    return model.to(device).eval(), scaler


@torch.inference_mode()
def predict(model, loader, scaler, device):
    predictions = []
    for one_hot, embedding, _, _ in loader:
        mean, _ = model(one_hot.to(device), embedding.to(device))
        predictions.append(mean.cpu().numpy() * scaler["std"] + scaler["mean"])
    return np.concatenate(predictions).astype(np.float64)


def metrics(observed, prediction):
    if not np.isfinite(prediction).all():
        raise FloatingPointError("Test predictions contain a NaN or Inf")
    defined = np.std(observed) > 1e-10 and np.std(prediction) > 1e-10
    return {"spearman": float(spearmanr(prediction, observed).statistic) if defined else None,
            "pearson": float(pearsonr(prediction, observed).statistic) if defined else None,
            "mse": float(np.mean((prediction - observed) ** 2))}


def checkpoints(directory, seed):
    paths = sorted(directory.glob("seed_*.pt")) if seed is None else [directory / f"seed_{seed}.pt"]
    paths = [path for path in paths if path.is_file()]
    if not paths:
        raise FileNotFoundError(f"No matching checkpoints in {directory}")
    return paths


def evaluate(args):
    benchmark = load_config(args)
    directory = benchmark.published_weights if args.weights_source == "published" else benchmark.trained_weights
    if directory is None:
        raise ValueError("No published weights are configured for this dataset, split and language model")
    paths = checkpoints(directory, args.weight_seed)
    features = benchmark.features
    features.validate_directory()
    rows = load_samples(benchmark)
    scaler = target_scaler(rows)
    dataset = SampleDataset(rows, "test", features, scaler)
    device = torch.device(args.device)
    if device.type == "cpu" and args.dataset == "sample":
        torch.set_num_threads(1)
    loader = make_loader(dataset, 43, False, device)
    observed = np.array([row[4] for row in dataset.rows], dtype=np.float32).astype(np.float64)
    results = {}
    predictions = []
    for path in paths:
        model, model_scaler = load_checkpoint(path, benchmark, scaler, device)
        member = predict(model, loader, model_scaler, device)
        predictions.append(member)
        name = path.name
        if name in results:
            raise ValueError(f"Checkpoint names must be unique: {name}")
        results[name] = metrics(observed, member)
    if len(predictions) > 1:
        results["ensemble"] = metrics(observed, np.stack(predictions).mean(axis=0))

    selection = "all" if args.weight_seed is None else f"seed_{args.weight_seed}"
    output = benchmark.results_dir / f"test_{args.weights_source}_{selection}.xlsx"
    output.parent.mkdir(parents=True, exist_ok=True)
    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "Metrics"
    sheet.append(["Dataset", "Partition scheme", "Language model", "Encoding window (nt)", "Test samples",
                  "Checkpoint", "Spearman", "Pearson", "MSE"])
    for name, values in results.items():
        sheet.append([benchmark.name, benchmark.split, features.lm, features.window or None, len(dataset),
                      name, *values.values()])
    sheet.freeze_panes = "A2"
    workbook.save(output)
    print(json.dumps(results, indent=2, allow_nan=False))
    print(f"Test metrics saved to {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    selection_arguments(parser)
    parser.add_argument("--weights-source", choices=("published", "trained"), default="trained",
                        help="Checkpoint source configured for the selected run.")
    parser.add_argument("--weight-seed", type=int, help="Evaluate one seed. Default: all checkpoints and ensemble.")
    evaluate(parser.parse_args())


if __name__ == "__main__":
    main()
