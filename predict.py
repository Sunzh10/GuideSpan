"""Predict per-sample GuideSpan scores and uncertainty."""

import argparse
from collections import defaultdict
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

import numpy as np
import torch
from openpyxl import Workbook, load_workbook

from model import prediction_variance
from processing import SampleDataset, load_config, load_samples, make_loader, selection_arguments, target_scaler
from test import checkpoints, load_checkpoint, metrics


def read_queries(path):
    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        records = workbook["Samples"].values
        header = next(records, ())
        if not {"sample_id", "spacer20"}.issubset(header):
            raise ValueError("The Samples sheet must contain sample_id and spacer20")
        queries = [dict(zip(header, row)) for row in records if any(value is not None for value in row)]
    finally:
        workbook.close()
    if not queries:
        raise ValueError("The Samples sheet is empty")
    seen = set()
    for row in queries:
        key = row["sample_id"]
        if (not isinstance(key, str) or not key.strip() or key in {".", ".."} or key in seen
                or any(c in key for c in "/\\:")):
            raise ValueError(f"Invalid or duplicate query ID: {key!r}")
        seen.add(key)
        for name, length in (("spacer20", 20), ("local33", 33), ("context423", 423)):
            value = row.get(name)
            if value is None and name != "spacer20":
                continue
            if not isinstance(value, str) or len(value) != length or set(value.upper()) - set("ACGT"):
                raise ValueError(f"{key}: expected {length} DNA bases in {name}")
            row[name] = value.upper()
        spacer, local, context = row["spacer20"], row.get("local33"), row.get("context423")
        if (local is not None and not local.startswith(spacer)) or (
                context is not None and context[200:220] != spacer):
            raise ValueError(f"{key}: the provided sequence windows disagree with spacer20")
    return queries


def plan_records(queries, rows, custom_features):
    by_spacer = defaultdict(list)
    for row in rows:
        by_spacer[row[1]].append(row)
    records = []
    for query in queries:
        key, spacer = query["sample_id"], query["spacer20"]
        local, context = query.get("local33"), query.get("context423")
        archive_id = query.get("archive_sample_id")
        matches = [
            row for row in by_spacer[spacer]
            if (archive_id is None or archive_id == row[0])
            and (local is None or local == row[2])
            and (context is None or context == row[3])
        ]
        if len(matches) == 1:
            row = matches[0]
            records.append((key, row[0], row, False))
            continue
        if len(matches) > 1:
            raise ValueError(f"{key}: multiple archived matches. Specify archive_sample_id or context423.")
        if archive_id is not None:
            raise ValueError(f"{key}: archive_sample_id does not match the supplied sequence")
        if not custom_features or context is None:
            raise ValueError(f"{key}: no archived match. Provide context423 and --features-dir.")
        if local is not None and local != context[200:233]:
            raise ValueError(f"{key}: for a new input, local33 must match context423[200:233]")
        path = custom_features.directory / f"{key}.npz"
        with np.load(path, allow_pickle=False) as saved:
            expected = sha256(context.encode("ascii")).hexdigest()
            if ("input_sequence_sha256" not in saved
                    or saved["input_sequence_sha256"].item() != expected):
                raise ValueError(f"{key}: the cached embedding does not identify the supplied context423")
        records.append((key, None, (key, spacer, context[200:233], context, 0.0, "test"), True))
    return records


@torch.inference_mode()
def predict_member(model, batches, scaler, device, count):
    scores, variances = np.empty(count), np.empty(count)
    for positions, loader in batches:
        offset = 0
        for one_hot, embedding, _, _ in loader:
            mean, raw_scale = model(one_hot.to(device), embedding.to(device))
            indices = positions[offset:offset + len(mean)]
            scores[indices] = mean.cpu().numpy() * scaler["std"] + scaler["mean"]
            variances[indices] = (prediction_variance(raw_scale) * scaler["std"] ** 2).cpu().numpy()
            offset += len(mean)
    if not np.isfinite(scores).all() or not np.isfinite(variances).all():
        raise FloatingPointError("Non-finite prediction or uncertainty")
    return scores, variances


def run(args):
    benchmark = load_config(args)
    features = benchmark.features
    rows = load_samples(benchmark)
    scaler = target_scaler(rows)
    weight_dir = benchmark.published_weights if args.weights_source == "published" else benchmark.trained_weights
    if weight_dir is None:
        raise ValueError("No released weights are configured for this selection")
    paths = checkpoints(weight_dir, args.weight_seed)
    suffix = "all" if args.weight_seed is None else f"seed_{args.weight_seed}"
    output = args.output or benchmark.results_dir / f"predictions_{args.weights_source}_{suffix}.xlsx"
    if output.suffix.lower() != ".xlsx" or output.resolve() in {
            benchmark.samples.resolve(), args.input.resolve() if args.input else None}:
        raise ValueError("Set a separate .xlsx output path")

    device = torch.device(args.device)
    if device.type == "cpu" and benchmark.name == "sample":
        torch.set_num_threads(1)
    custom = replace(features, directory=args.features_dir.resolve()) if args.features_dir else None
    if custom is not None and (features.lm, features.window) != ("ntv3", 423):
        raise ValueError("--features-dir expects NTv3 embeddings from 423-nt inputs")
    if args.input:
        records = plan_records(read_queries(args.input), rows, custom)
    else:
        records = [(row[0], row[0], row, False) for row in rows if row[5] == "test"]
    if not records:
        raise ValueError("The test partition is empty")

    groups = defaultdict(list)
    for index, (_, _, row, novel) in enumerate(records):
        groups[novel].append((index, (*row[:5], "test")))
    batches = []
    for novel, group in groups.items():
        selected = custom if novel else features
        selected.validate_directory()
        positions, selected_rows = zip(*group)
        loader = make_loader(SampleDataset(selected_rows, "test", selected, scaler), 43, False, device)
        batches.append((np.asarray(positions), loader))

    predictions, variances = [], []
    for path in paths:
        model, model_scaler = load_checkpoint(path, benchmark, scaler, device)
        mean, variance = predict_member(model, batches, model_scaler, device, len(records))
        predictions.append(mean)
        variances.append(variance)
    average = np.mean(predictions, axis=0)
    aleatoric = np.mean(variances, axis=0)
    epistemic = np.var(predictions, axis=0)

    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "Predictions"
    columns = ["sample_id", "archive_sample_id", "predicted_score", "aleatoric_sd",
               "epistemic_sd", "total_sd", "members"]
    sheet.append(columns if args.input else [*columns, "observed_score"])
    for i, (key, archive_id, row, _) in enumerate(records):
        values = [key, archive_id, float(average[i]), float(np.sqrt(aleatoric[i])),
                  float(np.sqrt(epistemic[i])), float(np.sqrt(aleatoric[i] + epistemic[i])), len(paths)]
        sheet.append(values if args.input else [*values, row[4]])
    sheet.freeze_panes = "A2"
    if not args.input:
        observed = np.asarray([record[2][4] for record in records], dtype=np.float32).astype(np.float64)
        summary = workbook.create_sheet("Metrics")
        summary.append(["Checkpoint", "Test samples", "Spearman", "Pearson", "MSE"])
        for path, scores in zip(paths, predictions):
            summary.append([path.name, len(records), *metrics(observed, scores).values()])
        if len(paths) > 1:
            summary.append(["ensemble", len(records), *metrics(observed, average).values()])
    output.parent.mkdir(parents=True, exist_ok=True)
    workbook.save(output)
    print(f"Saved {len(records)} predictions from {len(paths)} checkpoint(s) to {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    selection_arguments(parser)
    parser.add_argument("--input", type=Path, help="Custom .xlsx file. Omit to predict the fixed test set.")
    parser.add_argument("--output", type=Path, help="Output .xlsx file. Defaults to the configured results directory.")
    parser.add_argument("--features-dir", type=Path, help="NPZ directory for custom rows without an archived match.")
    parser.add_argument("--weights-source", choices=("published", "trained"), default="published")
    parser.add_argument("--weight-seed", type=int, help="Evaluate one seed. Defaults to all available checkpoints.")
    run(parser.parse_args())


if __name__ == "__main__":
    main()
