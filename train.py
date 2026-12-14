"""Train GuideSpan and select each checkpoint by validation Spearman."""

import argparse
import json
import math
import os
import random

os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")

import numpy as np
import torch
from scipy.stats import spearmanr

from model import GuideSpan, heteroscedastic_loss, reset_paired_modules
from processing import (SEEDS, SampleDataset, load_config, load_samples, make_loader,
                        selection_arguments, target_scaler)


PATIENCE = 5


def set_seed(seed):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    torch.use_deterministic_algorithms(True)


@torch.inference_mode()
def validation_spearman(model, loader, device):
    model.eval()
    means, scaled_targets = [], []
    for sequence, embedding, standardized, _ in loader:
        mean, _ = model(sequence.to(device), embedding.to(device))
        means.append(mean.cpu().numpy())
        scaled_targets.append(standardized.numpy())
    prediction, target = np.concatenate(means), np.concatenate(scaled_targets)
    if not np.isfinite(prediction).all():
        raise FloatingPointError("Validation predictions contain a NaN or Inf")
    if np.std(prediction) <= 1e-10 or np.std(target) <= 1e-10:
        return None
    return float(spearmanr(prediction, target).statistic)


def train_member(seed, loaders, epochs, device, embedding_dim):
    set_seed(seed)
    model = GuideSpan(embedding_dim)
    reset_paired_modules(model, seed)
    set_seed(seed)
    model.to(device)
    optimizer = torch.optim.Adam(model.parameters(), lr=1e-3)
    best_score, best_epoch, best_state = -math.inf, None, None
    stale = 0
    decayed = False
    history = []
    for epoch in range(1, epochs + 1):
        model.train()
        batch_loss = 0.0
        for sequence, embedding, target, _ in loaders["train"]:
            optimizer.zero_grad(set_to_none=True)
            mean, raw_scale = model(sequence.to(device), embedding.to(device))
            loss = heteroscedastic_loss(mean, raw_scale, target.to(device))
            if not torch.isfinite(loss):
                raise FloatingPointError(f"Non-finite training loss at epoch {epoch}")
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0, error_if_nonfinite=True)
            optimizer.step()
            batch_loss += float(loss.detach()) * len(sequence)

        score = validation_spearman(model, loaders["validation"], device)
        history.append({"epoch": epoch, "train_loss": batch_loss / len(loaders["train"].dataset),
                        "validation_spearman": score, "learning_rate": optimizer.param_groups[0]["lr"]})
        score_text = f"{score:.5f}" if score is not None else "undefined"
        print(f"seed {seed} | epoch {epoch:03d} | validation Spearman {score_text}", flush=True)
        if score is not None and score > best_score:
            best_score, best_epoch = score, epoch
            best_state = {name: value.detach().cpu().clone() for name, value in model.state_dict().items()}
            stale = 0
        else:
            stale += 1
        if stale == PATIENCE:
            if decayed:
                break
            for group in optimizer.param_groups:
                group["lr"] *= 0.1
            decayed = True
            stale = 0

    if best_state is None:
        raise RuntimeError(f"No checkpoint had a defined validation Spearman for seed {seed}")
    return best_state, best_epoch, best_score, history


def train(args):
    benchmark = load_config(args)
    features = benchmark.features
    features.validate_directory()
    rows = load_samples(benchmark)
    scaler = target_scaler(rows)
    datasets = {partition: SampleDataset(rows, partition, features, scaler)
                for partition in ("train", "validation")}
    device = torch.device(args.device)
    if device.type == "cpu" and args.dataset == "sample":
        torch.set_num_threads(1)
    output = benchmark.run_dir
    if output.exists() and any(output.iterdir()):
        raise FileExistsError(f"Run directory is occupied. Use a new runs_dir in config.json: {output}")
    output.mkdir(parents=True, exist_ok=True)
    seeds = args.seeds or ((43,) if args.dataset == "sample" else SEEDS)
    epochs = args.epochs if args.epochs is not None else (1 if args.dataset == "sample" else 100)
    identity = {"model": "GuideSpan", "dataset": benchmark.name, "split": benchmark.split,
                **features.identity}
    results = {**identity,
               "seeds": list(seeds), "epochs": epochs,
               "torch": str(torch.__version__), "device": str(device), "scaler": scaler,
               "members": []}
    for seed in seeds:
        loaders = {split: make_loader(data, seed, split == "train", device) for split, data in datasets.items()}
        state, best_epoch, best_score, history = train_member(seed, loaders, epochs, device, features.dimension)
        torch.save({**identity, "state_dict": state, "scaler": scaler, "seed": seed, "best_epoch": best_epoch},
                   output / f"seed_{seed}.pt")
        results["members"].append({"seed": seed, "best_epoch": best_epoch,
                                   "validation_spearman": best_score, "history": history})
    (output / "validation.json").write_text(json.dumps(results, indent=2, allow_nan=False), encoding="utf-8")
    print(f"Checkpoints and validation results saved to {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    selection_arguments(parser)
    parser.add_argument("--seeds", type=int, nargs="+", help="Training seeds. Default: 43–47, or 43 for sample.")
    parser.add_argument("--epochs", type=int, help="Maximum epochs per seed. Default: 100, or 1 for sample.")
    args = parser.parse_args()
    if args.epochs is not None and args.epochs < 1:
        parser.error("--epochs must be positive")
    if args.seeds and len(set(args.seeds)) != len(args.seeds):
        parser.error("--seeds must contain unique values")
    train(args)


if __name__ == "__main__":
    main()
