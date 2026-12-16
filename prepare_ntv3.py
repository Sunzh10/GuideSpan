"""Prepare 423-nt GuideSpan inputs for the E. coli K-12 MG1655 reference."""

import argparse
from hashlib import sha256
from pathlib import Path

import numpy as np
import torch
from openpyxl import Workbook

from predict import read_queries


REFERENCE = "NC_000913.3"
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def read_reference(path):
    with path.open(encoding="ascii") as handle:
        header = handle.readline().strip().split()
        sequence = "".join(line.strip() for line in handle).upper()
    if (not header or header[0] != f">{REFERENCE}" or len(sequence) != 4_641_652
            or set(sequence) - set("ACGT")):
        raise ValueError(f"Use the RefSeq FASTA for {REFERENCE} from assembly GCF_000005845.2")
    return sequence


def map_query(row, reference):
    spacer = row["spacer20"]
    genome_length = len(reference) - 422
    expected_strand = row.get("strand")
    expected_start = row.get("protospacer_start_0based")
    if expected_strand not in (None, "+", "-") or (
            expected_start is not None and (type(expected_start) is not int or not 0 <= expected_start < genome_length)):
        raise ValueError(f"{row['sample_id']}: invalid strand or reference start")
    matches = []
    for strand, query, offset in (("+", spacer, 200), ("-", reverse_complement(spacer), 203)):
        if expected_strand is not None and strand != expected_strand:
            continue
        start = reference.find(query)
        while 0 <= start < genome_length:
            left = (start - offset) % genome_length
            window = reference[left:left + 423]
            if strand == "-":
                window = reverse_complement(window)
            local = window[200:233]
            if (local[21:23] == "GG"
                    and expected_start in (None, start)
                    and row.get("context423") in (None, window)
                    and row.get("local33") in (None, local)):
                matches.append((strand, start, local, window))
            start = reference.find(query, start + 1)
    if len(matches) != 1:
        raise ValueError(f"{row['sample_id']}: found {len(matches)} matching sites on {REFERENCE}. "
                         "Check the spacer or specify the strand and zero-based protospacer start.")
    strand, start, local, context = matches[0]
    left = (start - (200 if strand == "+" else 203)) % genome_length
    return {**row, "local33": local, "context423": context, "reference_contig": REFERENCE, "strand": strand,
            "protospacer_start_0based": start, "protospacer_end_exclusive": start + 20,
            "window423_start_0based": left, "window423_end_exclusive": left + 423}


@torch.inference_mode()
def encode_context(context, tokenizer, model, device):
    batch = tokenizer([context], add_special_tokens=False, padding="max_length", max_length=512, return_tensors="pt")
    expected = tokenizer.convert_tokens_to_ids(list(context)) + [tokenizer.pad_token_id] * 89
    if batch["input_ids"].tolist() != [expected]:
        raise ValueError("Unexpected NTv3 nucleotide tokenization or padding")
    hidden = model(**batch.to(device), output_hidden_states=True).hidden_states[-1]
    if tuple(hidden.shape) != (1, 512, 768):
        raise ValueError(f"Expected NTv3_100M_pre output of shape (1, 512, 768), got {tuple(hidden.shape)}")
    result = hidden[0, 200:233].float().cpu().numpy()
    if not np.isfinite(result).all():
        raise FloatingPointError("NTv3 returned non-finite embeddings")
    return result


def extract_features(rows, model_dir, features_dir, device):
    from transformers import AutoModelForMaskedLM, AutoTokenizer

    model_dir = model_dir.resolve(strict=True)
    tokenizer = AutoTokenizer.from_pretrained(model_dir, trust_remote_code=True, local_files_only=True)
    tokenizer.padding_side = "right"
    model = AutoModelForMaskedLM.from_pretrained(
        model_dir, trust_remote_code=True, local_files_only=True
    ).to(device).eval()
    features_dir.mkdir(parents=True, exist_ok=True)
    for row in rows:
        key, context = row["sample_id"], row["context423"]
        embedding = encode_context(context, tokenizer, model, device)
        np.savez_compressed(features_dir / f"{key}.npz", sample_id=key, embedding=embedding,
                            input_length_nt=423, target_start_in_input=200,
                            target_33nt_dna=row["local33"],
                            input_sequence_sha256=sha256(context.encode("ascii")).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Query workbook with a Samples sheet.")
    parser.add_argument("--reference-fasta", type=Path, required=True, help="RefSeq NC_000913.3 genomic FASTA.")
    parser.add_argument("--output", type=Path, required=True, help="Output workbook with sequences and coordinates.")
    parser.add_argument("--ntv3-model-dir", type=Path, help="Local InstaDeepAI/NTv3_100M_pre directory.")
    parser.add_argument("--features-dir", type=Path, help="Output directory for per-sample embeddings.")
    parser.add_argument("--device", default="cuda:0" if torch.cuda.is_available() else "cpu")
    args = parser.parse_args()
    if bool(args.ntv3_model_dir) != bool(args.features_dir):
        parser.error("--ntv3-model-dir and --features-dir must be provided together")
    if args.output.suffix.lower() != ".xlsx" or args.output.resolve() == args.input.resolve():
        parser.error("Set a separate .xlsx output path")

    genome = read_reference(args.reference_fasta)
    reference = genome + genome[:422]
    rows = [map_query(query, reference) for query in read_queries(args.input)]
    if args.ntv3_model_dir:
        extract_features(rows, args.ntv3_model_dir, args.features_dir, args.device)
    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "Samples"
    columns = list(dict.fromkeys(key for row in rows for key in row if key is not None))
    sheet.append(columns)
    for row in rows:
        sheet.append([row.get(key) for key in columns])
    sheet.freeze_panes = "A2"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    workbook.save(args.output)
    print(f"Prepared {len(rows)} reference-matched rows in {args.output}")


if __name__ == "__main__":
    main()
