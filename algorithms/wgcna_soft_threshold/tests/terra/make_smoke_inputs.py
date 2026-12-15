#!/usr/bin/env python3
"""Write synthetic methylation, donor covariates, and Terra smoke-test inputs."""

import argparse
import csv
import json
from pathlib import Path
import random


BED_NAME = "methylation.bed"
COVARIATES_NAME = "covariates.tsv"
INPUTS_NAME = "wgcna-smoke.inputs.json"
WORKFLOW = "WgcnaSoftThreshold"


def write_fixture(directory):
    directory.mkdir(parents=True, exist_ok=True)
    rng = random.Random(19)
    donors = [f"{index:04d}" for index in range(1, 37)]
    ages = [rng.randint(20, 75) for _ in donors]
    batches = ["A" if index % 2 else "B" for index in range(len(donors))]
    with (directory / COVARIATES_NAME).open("w", encoding="utf-8", newline="") as handle:
        table = csv.writer(handle, delimiter="\t", lineterminator="\n")
        table.writerow(["sample_id", "age", "batch"])
        table.writerows(reversed(list(zip(donors, ages, batches))))

    signals = [[rng.gauss(0, 0.08) for _ in donors] for _ in range(3)]
    segments = [f"segment_{index}" for index in range(51)]
    with (directory / BED_NAME).open("w", encoding="utf-8", newline="") as handle:
        table = csv.writer(handle, delimiter="\t", lineterminator="\n")
        table.writerow(["#chr", "start", "end", "phenotype_id", *donors])
        for index, label in enumerate(segments):
            values = [
                0.40 + 0.001 * age + 0.04 * (batch == "A") + signal + rng.gauss(0, 0.02)
                for age, batch, signal in zip(ages, batches, signals[index // 17])
            ]
            if index == 4:
                values[8] = "NA"
            table.writerow(["chr1", index * 100, index * 100 + 50, label, *values])
    return donors, segments


def write_inputs(directory, gcs_prefix, image):
    """Configure one native WGCNA scan task and one optional clustering task."""
    prefix = gcs_prefix.rstrip("/")
    inputs = {
        "methylation": f"{prefix}/{BED_NAME}",
        "covariates": f"{prefix}/{COVARIATES_NAME}",
        "covariate_columns": ["age", "batch"],
        "categorical_covariates": ["batch"],
        "docker_image": image,
        "correlation_block_size": 17,  # Exercise three internal WGCNA blocks per scan.
        "adjustment_memory_gb": 4,
        "adjustment_disk_gb": 10,
        "scan_cpu": 1,
        "scan_memory_gb": 4,
        "scan_disk_gb": 10,
        "summary_memory_gb": 4,
        "summary_disk_gb": 10,
        "cluster_network": "signed",
        "cluster_power": 14,
        "cluster_max_block_size": 40,
        "cluster_min_module_size": 5,
        "cluster_cpu": 1,
        "cluster_memory_gb": 4,
        "cluster_disk_gb": 10,
    }
    qualified_inputs = {f"{WORKFLOW}.{key}": value for key, value in inputs.items()}
    (directory / INPUTS_NAME).write_text(json.dumps(qualified_inputs, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_directory", type=Path)
    parser.add_argument("--gcs-prefix", default="gs://YOUR_TERRA_BUCKET/wgcna-smoke")
    parser.add_argument("--image", default="ghcr.io/OWNER/wgcna-soft-threshold@sha256:IMAGE_DIGEST")
    args = parser.parse_args()
    if not args.gcs_prefix.startswith("gs://") or not args.gcs_prefix[5:].split("/", 1)[0]:
        parser.error("The GCS prefix must start with gs:// and include a bucket name.")
    donors, segments = write_fixture(args.output_directory)
    write_inputs(args.output_directory, args.gcs_prefix, args.image)
    print(f"Wrote the Terra smoke inputs for {len(donors)} donors and {len(segments)} segments.")


if __name__ == "__main__":
    main()
