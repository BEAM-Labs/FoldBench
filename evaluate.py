import argparse
from pathlib import Path

import pandas as pd

from evaluation import eval_by_dockqv2, eval_by_ost


TARGET_TYPES = (
    "interface_protein_ligand",
    "interface_protein_protein",
    "interface_antibody_antigen",
    "interface_protein_dna",
    "interface_protein_rna",
    "interface_protein_peptide",
    "monomer_protein",
    "monomer_dna",
    "monomer_rna",
)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--targets_dir", type=Path, default="./examples/targets")
    parser.add_argument("--evaluation_dir", type=Path, default="./examples/outputs/evaluation")
    parser.add_argument("--algorithm_name", default="Protenix")
    parser.add_argument("--ground_truth_dir", default="./examples/ground_truths")
    parser.add_argument(
        "--targets", nargs="+", choices=TARGET_TYPES,
        help="Task names. Defaults to all supported target CSVs in --targets_dir.",
    )
    args = parser.parse_args()

    target_types = args.targets or [
        task for task in TARGET_TYPES if (args.targets_dir / f"{task}.csv").is_file()
    ]
    if not target_types:
        parser.error(f"No supported target CSVs in {args.targets_dir}")
    for task in target_types:
        if not (args.targets_dir / f"{task}.csv").is_file():
            parser.error(f"Target CSV does not exist: {args.targets_dir / (task + '.csv')}")

    evaluation_dir = args.evaluation_dir / args.algorithm_name
    # Keep candidate IDs stable in detail filenames when a left join adds
    # missing predictions. Otherwise pandas promotes integer IDs to floats.
    prediction_summary = pd.read_csv(
        evaluation_dir / "prediction_reference.csv", dtype={"seed": str, "sample": str},
    )
    (evaluation_dir / "raw").mkdir(parents=True, exist_ok=True)

    for task in target_types:
        target = pd.read_csv(args.targets_dir / f"{task}.csv")
        merged = target.merge(prediction_summary, on="pdb_id", how="left", sort=False)
        eval_by_ost(merged, task, evaluation_dir, args.ground_truth_dir)
        if task in ("interface_protein_dna", "interface_protein_rna"):
            eval_by_dockqv2(merged, task, evaluation_dir, args.ground_truth_dir)


if __name__ == "__main__":
    main()
