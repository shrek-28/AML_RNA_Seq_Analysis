
import argparse
from pathlib import Path

import pandas as pd


def main():
    parser = argparse.ArgumentParser(
        description="Characterise subjects with multiple RNA-seq samples."
    )

    parser.add_argument(
        "--input",
        required=True,
        help="Filtered single-agent response CSV."
    )

    parser.add_argument(
        "--output-dir",
        default="results/week1/multiple_sample_analysis",
        help="Output directory."
    )

    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.input)

    required = [
        "dbgap_subject_id",
        "dbgap_dnaseq_sample",
        "dbgap_rnaseq_sample",
        "inhibitor"
    ]

    missing = [col for col in required if col not in df.columns]
    if missing:
        raise ValueError(f"Missing columns: {missing}")

    # Identify subjects with multiple RNA-seq samples
    mapping = (
        df[["dbgap_subject_id", "dbgap_rnaseq_sample"]]
        .dropna()
        .drop_duplicates()
    )

    multiple_subjects = (
        mapping.groupby("dbgap_subject_id")[
            "dbgap_rnaseq_sample"
        ]
        .nunique()
    )

    multiple_subject_ids = multiple_subjects[
        multiple_subjects > 1
    ].index

    subset = df[
        df["dbgap_subject_id"].isin(multiple_subject_ids)
    ].copy()

    # Sample-level inventory
    sample_inventory = (
        subset.groupby(
            ["dbgap_subject_id", "dbgap_rnaseq_sample"]
        )
        .agg(
            response_records=("inhibitor", "size"),
            unique_inhibitors=("inhibitor", "nunique"),
            unique_dnaseq_samples=("dbgap_dnaseq_sample", "nunique")
        )
        .reset_index()
    )

    sample_inventory.to_csv(
        output_dir / "multiple_sample_inventory.csv",
        index=False
    )

    # Subject-inhibitor combinations represented by multiple RNA samples
    overlap = (
        subset.groupby(
            ["dbgap_subject_id", "inhibitor"]
        )
        .agg(
            rnaseq_samples=("dbgap_rnaseq_sample", "nunique"),
            sample_ids=(
                "dbgap_rnaseq_sample",
                lambda x: ";".join(sorted(x.dropna().unique()))
            ),
            response_records=("dbgap_rnaseq_sample", "size")
        )
        .reset_index()
    )

    overlap = overlap[overlap["rnaseq_samples"] > 1]

    overlap.to_csv(
        output_dir / "overlapping_subject_inhibitor_pairs.csv",
        index=False
    )

    # Summary
    print("\n--- Multiple-sample analysis ---")
    print("Subjects analysed:", len(multiple_subject_ids))
    print("RNA-seq samples:", subset["dbgap_rnaseq_sample"].nunique())
    print("Response records:", len(subset))
    print(
        "Subject-inhibitor combinations represented by "
        "multiple RNA-seq samples:",
        len(overlap)
    )

    print("\n--- Sample inventory ---")
    print(sample_inventory.to_string(index=False))

    print(f"\nOutputs saved to: {output_dir}")


if __name__ == "__main__":
    main()
