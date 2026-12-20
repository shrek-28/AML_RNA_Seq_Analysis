
import argparse
from pathlib import Path

import pandas as pd


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Identify duplicate RNA-seq sample-inhibitor "
            "combinations in single-agent response data."
        )
    )

    parser.add_argument(
        "--input",
        required=True,
        help="Path to the filtered single-agent response CSV."
    )

    parser.add_argument(
        "--output-dir",
        default="results/week1/specimen_mapping",
        help="Directory for duplicate inspection outputs."
    )

    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.input)

    required_columns = [
        "dbgap_subject_id",
        "dbgap_rnaseq_sample",
        "inhibitor",
        "ic50",
        "auc"
    ]

    missing_columns = [
        col for col in required_columns if col not in df.columns
    ]

    if missing_columns:
        raise ValueError(
            f"Missing required columns: {missing_columns}"
        )

    # Retain records with both RNA-seq sample and inhibitor IDs
    matched = df.dropna(
        subset=["dbgap_rnaseq_sample", "inhibitor"]
    ).copy()

    # Identify repeated sample-inhibitor combinations
    duplicates = matched[
        matched.duplicated(
            subset=["dbgap_rnaseq_sample", "inhibitor"],
            keep=False
        )
    ].sort_values(
        ["dbgap_rnaseq_sample", "inhibitor"]
    )

    # Save all duplicate records
    duplicates.to_csv(
        output_dir / "duplicate_sample_inhibitor_pairs.csv",
        index=False
    )

    # Summarise duplicate combinations
    duplicate_summary = (
        duplicates.groupby(
            ["dbgap_subject_id", "dbgap_rnaseq_sample", "inhibitor"],
            dropna=False
        )
        .agg(
            response_records=("inhibitor", "size"),
            unique_ic50_values=("ic50", "nunique"),
            unique_auc_values=("auc", "nunique")
        )
        .reset_index()
    )

    duplicate_summary.to_csv(
        output_dir / "duplicate_sample_inhibitor_summary.csv",
        index=False
    )

    # Overall summary
    total_duplicate_records = len(duplicates)

    unique_duplicate_pairs = (
        duplicates[
            ["dbgap_rnaseq_sample", "inhibitor"]
        ]
        .drop_duplicates()
        .shape[0]
    )

    print("\n--- Duplicate sample-inhibitor assessment ---")
    print("Matched response records:", len(matched))
    print("Duplicate response records:", total_duplicate_records)
    print(
        "Unique duplicated sample-inhibitor combinations:",
        unique_duplicate_pairs
    )

    if not duplicate_summary.empty:
        print(
            "\nCombinations with different IC50 values:",
            (duplicate_summary["unique_ic50_values"] > 1).sum()
        )

        print(
            "Combinations with different AUC values:",
            (duplicate_summary["unique_auc_values"] > 1).sum()
        )

    print(f"\nOutputs saved to: {output_dir}")


if __name__ == "__main__":
    main()
