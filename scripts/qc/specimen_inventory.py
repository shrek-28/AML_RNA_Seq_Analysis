import argparse
from pathlib import Path

import pandas as pd


def main():
    parser = argparse.ArgumentParser(
        description="Generate a specimen-level inventory of single-agent drug-response data."
    )

    parser.add_argument(
        "--input",
        required=True,
        help="Path to the filtered single-agent response CSV."
    )

    parser.add_argument(
        "--output-dir",
        default="results/week1/specimen_inventory",
        help="Directory for specimen inventory outputs."
    )

    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.input)

    required_columns = [
        "dbgap_subject_id",
        "dbgap_dnaseq_sample",
        "dbgap_rnaseq_sample",
        "inhibitor"
    ]

    missing_columns = [
        col for col in required_columns if col not in df.columns
    ]

    if missing_columns:
        raise ValueError(
            f"Missing required columns: {missing_columns}"
        )

    # Basic specimen inventory
    mapping = df[
        ["dbgap_subject_id", "dbgap_rnaseq_sample"]
    ].drop_duplicates()

    summary = pd.DataFrame({
        "metric": [
            "Total response records",
            "Unique subjects",
            "Unique DNA-seq samples",
            "Unique RNA-seq samples",
            "Missing subject IDs",
            "Missing DNA-seq sample IDs",
            "Missing RNA-seq sample IDs",
            "Unique subject-RNA-seq pairs",
            "Unique RNA-seq sample-inhibitor pairs"
        ],
        "count": [
            len(df),
            df["dbgap_subject_id"].nunique(),
            df["dbgap_dnaseq_sample"].nunique(),
            df["dbgap_rnaseq_sample"].nunique(),
            df["dbgap_subject_id"].isna().sum(),
            df["dbgap_dnaseq_sample"].isna().sum(),
            df["dbgap_rnaseq_sample"].isna().sum(),
            len(mapping),
            df[
                ["dbgap_rnaseq_sample", "inhibitor"]
            ].drop_duplicates().shape[0]
        ]
    })

    summary.to_csv(
        output_dir / "specimen_summary.csv",
        index=False
    )

    # Subject-to-RNA-seq mapping
    mapping.to_csv(
        output_dir / "subject_rnaseq_mapping.csv",
        index=False
    )

    # Response records per RNA-seq sample
    sample_counts = (
        df.groupby("dbgap_rnaseq_sample", dropna=False)
        .agg(
            response_records=("inhibitor", "size"),
            unique_inhibitors=("inhibitor", "nunique"),
            unique_subjects=("dbgap_subject_id", "nunique")
        )
        .reset_index()
    )

    sample_counts.to_csv(
        output_dir / "response_counts_per_sample.csv",
        index=False
    )

    # Check whether RNA-seq samples map to multiple subjects
    mapping_check = (
        mapping.groupby("dbgap_rnaseq_sample", dropna=False)
        .agg(unique_subjects=("dbgap_subject_id", "nunique"))
        .reset_index()
    )

    mapping_check.to_csv(
        output_dir / "rnaseq_subject_mapping_check.csv",
        index=False
    )

    print("\n--- Specimen inventory ---")
    print(summary.to_string(index=False))

    print("\n--- RNA-seq mapping ---")
    print(
        "RNA-seq samples associated with multiple subjects:",
        (mapping_check["unique_subjects"] > 1).sum()
    )

    print("\n--- Response records per sample ---")
    print(sample_counts["response_records"].describe().to_string())

    print(f"\nOutputs saved to: {output_dir}")


if __name__ == "__main__":
    main()