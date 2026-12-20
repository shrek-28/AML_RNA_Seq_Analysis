
import argparse
from pathlib import Path

import pandas as pd


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Inspect subject-to-sample mapping and missing "
            "specimen identifiers in single-agent response data."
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
        help="Directory for mapping analysis outputs."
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

    # 1. Identifier missingness
    identifiers = [
        "dbgap_subject_id",
        "dbgap_dnaseq_sample",
        "dbgap_rnaseq_sample"
    ]

    missingness = pd.DataFrame({
        "identifier": identifiers,
        "missing_records": [
            df[col].isna().sum() for col in identifiers
        ]
    })

    missingness["percentage"] = (
        missingness["missing_records"] / len(df) * 100
    )

    missingness.to_csv(
        output_dir / "identifier_missingness.csv",
        index=False
    )

    # 2. Unique subject-RNA-seq sample mappings
    mapping = (
        df[["dbgap_subject_id", "dbgap_rnaseq_sample"]]
        .dropna()
        .drop_duplicates()
    )

    mapping.to_csv(
        output_dir / "subject_rnaseq_mapping.csv",
        index=False
    )

    # 3. Number of RNA-seq samples per subject
    subject_mapping = (
        mapping.groupby("dbgap_subject_id")
        .agg(
            rnaseq_samples=("dbgap_rnaseq_sample", "nunique")
        )
        .reset_index()
    )

    subject_mapping.to_csv(
        output_dir / "subject_to_rnaseq_mapping.csv",
        index=False
    )

    # Subjects associated with multiple RNA-seq samples
    multiple_samples = (
        mapping.groupby("dbgap_subject_id")
        .filter(
            lambda x: x["dbgap_rnaseq_sample"].nunique() > 1
        )
        .sort_values(
            ["dbgap_subject_id", "dbgap_rnaseq_sample"]
        )
    )

    multiple_samples.to_csv(
        output_dir / "subjects_with_multiple_rnaseq.csv",
        index=False
    )

    # 4. Number of subjects per RNA-seq sample
    sample_mapping = (
        mapping.groupby("dbgap_rnaseq_sample")
        .agg(
            subjects=("dbgap_subject_id", "nunique")
        )
        .reset_index()
    )

    sample_mapping.to_csv(
        output_dir / "rnaseq_to_subject_mapping.csv",
        index=False
    )

    # 5. Subjects with missing RNA-seq identifiers
    missing_rna = df[
        df["dbgap_rnaseq_sample"].isna()
    ]

    missing_rna_subjects = (
        missing_rna.groupby("dbgap_subject_id", dropna=False)
        .agg(
            records_without_rnaseq=("inhibitor", "size"),
            unique_inhibitors=("inhibitor", "nunique")
        )
        .reset_index()
    )

    missing_rna_subjects.to_csv(
        output_dir / "subjects_with_missing_rnaseq.csv",
        index=False
    )

    # 6. Missing RNA-seq records by inhibitor
    missing_rna_drugs = (
        df.assign(
            rnaseq_missing=df["dbgap_rnaseq_sample"].isna()
        )
        .groupby("inhibitor")
        .agg(
            total_records=("rnaseq_missing", "size"),
            missing_rnaseq=("rnaseq_missing", "sum")
        )
        .reset_index()
    )

    missing_rna_drugs["missing_percentage"] = (
        missing_rna_drugs["missing_rnaseq"]
        / missing_rna_drugs["total_records"] * 100
    )

    missing_rna_drugs.to_csv(
        output_dir / "missing_rnaseq_by_inhibitor.csv",
        index=False
    )

    # 7. Mapping summary
    subjects_with_rna = mapping["dbgap_subject_id"].nunique()

    total_subjects = df["dbgap_subject_id"].nunique()

    subjects_with_multiple = (
        multiple_samples["dbgap_subject_id"].nunique()
    )

    samples_with_multiple_subjects = (
        sample_mapping["subjects"] > 1
    ).sum()

    subjects_with_any_missing_rna = (
        missing_rna["dbgap_subject_id"].nunique()
    )

    subjects_without_any_rna = (
        total_subjects - subjects_with_rna
    )

    records_with_rna = (
        df["dbgap_rnaseq_sample"].notna().sum()
    )

    records_without_rna = (
        df["dbgap_rnaseq_sample"].isna().sum()
    )

    print("\n--- Identifier missingness ---")
    print(missingness.to_string(index=False))

    print("\n--- Mapping summary ---")
    print("Total subjects:", total_subjects)
    print("Subjects with RNA-seq:", subjects_with_rna)
    print(
        "Subjects with multiple RNA-seq samples:",
        subjects_with_multiple
    )
    print(
        "RNA-seq samples mapped to multiple subjects:",
        samples_with_multiple_subjects
    )
    print(
        "Subjects with at least one missing RNA-seq record:",
        subjects_with_any_missing_rna
    )
    print(
        "Subjects without any RNA-seq sample:",
        subjects_without_any_rna
    )
    print("Response records with RNA-seq IDs:", records_with_rna)
    print("Response records without RNA-seq IDs:", records_without_rna)

    print("\n--- Subjects with multiple RNA-seq samples ---")
    print(multiple_samples.to_string(index=False))

    print(f"\nOutputs saved to: {output_dir}")


if __name__ == "__main__":
    main()
