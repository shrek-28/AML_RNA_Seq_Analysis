
import argparse
from pathlib import Path

import pandas as pd


def clean(series):
    return series.astype("string").str.strip().replace("", pd.NA)


def main():
    parser = argparse.ArgumentParser(
        description="Resolve BeatAML expression matrix sample identifiers."
    )

    parser.add_argument("--expression", required=True)
    parser.add_argument("--mapping", required=True)
    parser.add_argument("--response", required=True)
    parser.add_argument(
        "--output-dir",
        default="results/week1/expression_mapping"
    )

    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Load inputs
    expression = pd.read_csv(
        args.expression,
        sep=None,
        engine="python",
        index_col=0,
        nrows=1
    )

    mapping = pd.read_csv(args.mapping, dtype=str)
    response = pd.read_csv(args.response, dtype=str)

    mapping.columns = mapping.columns.str.strip()
    response.columns = response.columns.str.strip()

    # Expression column names
    expression_columns = set(
        expression.columns.astype(str).str.strip()
    )

    # Clean identifiers
    for col in [
        "dbgap_rnaseq_sample",
        "rna_seq_id",
        "dbgap_subject_id",
        "rna_control",
        "rna_include_in_analysis"
    ]:
        mapping[col] = clean(mapping[col])

    for col in ["dbgap_rnaseq_sample", "dbgap_subject_id"]:
        response[col] = clean(response[col])

    # Unique response samples
    response_samples = (
        response.dropna(subset=["dbgap_rnaseq_sample"])
        [["dbgap_rnaseq_sample", "dbgap_subject_id"]]
        .drop_duplicates()
    )

    # Restrict mapping to response samples
    relevant_mapping = mapping[
        mapping["dbgap_rnaseq_sample"].isin(
            response_samples["dbgap_rnaseq_sample"]
        )
    ].copy()

    # Determine expression identifier matches
    relevant_mapping["dbgap_id_match"] = (
        relevant_mapping["dbgap_rnaseq_sample"].isin(
            expression_columns
        )
    )

    relevant_mapping["rna_seq_id_match"] = (
        relevant_mapping["rna_seq_id"].isin(
            expression_columns
        )
    )

    # Determine number of distinct mappings per response sample
    mapping_summary = (
        relevant_mapping.groupby("dbgap_rnaseq_sample")
        .agg(
            mapping_rows=("dbgap_rnaseq_sample", "size"),
            unique_rna_seq_ids=("rna_seq_id", "nunique"),
            unique_subjects=("dbgap_subject_id", "nunique")
        )
        .reset_index()
    )

    relevant_mapping = relevant_mapping.merge(
        mapping_summary,
        on="dbgap_rnaseq_sample",
        how="left"
    )

    # Classify identifier resolution
    def classify(row):
        if row["unique_subjects"] > 1:
            return "ambiguous_subject"

        if row["unique_rna_seq_ids"] > 1:
            return "ambiguous_rna_seq_id"

        dbgap_match = row["dbgap_id_match"]
        rna_match = row["rna_seq_id_match"]

        if dbgap_match and rna_match:
            return "both_identifiers_match"

        if dbgap_match:
            return "dbgap_identifier_match"

        if rna_match:
            return "rna_seq_id_match"

        return "no_expression_match"

    relevant_mapping["resolution_status"] = (
        relevant_mapping.apply(classify, axis=1)
    )

    # Retain only unambiguous rows with an expression match
    resolved = relevant_mapping[
        relevant_mapping["resolution_status"].isin([
            "both_identifiers_match",
            "dbgap_identifier_match",
            "rna_seq_id_match"
        ])
    ].copy()

    resolved["expression_column"] = resolved.apply(
        lambda row: (
            row["dbgap_rnaseq_sample"]
            if row["dbgap_id_match"]
            else row["rna_seq_id"]
        ),
        axis=1
    )

    # Export detailed mapping
    relevant_mapping.to_csv(
        output_dir / "expression_identifier_resolution.csv",
        index=False
    )

    resolved.to_csv(
        output_dir / "resolved_expression_sample_mapping.csv",
        index=False
    )

    # Export unmatched response samples
    mapped_ids = set(
        relevant_mapping["dbgap_rnaseq_sample"].dropna()
    )

    all_response_ids = set(
        response_samples["dbgap_rnaseq_sample"].dropna()
    )

    absent_mapping = sorted(all_response_ids - mapped_ids)

    pd.DataFrame({
        "dbgap_rnaseq_sample": absent_mapping
    }).to_csv(
        output_dir / "response_samples_absent_from_mapping.csv",
        index=False
    )

    # Summary
    summary = (
        relevant_mapping.groupby("resolution_status")
        .agg(
            mapping_rows=("dbgap_rnaseq_sample", "size"),
            unique_response_samples=(
                "dbgap_rnaseq_sample", "nunique"
            )
        )
        .reset_index()
    )

    summary.to_csv(
        output_dir / "resolution_summary.csv",
        index=False
    )

    print("\n--- Expression Identifier Resolution ---")
    print(f"Expression columns: {len(expression_columns)}")
    print(f"Unique response samples: {len(all_response_ids)}")
    print(f"Samples present in mapping: {len(mapped_ids)}")
    print(f"Samples absent from mapping: {len(absent_mapping)}")

    print("\nResolution summary:")
    print(summary.to_string(index=False))

    print(f"\nUnambiguous resolved mapping rows: {len(resolved)}")
    print(f"Outputs saved to: {output_dir}")


if __name__ == "__main__":
    main()
