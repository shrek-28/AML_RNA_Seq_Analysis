
import argparse
from pathlib import Path

import pandas as pd


def clean_columns(df):
    df.columns = (
        df.columns.astype(str)
        .str.replace("\ufeff", "", regex=False)
        .str.strip()
    )
    return df


def main():
    parser = argparse.ArgumentParser(
        description="Inspect BeatAML expression matrix and sample identifiers."
    )

    parser.add_argument(
        "--expression",
        required=True,
        help="Path to expression matrix (CSV or TSV)."
    )

    parser.add_argument(
        "--mapping",
        required=True,
        help="Path to BeatAML sample mapping CSV."
    )

    parser.add_argument(
        "--response",
        required=True,
        help="Path to single-agent response CSV."
    )

    parser.add_argument(
        "--sep",
        default=None,
        help="Expression file delimiter. Auto-detected if omitted."
    )

    parser.add_argument(
        "--output-dir",
        default="results/week1/expression_inspection",
        help="Output directory."
    )

    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # --------------------------------------------------
    # 1. Load expression matrix
    # --------------------------------------------------

    if args.sep:
        expression = pd.read_csv(
            args.expression,
            sep=args.sep,
            index_col=0,
        )
    else:
        expression = pd.read_csv(
            args.expression,
            sep=None,
            engine="python",
            index_col=0,
        )

    expression = clean_columns(expression)

    # --------------------------------------------------
    # 2. Load mapping and response data
    # --------------------------------------------------

    mapping = clean_columns(
        pd.read_csv(args.mapping, dtype=str)
    )

    response = clean_columns(
        pd.read_csv(args.response, dtype=str)
    )

    required_mapping = {
        "dbgap_rnaseq_sample",
        "rna_seq_id",
        "rna_control",
        "rna_include_in_analysis"
    }

    required_response = {"dbgap_rnaseq_sample"}

    if not required_mapping.issubset(mapping.columns):
        raise ValueError(
            f"Mapping file missing columns: "
            f"{required_mapping - set(mapping.columns)}"
        )

    if not required_response.issubset(response.columns):
        raise ValueError("Response file missing dbgap_rnaseq_sample.")

    # --------------------------------------------------
    # 3. Basic expression matrix inspection
    # --------------------------------------------------

    expression.index = expression.index.astype(str).str.strip()

    sample_columns = expression.columns.astype(str).str.strip()

    expression_summary = pd.DataFrame([
        ("number_of_rows", expression.shape[0]),
        ("number_of_columns", expression.shape[1]),
        ("duplicate_gene_ids", expression.index.duplicated().sum()),
        ("duplicate_sample_columns", sample_columns.duplicated().sum()),
        ("missing_gene_ids", expression.index.isna().sum()),
        ("missing_values", expression.isna().sum().sum()),
        ("numeric_columns", expression.apply(
            pd.to_numeric, errors="coerce"
        ).notna().any(axis=0).sum())
    ], columns=["metric", "value"])

    expression_summary.to_csv(
        output_dir / "expression_matrix_summary.csv",
        index=False
    )

    # --------------------------------------------------
    # 4. Identify expression sample identifiers
    # --------------------------------------------------

    expression_samples = set(sample_columns)

    mapping["dbgap_rnaseq_sample"] = (
        mapping["dbgap_rnaseq_sample"].str.strip()
    )

    mapping["rna_seq_id"] = mapping["rna_seq_id"].str.strip()

    response_samples = set(
        response["dbgap_rnaseq_sample"]
        .dropna()
        .str.strip()
        .unique()
    )

    mapping_dbgap = set(
        mapping["dbgap_rnaseq_sample"].dropna().unique()
    )

    mapping_rna_seq = set(
        mapping["rna_seq_id"].dropna().unique()
    )

    # --------------------------------------------------
    # 5. Compare expression columns against identifiers
    # --------------------------------------------------

    overlap_summary = pd.DataFrame([
        ("expression_columns", len(expression_samples)),
        ("response_rnaseq_samples", len(response_samples)),
        ("mapping_dbgap_rnaseq_ids", len(mapping_dbgap)),
        ("mapping_rna_seq_ids", len(mapping_rna_seq)),
        (
            "expression_vs_response_overlap",
            len(expression_samples & response_samples)
        ),
        (
            "expression_vs_mapping_dbgap_overlap",
            len(expression_samples & mapping_dbgap)
        ),
        (
            "expression_vs_mapping_rna_seq_overlap",
            len(expression_samples & mapping_rna_seq)
        )
    ], columns=["metric", "value"])

    overlap_summary.to_csv(
        output_dir / "expression_sample_overlap.csv",
        index=False
    )

    # --------------------------------------------------
    # 6. Identify response samples absent from expression
    # --------------------------------------------------

    matched_response_samples = sorted(
        response_samples & expression_samples
    )

    unmatched_response_samples = sorted(
        response_samples - expression_samples
    )

    pd.DataFrame({
        "matched_expression_sample": matched_response_samples
    }).to_csv(
        output_dir / "matched_response_samples.csv",
        index=False
    )

    pd.DataFrame({
        "unmatched_response_sample": unmatched_response_samples
    }).to_csv(
        output_dir / "unmatched_response_samples.csv",
        index=False
    )

    # --------------------------------------------------
    # 7. Check whether mapping IDs explain expression columns
    # --------------------------------------------------

    mapping_lookup = (
        mapping.dropna(subset=["dbgap_rnaseq_sample"])
        .drop_duplicates(subset=["dbgap_rnaseq_sample"])
        .set_index("dbgap_rnaseq_sample")
    )

    mapped_rows = []

    for sample in sorted(response_samples):
        if sample in mapping_lookup.index:
            row = mapping_lookup.loc[sample]

            mapped_rows.append({
                "dbgap_rnaseq_sample": sample,
                "rna_seq_id": row["rna_seq_id"],
                "rna_control": row["rna_control"],
                "rna_include_in_analysis": row[
                    "rna_include_in_analysis"
                ],
                "expression_column_is_dbgap_id": (
                    sample in expression_samples
                ),
                "expression_column_is_rna_seq_id": (
                    pd.notna(row["rna_seq_id"])
                    and row["rna_seq_id"] in expression_samples
                )
            })

    pd.DataFrame(mapped_rows).to_csv(
        output_dir / "response_sample_identifier_check.csv",
        index=False
    )

    # --------------------------------------------------
    # 8. Inspect expression value types
    # --------------------------------------------------

    numeric_expression = expression.apply(
        pd.to_numeric, errors="coerce"
    )

    value_summary = pd.DataFrame([
        ("minimum", numeric_expression.min().min()),
        ("maximum", numeric_expression.max().max()),
        ("mean", numeric_expression.stack().mean()),
        ("median", numeric_expression.stack().median()),
        ("zero_values", (numeric_expression == 0).sum().sum()),
        ("negative_values", (numeric_expression < 0).sum().sum()),
        ("non_numeric_values", expression.size - numeric_expression.notna().sum().sum())
    ], columns=["metric", "value"])

    value_summary.to_csv(
        output_dir / "expression_value_summary.csv",
        index=False
    )

    # --------------------------------------------------
    # 9. Save a small preview
    # --------------------------------------------------

    expression.iloc[:10, :10].to_csv(
        output_dir / "expression_matrix_preview.csv"
    )

    # --------------------------------------------------
    # 10. Print results
    # --------------------------------------------------

    print("\n--- Expression Matrix Inspection ---\n")
    print(f"Matrix dimensions: {expression.shape}")
    print(f"Unique gene IDs: {expression.index.nunique()}")
    print(f"Expression sample columns: {len(expression_samples)}")
    print(f"Response RNA-seq samples: {len(response_samples)}")

    print("\n--- Identifier Overlap ---")
    print(overlap_summary.to_string(index=False))

    print("\n--- Expression Value Summary ---")
    print(value_summary.to_string(index=False))

    print(f"\nOutputs saved to: {output_dir}")


if __name__ == "__main__":
    main()
