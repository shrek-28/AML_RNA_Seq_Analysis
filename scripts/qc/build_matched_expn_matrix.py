
import argparse
from pathlib import Path

import pandas as pd


def main():
    parser = argparse.ArgumentParser(
        description="Build BeatAML matched RNA-seq expression matrix."
    )

    parser.add_argument("--expression", required=True)
    parser.add_argument("--mapping", required=True)
    parser.add_argument("--resolution", required=True)
    parser.add_argument(
        "--output-dir",
        default="data/matched_expression"
    )
    parser.add_argument(
        "--sep",
        default=None,
        help="Expression file delimiter. Auto-detected if omitted."
    )

    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # --------------------------------------------------
    # 1. Load expression matrix
    # --------------------------------------------------

    read_options = {
        "index_col": 0,
        "low_memory": False
    }

    if args.sep:
        expression = pd.read_csv(
            args.expression,
            sep=args.sep,
            **read_options
        )
    else:
        expression = pd.read_csv(
            args.expression,
            sep=None,
            engine="python",
            index_col=0
        )

    expression.columns = (
        expression.columns.astype(str).str.strip()
    )

    expression.index = (
        expression.index.astype(str).str.strip()
    )

    # --------------------------------------------------
    # 2. Load mapping and resolution files
    # --------------------------------------------------

    mapping = pd.read_csv(args.mapping, dtype=str)
    resolution = pd.read_csv(args.resolution, dtype=str)

    mapping.columns = mapping.columns.str.strip()
    resolution.columns = resolution.columns.str.strip()

    # --------------------------------------------------
    # 3. Select directly matched samples
    # --------------------------------------------------

    matched = resolution[
        resolution["resolution_status"]
        == "dbgap_identifier_match"
    ].copy()

    matched["dbgap_rnaseq_sample"] = (
        matched["dbgap_rnaseq_sample"].str.strip()
    )

    sample_ids = matched[
        "dbgap_rnaseq_sample"
    ].dropna().unique().tolist()

    available_samples = [
        sample for sample in sample_ids
        if sample in expression.columns
    ]

    missing_samples = sorted(
        set(sample_ids) - set(available_samples)
    )

    if missing_samples:
        raise ValueError(
            f"{len(missing_samples)} matched samples "
            "are absent from the expression matrix."
        )

    # --------------------------------------------------
    # 4. Build matched expression matrix
    # --------------------------------------------------

    matched_expression = expression[
        available_samples
    ].copy()

    matched_expression.to_csv(
        output_dir / "matched_expression_matrix.csv"
    )

    # --------------------------------------------------
    # 5. Build sample metadata
    # --------------------------------------------------

    metadata_columns = [
        "dbgap_rnaseq_sample",
        "dbgap_subject_id",
        "labId",
        "rna_seq_id",
        "rna_control",
        "rna_include_in_analysis"
    ]

    metadata = matched[
        [
            col for col in metadata_columns
            if col in matched.columns
        ]
    ].drop_duplicates()

    metadata.to_csv(
        output_dir / "matched_sample_metadata.csv",
        index=False
    )

    # --------------------------------------------------
    # 6. Save unmatched sample IDs
    # --------------------------------------------------

    unmatched = resolution[
        resolution["resolution_status"]
        == "no_expression_match"
    ]

    unmatched[
        ["dbgap_rnaseq_sample"]
    ].drop_duplicates().to_csv(
        output_dir / "unmatched_response_samples.csv",
        index=False
    )

    # --------------------------------------------------
    # 7. Save matrix summary
    # --------------------------------------------------

    summary = pd.DataFrame([
        ("genes", matched_expression.shape[0]),
        ("matched_samples", matched_expression.shape[1]),
        ("unmatched_response_samples", len(unmatched)),
        ("total_expression_samples", expression.shape[1])
    ], columns=["metric", "value"])

    summary.to_csv(
        output_dir / "matched_expression_summary.csv",
        index=False
    )

    print("\n--- Matched Expression Matrix ---")
    print(f"Genes: {matched_expression.shape[0]}")
    print(f"Matched samples: {matched_expression.shape[1]}")
    print(f"Unmatched response samples: {len(unmatched)}")
    print(f"Original expression samples: {expression.shape[1]}")
    print(f"\nOutputs saved to: {output_dir}")


if __name__ == "__main__":
    main()
