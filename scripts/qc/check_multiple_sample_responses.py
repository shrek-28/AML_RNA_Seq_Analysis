
import argparse
from pathlib import Path

import pandas as pd


def main():
    parser = argparse.ArgumentParser(
        description="Compare drug-response measurements across multiple RNA-seq samples per subject."
    )

    parser.add_argument("--input", required=True)
    parser.add_argument(
        "--output-dir",
        default="results/week1/multiple_sample_analysis"
    )

    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.input)

    required = [
        "dbgap_subject_id",
        "dbgap_rnaseq_sample",
        "inhibitor",
        "ic50",
        "auc"
    ]

    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns: {missing}")

    mapping = (
        df[["dbgap_subject_id", "dbgap_rnaseq_sample"]]
        .dropna()
        .drop_duplicates()
    )

    multiple = mapping.groupby("dbgap_subject_id")[
        "dbgap_rnaseq_sample"
    ].nunique()

    multiple_ids = multiple[multiple > 1].index

    subset = df[df["dbgap_subject_id"].isin(multiple_ids)].copy()

    # Compare paired response records at subject-inhibitor level
    comparisons = []

    for (subject, inhibitor), group in subset.groupby(
        ["dbgap_subject_id", "inhibitor"]
    ):
        if group["dbgap_rnaseq_sample"].nunique() < 2:
            continue

        comparisons.append({
            "dbgap_subject_id": subject,
            "inhibitor": inhibitor,
            "rnaseq_samples": group["dbgap_rnaseq_sample"].nunique(),
            "response_records": len(group),
            "unique_ic50_values": group["ic50"].nunique(dropna=False),
            "unique_auc_values": group["auc"].nunique(dropna=False),
            "identical_ic50": group["ic50"].nunique(dropna=False) == 1,
            "identical_auc": group["auc"].nunique(dropna=False) == 1,
            "sample_ids": ";".join(
                sorted(group["dbgap_rnaseq_sample"].dropna().astype(str).unique())
            )
        })

    result = pd.DataFrame(comparisons)

    result.to_csv(
        output_dir / "multiple_sample_response_comparison.csv",
        index=False
    )

    print("\n--- Response comparison ---")
    print("Subject-inhibitor combinations:", len(result))

    if not result.empty:
        print(
            "Identical IC50:",
            result["identical_ic50"].sum()
        )
        print(
            "Identical AUC:",
            result["identical_auc"].sum()
        )
        print(
            "Both identical:",
            (
                result["identical_ic50"]
                & result["identical_auc"]
            ).sum()
        )

        print("\nComparison by subject:")
        print(
            result.groupby("dbgap_subject_id")
            .agg(
                inhibitor_combinations=("inhibitor", "size"),
                identical_ic50=("identical_ic50", "sum"),
                identical_auc=("identical_auc", "sum")
            )
            .to_string()
        )

    print(f"\nOutput saved to: {output_dir}")


if __name__ == "__main__":
    main()
