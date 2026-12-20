
import argparse
import re
from pathlib import Path

import pandas as pd


ANNOTATION_COLUMNS = [
    "stable_id",
    "display_label",
    "description",
    "biotype",
]

HEALTHY_CONTROL_CATEGORIES = [
    "Healthy pooled CD34+",
    "Healthy Individual BM MNC",
    "Healthy Individual CD34+",
]


def parse_bool(value):
    """Safely parse Boolean values from CSV files."""
    if pd.isna(value):
        return pd.NA

    if isinstance(value, bool):
        return value

    value = str(value).strip().lower()

    if value in {"true", "t", "1", "yes", "y"}:
        return True

    if value in {"false", "f", "0", "no", "n"}:
        return False

    return pd.NA


def normalise_text(value):
    if pd.isna(value):
        return ""

    return re.sub(r"\s+", " ", str(value).strip())


def normalise_control_category(value):
    """
    Match the three documented healthy-control categories.
    Returns the canonical category or an empty string.
    """
    value = normalise_text(value).casefold()

    for category in HEALTHY_CONTROL_CATEGORIES:
        if value == category.casefold():
            return category

    return ""


def read_csv(path):
    return pd.read_csv(path, low_memory=False)


def get_expression_sample_ids(path):
    """
    Read only the expression matrix header.
    The first four columns contain gene annotations.
    """
    header = pd.read_csv(path, sep=None, engine="python", nrows=0)

    missing = [
        column for column in ANNOTATION_COLUMNS
        if column not in header.columns
    ]

    if missing:
        raise ValueError(
            f"Expression matrix is missing expected annotation columns: "
            f"{missing}"
        )

    sample_ids = [
        str(column).strip()
        for column in header.columns
        if column not in ANNOTATION_COLUMNS
    ]

    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError(
            "Duplicate sample IDs detected in expression matrix columns."
        )

    return sample_ids


def validate_columns(df, required, filename):
    missing = [column for column in required if column not in df.columns]

    if missing:
        raise ValueError(
            f"{filename} is missing required columns: {missing}"
        )


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Build BeatAML sample metadata, identify healthy controls "
            "from the complete mapping file, and match samples to "
            "drug-response and expression datasets."
        )
    )

    parser.add_argument(
        "--mapping",
        required=True,
        help="Path to the Sample ID Mapping CSV."
    )

    parser.add_argument(
        "--response",
        required=True,
        help="Path to drug_response_master.csv from Script 17."
    )

    parser.add_argument(
        "--expression",
        required=True,
        help="Path to the raw-count or normalised expression matrix."
    )

    parser.add_argument(
        "--output-dir",
        default="results/week1/sample_metadata",
        help="Output directory."
    )

    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # ---------------------------------------------------------
    # 1. Load input files
    # ---------------------------------------------------------

    mapping = read_csv(args.mapping)
    response = read_csv(args.response)

    validate_columns(
        mapping,
        [
            "dbgap_subject_id",
            "dbgap_rnaseq_sample",
            "rna_control",
            "rna_include_in_analysis",
        ],
        "Mapping file"
    )

    validate_columns(
        response,
        [
            "dbgap_subject_id",
            "dbgap_rnaseq_sample",
            "inhibitor",
            "ic50_eligible",
            "auc_eligible",
        ],
        "Drug-response file"
    )

    expression_samples = get_expression_sample_ids(args.expression)

    expression_sample_set = set(expression_samples)

    # ---------------------------------------------------------
    # 2. Clean sample identifiers and mapping annotations
    # ---------------------------------------------------------

    mapping["dbgap_rnaseq_sample"] = (
        mapping["dbgap_rnaseq_sample"]
        .map(normalise_text)
    )

    mapping["rna_control"] = mapping["rna_control"].map(normalise_text)

    mapping["control_category"] = (
        mapping["rna_control"]
        .map(normalise_control_category)
    )

    mapping["rna_include_in_analysis_bool"] = (
        mapping["rna_include_in_analysis"]
        .map(parse_bool)
        .astype("boolean")
    )

    mapping = mapping[
        mapping["dbgap_rnaseq_sample"] != ""
    ].copy()

    # A sample should not map to multiple subjects.
    subject_counts = (
        mapping.groupby("dbgap_rnaseq_sample")["dbgap_subject_id"]
        .nunique(dropna=True)
    )

    conflicting_samples = subject_counts[subject_counts > 1]

    if not conflicting_samples.empty:
        raise ValueError(
            "Some RNA-seq sample IDs map to multiple subjects. "
            "Resolve these mapping conflicts before proceeding. "
            f"Examples: {conflicting_samples.index.tolist()[:10]}"
        )

    # Preserve the full mapping inventory, while removing exact
    # duplicate rows if present.
    mapping = mapping.drop_duplicates().copy()

    # Each RNA-seq sample should have one mapping record.
    duplicate_samples = mapping[
        mapping.duplicated("dbgap_rnaseq_sample", keep=False)
    ]

    if not duplicate_samples.empty:
        duplicate_samples.to_csv(
            output_dir / "duplicate_mapping_records.csv",
            index=False
        )

        raise ValueError(
            "Multiple mapping records remain for one RNA-seq sample. "
            "Inspect duplicate_mapping_records.csv before proceeding."
        )

    # ---------------------------------------------------------
    # 3. Classify all samples in the mapping file
    # ---------------------------------------------------------

    mapping["is_healthy_control"] = (
        mapping["control_category"] != ""
    )

    mapping["is_non_control"] = (
        mapping["rna_control"].str.casefold() == "no"
    )

    mapping["is_unclassified"] = (
        ~mapping["is_healthy_control"]
        & ~mapping["is_non_control"]
    )

    mapping["present_in_expression"] = (
        mapping["dbgap_rnaseq_sample"].isin(expression_sample_set)
    )

    mapping["aml_analysis_eligible"] = (
        mapping["is_non_control"]
        & mapping["rna_include_in_analysis_bool"].eq(True).fillna(False)
    )

    # ---------------------------------------------------------
    # 4. Inventory all drug-response-associated samples
    # ---------------------------------------------------------

    response["dbgap_rnaseq_sample"] = (
        response["dbgap_rnaseq_sample"]
        .map(normalise_text)
    )

    response = response[
        response["dbgap_rnaseq_sample"] != ""
    ].copy()

    response["ic50_eligible_bool"] = (
        response["ic50_eligible"]
        .map(parse_bool)
        .astype("boolean")
    )

    response["auc_eligible_bool"] = (
        response["auc_eligible"]
        .map(parse_bool)
        .astype("boolean")
    )

    response_sample_metadata = (
        response.groupby("dbgap_rnaseq_sample")
        .agg(
            dbgap_subject_id=("dbgap_subject_id", "first"),
            response_records=("inhibitor", "size"),
            unique_inhibitors=("inhibitor", "nunique"),
            has_ic50_eligible=("ic50_eligible_bool", "any"),
            has_auc_eligible=("auc_eligible_bool", "any"),
        )
        .reset_index()
    )

    response_sample_set = set(
        response_sample_metadata["dbgap_rnaseq_sample"]
    )

    # ---------------------------------------------------------
    # 5. Match response-associated samples to the mapping file
    # ---------------------------------------------------------

    response_mapping = response_sample_metadata.merge(
        mapping,
        on="dbgap_rnaseq_sample",
        how="left",
        suffixes=("_response", "_mapping"),
        indicator=True
    )

    response_mapping["present_in_mapping"] = (
        response_mapping["_merge"] == "both"
    )

    response_mapping["present_in_expression"] = (
        response_mapping["dbgap_rnaseq_sample"].isin(
            expression_sample_set
        )
    )

    response_mapping = response_mapping.drop(columns=["_merge"])

    matched_response_samples = response_mapping[
        response_mapping["present_in_mapping"]
        & response_mapping["present_in_expression"]
    ].copy()

    unmatched_response_samples = response_mapping[
        ~response_mapping["present_in_expression"]
    ].copy()

    response_samples_missing_mapping = response_mapping[
        ~response_mapping["present_in_mapping"]
    ].copy()

    # ---------------------------------------------------------
    # 6. Identify healthy controls from the FULL mapping file
    # ---------------------------------------------------------

    healthy_controls = mapping[
        mapping["is_healthy_control"]
    ].copy()

    healthy_controls_in_expression = healthy_controls[
        healthy_controls["present_in_expression"]
    ].copy()

    healthy_controls_without_expression = healthy_controls[
        ~healthy_controls["present_in_expression"]
    ].copy()

    healthy_controls_with_drug_response = healthy_controls[
        healthy_controls["dbgap_rnaseq_sample"].isin(
            response_sample_set
        )
    ].copy()

    matched_healthy_controls = healthy_controls[
        healthy_controls["present_in_expression"]
        & healthy_controls["dbgap_rnaseq_sample"].isin(
            response_sample_set
        )
    ].copy()

    # ---------------------------------------------------------
    # 7. Identify provisional AML analysis samples
    # ---------------------------------------------------------

    non_control_samples = mapping[
        mapping["is_non_control"]
    ].copy()

    aml_candidates = mapping[
        mapping["aml_analysis_eligible"]
    ].copy()

    mapping_excluded_non_controls = mapping[
        mapping["is_non_control"]
        & ~mapping["aml_analysis_eligible"]
    ].copy()

    unclassified_samples = mapping[
        mapping["is_unclassified"]
    ].copy()

    # These are provisional AML candidates, not confirmed AML cases.
    aml_candidates["disease_status_verified"] = False

    # ---------------------------------------------------------
    # 8. Identify expression samples without drug-response data
    # ---------------------------------------------------------

    expression_samples_without_response = sorted(
        expression_sample_set - response_sample_set
    )

    expression_without_response_df = pd.DataFrame({
        "dbgap_rnaseq_sample": expression_samples_without_response
    })

    expression_without_response_df["present_in_mapping"] = (
        expression_without_response_df["dbgap_rnaseq_sample"].isin(
            set(mapping["dbgap_rnaseq_sample"])
        )
    )

    expression_without_response_df["control_category"] = (
        expression_without_response_df["dbgap_rnaseq_sample"]
        .map(
            mapping.set_index("dbgap_rnaseq_sample")[
                "control_category"
            ]
        )
    )

    # ---------------------------------------------------------
    # 9. Save output files
    # ---------------------------------------------------------

    outputs = {
        "complete_mapping_sample_inventory.csv": mapping,
        "matched_response_sample_metadata.csv": response_mapping,
        "matched_response_samples.csv": matched_response_samples,
        "unmatched_response_samples.csv": unmatched_response_samples,
        "response_samples_missing_mapping.csv": (
            response_samples_missing_mapping
        ),
        "all_healthy_control_samples.csv": healthy_controls,
        "healthy_controls_in_expression_matrix.csv": (
            healthy_controls_in_expression
        ),
        "healthy_controls_without_expression.csv": (
            healthy_controls_without_expression
        ),
        "healthy_controls_with_drug_response.csv": (
            healthy_controls_with_drug_response
        ),
        "matched_healthy_controls.csv": matched_healthy_controls,
        "all_non_control_samples.csv": non_control_samples,
        "provisional_aml_analysis_candidates.csv": aml_candidates,
        "mapping_excluded_non_control_samples.csv": (
            mapping_excluded_non_controls
        ),
        "unclassified_samples.csv": unclassified_samples,
        "expression_samples_without_response.csv": (
            expression_without_response_df
        ),
    }

    for filename, dataframe in outputs.items():
        dataframe.to_csv(output_dir / filename, index=False)

    # ---------------------------------------------------------
    # 10. Generate summary statistics
    # ---------------------------------------------------------

    category_counts = (
        mapping["control_category"]
        .replace("", "Not a healthy control")
        .value_counts()
        .to_dict()
    )

    summary = {
        "mapping_samples": len(mapping),
        "expression_matrix_samples": len(expression_samples),
        "response_associated_samples": len(response_sample_metadata),
        "response_samples_present_in_mapping": int(
            response_mapping["present_in_mapping"].sum()
        ),
        "response_samples_present_in_expression": int(
            response_mapping["present_in_expression"].sum()
        ),
        "response_samples_matched_to_mapping_and_expression": len(
            matched_response_samples
        ),
        "response_samples_missing_expression": len(
            unmatched_response_samples
        ),
        "response_samples_missing_mapping": len(
            response_samples_missing_mapping
        ),
        "healthy_controls_in_mapping": len(healthy_controls),
        "healthy_controls_in_expression": len(
            healthy_controls_in_expression
        ),
        "healthy_controls_without_expression": len(
            healthy_controls_without_expression
        ),
        "healthy_controls_with_drug_response": len(
            healthy_controls_with_drug_response
        ),
        "non_control_samples": len(non_control_samples),
        "provisional_aml_analysis_candidates": len(aml_candidates),
        "mapping_excluded_non_control_samples": len(
            mapping_excluded_non_controls
        ),
        "unclassified_samples": len(unclassified_samples),
        "expression_samples_without_response": len(
            expression_without_response_df
        ),
    }

    summary_df = pd.DataFrame(
        summary.items(),
        columns=["metric", "count"]
    )

    summary_df.to_csv(
        output_dir / "sample_metadata_summary.csv",
        index=False
    )

    category_summary = pd.DataFrame(
        category_counts.items(),
        columns=["mapping_category", "sample_count"]
    )

    category_summary.to_csv(
        output_dir / "control_category_summary.csv",
        index=False
    )

    # ---------------------------------------------------------
    # 11. Print summary
    # ---------------------------------------------------------

    print("\n--- BeatAML sample metadata summary ---\n")

    for metric, count in summary.items():
        print(f"{metric}: {count}")

    print("\n--- Healthy control categories ---\n")

    for category, count in category_counts.items():
        print(f"{category}: {count}")

    print(f"\nOutputs saved to: {output_dir}")


if __name__ == "__main__":
    main()
