
#!/usr/bin/env python3

"""
Script 23: Build integrated specimen-level BeatAML cohort metadata.

Combines:
- Sample mapping
- Clinical metadata matching
- Normalised expression availability
- Raw-count expression availability
- IC50-eligible response availability
- AUC-eligible response availability

One row per RNA-seq specimen.

Does not:
- Perform mutation matching.
- Collapse multiple specimens from the same patient.
- Automatically classify unrecognised diagnoses as AML.
- Modify or filter the original response datasets.
"""

import argparse
from pathlib import Path

import pandas as pd


HEALTHY_CONTROLS = {
    "Healthy Individual BM MNC",
    "Healthy pooled CD34+",
    "Healthy Individual CD34+",
}


def parse_args():
    parser = argparse.ArgumentParser(
        description="Build integrated BeatAML specimen-level cohort metadata."
    )

    parser.add_argument(
        "--mapping",
        required=True,
        help="Sample mapping CSV.",
    )

    parser.add_argument(
        "--clinical",
        required=True,
        help="Clinical metadata matched to provisional candidates CSV.",
    )

    parser.add_argument(
        "--norm-expression",
        required=True,
        help="Normalised expression matrix (tab-delimited).",
    )

    parser.add_argument(
        "--raw-counts",
        required=True,
        help="Raw-count expression matrix (tab-delimited).",
    )

    parser.add_argument(
        "--ic50",
        required=True,
        help="IC50-eligible response CSV.",
    )

    parser.add_argument(
        "--auc",
        required=True,
        help="AUC-eligible response CSV.",
    )

    parser.add_argument(
        "--outdir",
        default="data/cohort_metadata",
        help="Output directory.",
    )

    return parser.parse_args()


def clean_text(series):
    return (
        series.astype("string")
        .str.strip()
        .replace({
            "": pd.NA,
            "nan": pd.NA,
            "None": pd.NA,
        })
    )


def read_csv_checked(path, label):
    df = pd.read_csv(path, low_memory=False)
    df.columns = df.columns.str.strip()

    if df.empty:
        raise ValueError(f"{label} is empty: {path}")

    return df


def get_expression_sample_ids(path):
    """
    Read only the header. The expression matrix itself is not loaded
    into memory.
    """

    header = pd.read_csv(
        path,
        sep="\t",
        nrows=0,
    )

    annotation_columns = {
        "stable_id",
        "display_label",
        "description",
        "biotype",
    }

    sample_ids = [
        str(column).strip()
        for column in header.columns
        if column not in annotation_columns
    ]

    return set(sample_ids)


def classify_diagnosis(value):
    """
    Classify using the broad diagnosis at specimen acquisition.

    Unrecognised or missing categories remain unresolved.
    """

    if pd.isna(value):
        return "Unclassified"

    diagnosis = str(value).strip().upper()

    if not diagnosis:
        return "Unclassified"

    if "AMBIGUOUS LINEAGE" in diagnosis:
        return "Acute_leukaemia_ambiguous_lineage"

    if (
        "MYELODYSPLASTIC" in diagnosis
        and "MYELOPROLIFERATIVE" in diagnosis
    ):
        return "MDS_MPN"

    if "MYELODYSPLASTIC" in diagnosis:
        return "MDS"

    if "MYELOPROLIFERATIVE" in diagnosis:
        return "MPN"

    if (
        "ACUTE MYELOID LEUK" in diagnosis
        or "(AML)" in diagnosis
    ):
        return "AML_related"

    return "Other_unclassified"


def prepare_mapping(mapping):
    required = {
        "dbgap_subject_id",
        "dbgap_rnaseq_sample",
        "dbgap_dnaseq_sample",
        "rna_control",
        "rna_include_in_analysis",
    }

    missing = required - set(mapping.columns)

    if missing:
        raise ValueError(
            f"Mapping file missing columns: {sorted(missing)}"
        )

    mapping = mapping.copy()

    for column in required:
        mapping[column] = clean_text(mapping[column])

    return mapping


def get_candidates(mapping):
    """
    Reproduce the provisional candidate definition from Script 18.
    """

    candidates = mapping[
        mapping["dbgap_rnaseq_sample"].notna()
        & mapping["rna_include_in_analysis"]
        .str.lower()
        .isin(["yes", "true", "1"])
        & ~mapping["rna_control"].isin(HEALTHY_CONTROLS)
    ].copy()

    # Check that each RNA specimen has one consistent subject assignment.
    subject_counts = (
        candidates.groupby("dbgap_rnaseq_sample")[
            "dbgap_subject_id"
        ].nunique(dropna=True)
    )

    conflicting = subject_counts[subject_counts > 1]

    if not conflicting.empty:
        raise ValueError(
            "Some RNA samples map to multiple subjects. "
            "Investigate before proceeding. Examples: "
            f"{conflicting.index[:10].tolist()}"
        )

    # Preserve one mapping row per RNA specimen.
    candidates = candidates.drop_duplicates(
        subset=["dbgap_rnaseq_sample"]
    )

    return candidates



def prepare_clinical(clinical):
    if "dbgap_rnaseq_sample" not in clinical.columns:
        raise ValueError(
            "Clinical matched file lacks dbgap_rnaseq_sample."
        )

    clinical = clinical.copy()

    clinical["dbgap_rnaseq_sample"] = clean_text(
        clinical["dbgap_rnaseq_sample"]
    )

    # Records without RNA-seq IDs cannot be matched to specimens.
    missing_rna = clinical[
        clinical["dbgap_rnaseq_sample"].isna()
    ]

    print(
        "Clinical records without RNA-seq ID:",
        len(missing_rna),
    )

    clinical = clinical[
        clinical["dbgap_rnaseq_sample"].notna()
    ].copy()

    # Resolve subject ID from the clinical file where available.
    if "dbgap_subject_id_clinical" in clinical.columns:
        clinical["clinical_subject_id"] = clean_text(
            clinical["dbgap_subject_id_clinical"]
        )
    elif "dbgap_subject_id" in clinical.columns:
        clinical["clinical_subject_id"] = clean_text(
            clinical["dbgap_subject_id"]
        )
    else:
        clinical["clinical_subject_id"] = pd.NA

    desired_columns = [
        "dbgap_rnaseq_sample",
        "clinical_subject_id",
        "specificDxAtAcquisition",
        "dxAtSpecimenAcquisition",
        "diseaseStageAtSpecimenCollection",
        "specimenGroups",
        "specimenType",
        "ageAtSpecimenAcquisition",
        "ageAtDiagnosis",
        "isRelapse",
        "isDenovo",
        "isTransformed",
        "ELN2017",
        "consensus_sex",
        "blastPercentage",
        "variantSummary",
    ]

    available = [
        column for column in desired_columns
        if column in clinical.columns
    ]

    clinical = clinical[available].copy()

    # Check duplicates only among records with valid RNA identifiers.
    duplicate_ids = clinical[
        clinical["dbgap_rnaseq_sample"].duplicated(keep=False)
    ]

    if not duplicate_ids.empty:
        duplicate_summary = (
            duplicate_ids.groupby("dbgap_rnaseq_sample")
            .size()
            .sort_values(ascending=False)
        )

        raise ValueError(
            "Multiple clinical records exist for the same RNA specimen. "
            "Investigate before proceeding. Examples: "
            f"{duplicate_summary.head(10).to_dict()}"
        )

    print(
        "Unique clinical RNA specimens:",
        clinical["dbgap_rnaseq_sample"].nunique(),
    )

    return clinical


def prepare_response_availability(path, endpoint):
    response = read_csv_checked(path, f"{endpoint} response")

    required = {
        "dbgap_rnaseq_sample",
        "inhibitor",
    }

    missing = required - set(response.columns)

    if missing:
        raise ValueError(
            f"{endpoint} response file missing columns: "
            f"{sorted(missing)}"
        )

    response["dbgap_rnaseq_sample"] = clean_text(
        response["dbgap_rnaseq_sample"]
    )

    response = response.dropna(
        subset=["dbgap_rnaseq_sample"]
    )

    availability = (
        response.groupby("dbgap_rnaseq_sample")
        .agg(
            **{
                f"{endpoint}_response_records": (
                    "inhibitor",
                    "size",
                ),
                f"{endpoint}_unique_drugs": (
                    "inhibitor",
                    "nunique",
                ),
            }
        )
        .reset_index()
    )

    availability[f"{endpoint}_response_available"] = True

    return availability


def main():
    args = parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print("\nLoading mapping and clinical metadata...")

    mapping = read_csv_checked(
        args.mapping,
        "Mapping",
    )

    mapping = prepare_mapping(mapping)

    clinical = read_csv_checked(
        args.clinical,
        "Matched clinical metadata",
    )

    clinical = prepare_clinical(clinical)

    print("Identifying provisional candidates...")

    candidates = get_candidates(mapping)

    print(
        f"Provisional candidate specimens: "
        f"{len(candidates):,}"
    )

    print("\nInspecting expression matrix headers...")

    norm_samples = get_expression_sample_ids(
        args.norm_expression
    )

    count_samples = get_expression_sample_ids(
        args.raw_counts
    )

    print(
        f"Normalised expression samples: "
        f"{len(norm_samples):,}"
    )

    print(
        f"Raw-count expression samples: "
        f"{len(count_samples):,}"
    )

    # Merge clinical information.
    print("\nIntegrating clinical metadata...")

    metadata = candidates.merge(
        clinical,
        on="dbgap_rnaseq_sample",
        how="left",
        validate="one_to_one",
        indicator="clinical_merge_status",
    )

    metadata["clinical_metadata_available"] = (
        metadata["clinical_merge_status"].eq("both")
    )

    metadata = metadata.drop(
        columns=["clinical_merge_status"]
    )

    # Preserve mapping subject ID as the primary subject identifier.
    metadata = metadata.rename(
        columns={
            "dbgap_subject_id": "mapping_subject_id",
            "dbgap_dnaseq_sample": "mapping_dnaseq_sample",
        }
    )

    metadata["dbgap_subject_id"] = (
        metadata["clinical_subject_id"]
        .fillna(metadata["mapping_subject_id"])
    )

    metadata["dbgap_dnaseq_sample"] = (
        metadata["mapping_dnaseq_sample"]
    )

    # Diagnosis classification.
    if "dxAtSpecimenAcquisition" not in metadata.columns:
        raise ValueError(
            "dxAtSpecimenAcquisition is missing from matched clinical data."
        )

    metadata["cohort_class"] = (
        metadata["dxAtSpecimenAcquisition"]
        .apply(classify_diagnosis)
    )

    # Expression availability.
    metadata["normalised_expression_available"] = (
        metadata["dbgap_rnaseq_sample"].isin(norm_samples)
    )

    metadata["raw_counts_available"] = (
        metadata["dbgap_rnaseq_sample"].isin(count_samples)
    )

    # Healthy-control status.
    metadata["healthy_control"] = (
        metadata["rna_control"].isin(HEALTHY_CONTROLS)
    )

    # Response availability.
    print("\nIntegrating IC50 response availability...")

    ic50_availability = prepare_response_availability(
        args.ic50,
        "ic50",
    )

    metadata = metadata.merge(
        ic50_availability,
        on="dbgap_rnaseq_sample",
        how="left",
        validate="one_to_one",
    )

    print("Integrating AUC response availability...")

    auc_availability = prepare_response_availability(
        args.auc,
        "auc",
    )

    metadata = metadata.merge(
        auc_availability,
        on="dbgap_rnaseq_sample",
        how="left",
        validate="one_to_one",
    )

    for column in [
        "ic50_response_available",
        "auc_response_available",
    ]:
        metadata[column] = (
            metadata[column].fillna(False).astype(bool)
        )

    for column in [
        "ic50_response_records",
        "ic50_unique_drugs",
        "auc_response_records",
        "auc_unique_drugs",
    ]:
        metadata[column] = (
            metadata[column].fillna(0).astype(int)
        )

    # Explicit analysis eligibility flags.
    metadata["aml_related"] = (
        metadata["cohort_class"] == "AML_related"
    )

    metadata["aml_ic50_analysis_candidate"] = (
        metadata["aml_related"]
        & metadata["normalised_expression_available"]
        & metadata["raw_counts_available"]
        & metadata["ic50_response_available"]
    )

    metadata["aml_auc_analysis_candidate"] = (
        metadata["aml_related"]
        & metadata["normalised_expression_available"]
        & metadata["raw_counts_available"]
        & metadata["auc_response_available"]
    )

    # Output integrated metadata.
    metadata = metadata.sort_values(
        ["dbgap_subject_id", "dbgap_rnaseq_sample"],
        na_position="last",
    )

    metadata.to_csv(
        outdir / "integrated_specimen_metadata.csv",
        index=False,
    )

    # Cohort classification summary.
    cohort_summary = (
        metadata["cohort_class"]
        .value_counts(dropna=False)
        .rename_axis("cohort_class")
        .reset_index(name="specimen_count")
    )

    cohort_summary.to_csv(
        outdir / "cohort_classification_summary.csv",
        index=False,
    )

    # Availability summary.
    availability_columns = [
        "clinical_metadata_available",
        "normalised_expression_available",
        "raw_counts_available",
        "ic50_response_available",
        "auc_response_available",
        "aml_ic50_analysis_candidate",
        "aml_auc_analysis_candidate",
    ]

    availability_summary = pd.DataFrame(
        [
            {
                "availability": column,
                "specimen_count": int(metadata[column].sum()),
                "percentage": round(
                    metadata[column].mean() * 100,
                    2,
                ),
            }
            for column in availability_columns
        ]
    )

    availability_summary.to_csv(
        outdir / "specimen_data_availability_summary.csv",
        index=False,
    )

    # Subject-level repeated specimen inventory.
    repeated = (
        metadata.groupby("dbgap_subject_id")
        .agg(
            specimen_count=("dbgap_rnaseq_sample", "nunique"),
            rna_sample_ids=(
                "dbgap_rnaseq_sample",
                lambda x: ";".join(
                    sorted(x.dropna().unique())
                ),
            ),
        )
        .reset_index()
    )

    repeated = repeated[
        repeated["specimen_count"] > 1
    ]

    repeated.to_csv(
        outdir / "repeated_subject_specimens.csv",
        index=False,
    )

    # Candidates without clinical metadata.
    metadata[
        ~metadata["clinical_metadata_available"]
    ].to_csv(
        outdir / "specimens_without_clinical_metadata.csv",
        index=False,
    )

    # Final console report.
    print("\n========== COHORT METADATA SUMMARY ==========")

    print(f"Total candidate specimens: {len(metadata):,}")

    print("\nDiagnosis classification:")
    print(cohort_summary.to_string(index=False))

    print("\nData availability:")
    print(availability_summary.to_string(index=False))

    print(
        "\nUnique subjects:",
        metadata["dbgap_subject_id"].nunique(),
    )

    print(
        "Subjects with multiple specimens:",
        len(repeated),
    )

    print("\nOutputs saved to:", outdir.resolve())


if __name__ == "__main__":
    main()
