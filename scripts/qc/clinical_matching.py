
#!/usr/bin/env python3

"""
Script 21: Match BeatAML clinical metadata to provisional AML specimens.

Workflow:
1. Load clinical metadata and sample mapping.
2. Define provisional AML candidates from mapping annotations.
3. Match clinical records directly using dbgap_rnaseq_sample.
4. Recover missing RNA-seq IDs using an unambiguous DNA-to-RNA mapping.
5. Preserve repeated specimens and clinical records.
6. Identify candidate specimens without clinical metadata.
7. Summarise diagnosis, disease stage, specimen type and matching.

Important:
- Does not collapse multiple specimens from the same patient.
- Does not classify all non-control samples as confirmed AML.
- Does not use subject ID alone to match specimens.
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
        description="Match BeatAML clinical metadata to RNA-seq specimens."
    )

    parser.add_argument(
        "--clinical",
        required=True,
        help="Path to clinical_summary.txt (comma-delimited).",
    )

    parser.add_argument(
        "--mapping",
        required=True,
        help="Path to BeatAML sample mapping CSV.",
    )

    parser.add_argument(
        "--outdir",
        default="data/clinical_matching",
        help="Output directory.",
    )

    return parser.parse_args()


def clean_ids(series):
    """Standardise sample identifiers without changing their meaning."""
    return (
        series.astype("string")
        .str.strip()
        .replace({"": pd.NA, "nan": pd.NA, "None": pd.NA})
    )


def clean_text(series):
    """Standardise text fields for summaries."""
    return (
        series.astype("string")
        .str.strip()
        .replace({"": pd.NA, "nan": pd.NA, "None": pd.NA})
    )


def read_inputs(clinical_path, mapping_path):
    clinical = pd.read_csv(
        clinical_path,
        sep=",",
        low_memory=False,
    )

    mapping = pd.read_csv(
        mapping_path,
        low_memory=False,
    )

    clinical.columns = clinical.columns.str.strip()
    mapping.columns = mapping.columns.str.strip()

    required_clinical = {
        "dbgap_subject_id",
        "dbgap_rnaseq_sample",
        "dbgap_dnaseq_sample",
    }

    required_mapping = {
        "dbgap_subject_id",
        "dbgap_rnaseq_sample",
        "dbgap_dnaseq_sample",
        "rna_control",
        "rna_include_in_analysis",
    }

    missing_clinical = required_clinical - set(clinical.columns)
    missing_mapping = required_mapping - set(mapping.columns)

    if missing_clinical:
        raise ValueError(
            f"Clinical file is missing columns: {sorted(missing_clinical)}"
        )

    if missing_mapping:
        raise ValueError(
            f"Mapping file is missing columns: {sorted(missing_mapping)}"
        )

    return clinical, mapping


def prepare_mapping(mapping):
    mapping = mapping.copy()

    for column in [
        "dbgap_subject_id",
        "dbgap_rnaseq_sample",
        "dbgap_dnaseq_sample",
        "rna_control",
        "rna_include_in_analysis",
    ]:
        mapping[column] = clean_text(mapping[column])

    return mapping


def get_provisional_candidates(mapping):
    """
    Select non-control samples marked for RNA analysis.

    These are provisional candidates, not clinically confirmed AML.
    """

    candidates = mapping[
        mapping["dbgap_rnaseq_sample"].notna()
        & mapping["rna_include_in_analysis"]
        .str.lower()
        .isin(["yes", "true", "1"])
        & ~mapping["rna_control"].isin(HEALTHY_CONTROLS)
    ].copy()

    # One candidate record per RNA-seq specimen.
    candidates = candidates.drop_duplicates(
        subset=["dbgap_rnaseq_sample"]
    )

    return candidates


def build_dna_to_rna_bridge(mapping):
    """
    Build DNA-to-RNA relationships.

    Only DNA identifiers with exactly one unique RNA-seq identifier
    are eligible for recovery.
    """

    bridge_source = mapping[
        mapping["dbgap_dnaseq_sample"].notna()
        & mapping["dbgap_rnaseq_sample"].notna()
    ][
        [
            "dbgap_dnaseq_sample",
            "dbgap_rnaseq_sample",
        ]
    ].drop_duplicates()

    bridge = (
        bridge_source.groupby("dbgap_dnaseq_sample")[
            "dbgap_rnaseq_sample"
        ]
        .agg(lambda x: sorted(x.unique().tolist()))
        .reset_index(name="rna_ids")
    )

    bridge["number_of_rna_ids"] = bridge["rna_ids"].str.len()

    bridge["recovered_rna_id"] = bridge["rna_ids"].apply(
        lambda x: x[0] if len(x) == 1 else pd.NA
    )

    bridge["bridge_status"] = bridge["number_of_rna_ids"].map(
        lambda n: (
            "unique_mapping"
            if n == 1
            else "ambiguous_mapping"
            if n > 1
            else "no_mapping"
        )
    )

    return bridge


def recover_missing_rna_ids(clinical, bridge):
    clinical = clinical.copy()

    clinical["dbgap_rnaseq_sample"] = clean_ids(
        clinical["dbgap_rnaseq_sample"]
    )

    clinical["dbgap_dnaseq_sample"] = clean_ids(
        clinical["dbgap_dnaseq_sample"]
    )

    clinical["clinical_record_id"] = range(1, len(clinical) + 1)

    clinical["rna_id_source"] = pd.NA
    clinical["rna_mapping_status"] = pd.NA

    direct_match = clinical["dbgap_rnaseq_sample"].notna()

    clinical.loc[direct_match, "rna_id_source"] = "clinical_direct"
    clinical.loc[direct_match, "rna_mapping_status"] = "direct_rna_id"

    # Recover only records where the clinical RNA identifier is missing.
    missing_rna = ~direct_match

    recovery_bridge = bridge[
        [
            "dbgap_dnaseq_sample",
            "recovered_rna_id",
            "bridge_status",
        ]
    ].copy()

    recovery_bridge = recovery_bridge.drop_duplicates(
        subset=["dbgap_dnaseq_sample"]
    )

    clinical = clinical.merge(
        recovery_bridge,
        on="dbgap_dnaseq_sample",
        how="left",
        validate="many_to_one",
    )

    unique_recovery = (
        missing_rna
        & clinical["bridge_status"].eq("unique_mapping")
    )

    ambiguous_recovery = (
        missing_rna
        & clinical["bridge_status"].eq("ambiguous_mapping")
    )

    no_recovery = (
        missing_rna
        & ~clinical["bridge_status"].eq("unique_mapping")
        & ~clinical["bridge_status"].eq("ambiguous_mapping")
    )

    clinical.loc[
        unique_recovery,
        "dbgap_rnaseq_sample",
    ] = clinical.loc[
        unique_recovery,
        "recovered_rna_id",
    ]

    clinical.loc[
        unique_recovery,
        "rna_id_source",
    ] = "mapping_dna_recovery"

    clinical.loc[
        unique_recovery,
        "rna_mapping_status",
    ] = "recovered_unique_mapping"

    clinical.loc[
        ambiguous_recovery,
        "rna_mapping_status",
    ] = "ambiguous_dna_to_rna_mapping"

    clinical.loc[
        no_recovery,
        "rna_mapping_status",
    ] = "no_unique_rna_mapping"

    clinical = clinical.drop(
        columns=["recovered_rna_id", "bridge_status"],
        errors="ignore",
    )

    return clinical


def match_clinical_to_candidates(clinical, candidates):
    candidate_ids = set(
        candidates["dbgap_rnaseq_sample"].dropna()
    )

    clinical = clinical.copy()

    clinical["candidate_match"] = (
        clinical["dbgap_rnaseq_sample"].isin(candidate_ids)
    )

    matched = clinical[
        clinical["candidate_match"]
    ].copy()

    unmatched = clinical[
        ~clinical["candidate_match"]
    ].copy()

    # Attach specimen-level mapping metadata.
    candidate_metadata = candidates.drop_duplicates(
        subset=["dbgap_rnaseq_sample"]
    )

    matched = matched.merge(
        candidate_metadata,
        on="dbgap_rnaseq_sample",
        how="left",
        suffixes=("_clinical", "_mapping"),
        validate="many_to_one",
    )

    return matched, unmatched


def create_candidate_availability(candidates, matched):
    clinical_counts = (
        matched.groupby("dbgap_rnaseq_sample")
        .size()
        .rename("clinical_record_count")
        .reset_index()
    )

    availability = candidates.merge(
        clinical_counts,
        on="dbgap_rnaseq_sample",
        how="left",
        validate="one_to_one",
    )

    availability["clinical_record_count"] = (
        availability["clinical_record_count"]
        .fillna(0)
        .astype(int)
    )

    availability["has_clinical_metadata"] = (
        availability["clinical_record_count"] > 0
    )

    return availability


def create_summary_tables(matched, candidates, outdir):
    outdir.mkdir(parents=True, exist_ok=True)

    # Diagnosis at specimen acquisition.
    diagnosis_columns = [
        col for col in [
            "specificDxAtAcquisition",
            "dxAtSpecimenAcquisition",
        ]
        if col in matched.columns
    ]

    for column in diagnosis_columns:
        summary = (
            clean_text(matched[column])
            .fillna("Missing")
            .value_counts(dropna=False)
            .rename_axis(column)
            .reset_index(name="clinical_record_count")
        )

        summary.to_csv(
            outdir / f"{column}_summary.csv",
            index=False,
        )

    # Disease stage.
    if "diseaseStageAtSpecimenCollection" in matched.columns:
        summary = (
            clean_text(
                matched["diseaseStageAtSpecimenCollection"]
            )
            .fillna("Missing")
            .value_counts(dropna=False)
            .rename_axis("diseaseStageAtSpecimenCollection")
            .reset_index(name="clinical_record_count")
        )

        summary.to_csv(
            outdir / "disease_stage_summary.csv",
            index=False,
        )

    # Specimen type.
    if "specimenType" in matched.columns:
        summary = (
            clean_text(matched["specimenType"])
            .fillna("Missing")
            .value_counts(dropna=False)
            .rename_axis("specimenType")
            .reset_index(name="clinical_record_count")
        )

        summary.to_csv(
            outdir / "specimen_type_summary.csv",
            index=False,
        )

    # Repeated specimens per patient.
    patient_column = (
        "dbgap_subject_id_mapping"
        if "dbgap_subject_id_mapping" in matched.columns
        else "dbgap_subject_id"
    )

    if patient_column in matched.columns:
        repeated = (
            candidates.groupby("dbgap_subject_id")
            ["dbgap_rnaseq_sample"]
            .agg(
                specimen_count="nunique",
                rna_sample_ids=lambda x: ";".join(
                    sorted(x.dropna().unique())
                ),
            )
            .reset_index()
        )

        repeated = repeated[
            repeated["specimen_count"] > 1
        ]

        repeated.to_csv(
            outdir / "repeated_patient_specimens.csv",
            index=False,
        )

    # Repeated clinical records for the same RNA specimen.
    repeated_rna = (
        matched.groupby("dbgap_rnaseq_sample")
        .size()
        .rename("clinical_record_count")
        .reset_index()
    )

    repeated_rna = repeated_rna[
        repeated_rna["clinical_record_count"] > 1
    ]

    repeated_rna.to_csv(
        outdir / "repeated_clinical_rna_records.csv",
        index=False,
    )


def main():
    args = parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print("\nLoading clinical and mapping files...")

    clinical, mapping = read_inputs(
        args.clinical,
        args.mapping,
    )

    mapping = prepare_mapping(mapping)

    print(f"Clinical records: {len(clinical):,}")
    print(f"Mapping records: {len(mapping):,}")

    print("\nIdentifying provisional AML candidates...")

    candidates = get_provisional_candidates(mapping)

    print(
        "Provisional candidate RNA-seq samples:",
        f"{candidates['dbgap_rnaseq_sample'].nunique():,}",
    )

    print("\nBuilding DNA-to-RNA bridge...")

    bridge = build_dna_to_rna_bridge(mapping)

    bridge.to_csv(
        outdir / "dna_to_rna_bridge_summary.csv",
        index=False,
    )

    print("\nRecovering missing clinical RNA-seq identifiers...")

    clinical = recover_missing_rna_ids(
        clinical,
        bridge,
    )

    print("\nMatching clinical records to candidates...")

    matched, unmatched = match_clinical_to_candidates(
        clinical,
        candidates,
    )

    availability = create_candidate_availability(
        candidates,
        matched,
    )

    # Save main outputs.
    matched.to_csv(
        outdir / "clinical_metadata_matched_to_aml_candidates.csv",
        index=False,
    )

    unmatched.to_csv(
        outdir / "clinical_records_without_candidate_match.csv",
        index=False,
    )

    availability.to_csv(
        outdir / "aml_candidates_clinical_availability.csv",
        index=False,
    )

    candidates_without_clinical = availability[
        ~availability["has_clinical_metadata"]
    ].copy()

    candidates_without_clinical.to_csv(
        outdir / "aml_candidates_without_clinical_metadata.csv",
        index=False,
    )

    # Produce clinical summaries.
    create_summary_tables(
        matched,
        candidates,
        outdir,
    )

    # Matching summary.
    summary = pd.DataFrame(
        [
            ("clinical_records", len(clinical)),
            (
                "clinical_records_with_direct_rna_id",
                int(clinical["rna_id_source"].eq("clinical_direct").sum()),
            ),
            (
                "clinical_records_with_recovered_rna_id",
                int(
                    clinical["rna_id_source"]
                    .eq("mapping_dna_recovery")
                    .sum()
                ),
            ),
            (
                "clinical_records_with_ambiguous_dna_mapping",
                int(
                    clinical["rna_mapping_status"]
                    .eq("ambiguous_dna_to_rna_mapping")
                    .sum()
                ),
            ),
            (
                "clinical_records_without_unique_rna_mapping",
                int(
                    clinical["rna_mapping_status"]
                    .eq("no_unique_rna_mapping")
                    .sum()
                ),
            ),
            ("provisional_candidate_samples", len(candidates)),
            (
                "candidate_samples_with_clinical_metadata",
                int(availability["has_clinical_metadata"].sum()),
            ),
            (
                "candidate_samples_without_clinical_metadata",
                len(candidates_without_clinical),
            ),
            ("matched_clinical_records", len(matched)),
            ("clinical_records_without_candidate_match", len(unmatched)),
            (
                "unique_matched_rna_samples",
                matched["dbgap_rnaseq_sample"].nunique(),
            ),
            (
                "unique_matched_subjects",
                matched["dbgap_subject_id_clinical"].nunique(),
            ),
        ],
        columns=["metric", "value"],
    )

    summary.to_csv(
        outdir / "clinical_matching_summary.csv",
        index=False,
    )

    print("\n========== CLINICAL MATCHING SUMMARY ==========")
    print(summary.to_string(index=False))

    print("\nOutputs saved to:", outdir.resolve())


if __name__ == "__main__":
    main()
