
#!/usr/bin/env python3

import argparse
from pathlib import Path

import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(
        description="Match BeatAML mutation records to RNA-seq specimens."
    )

    parser.add_argument(
        "--mutation",
        required=True,
        help="Tab-delimited mutation file.",
    )

    parser.add_argument(
        "--mapping",
        required=True,
        help="Sample mapping CSV.",
    )

    parser.add_argument(
        "--metadata",
        required=True,
        help="Integrated specimen metadata CSV from Script 23.",
    )

    parser.add_argument(
        "--outdir",
        default="data/mutation_matching",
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


def read_csv(path, label):
    df = pd.read_csv(path, low_memory=False)
    df.columns = df.columns.str.strip()

    if df.empty:
        raise ValueError(f"{label} is empty: {path}")

    return df


def main():
    args = parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print("\nLoading mutation data...")

    mutation = pd.read_csv(
        args.mutation,
        sep="\t",
        low_memory=False,
    )

    mutation.columns = mutation.columns.str.strip()

    print("Mutation records:", f"{len(mutation):,}")
    print("Mutation columns:", len(mutation.columns))

    required_mutation = {
        "dbgap_sample_id",
        "gene",
        "variant_classification",
        "tumor_only",
    }

    missing = required_mutation - set(mutation.columns)

    if missing:
        raise ValueError(
            f"Mutation file missing required columns: {sorted(missing)}"
        )

    print("\nLoading sample mapping...")

    mapping = read_csv(args.mapping, "Mapping")

    required_mapping = {
        "dbgap_dnaseq_sample",
        "dbgap_rnaseq_sample",
        "dbgap_subject_id",
    }

    missing = required_mapping - set(mapping.columns)

    if missing:
        raise ValueError(
            f"Mapping file missing columns: {sorted(missing)}"
        )

    for column in required_mapping:
        mapping[column] = clean_text(mapping[column])

    mapping = mapping.dropna(
        subset=["dbgap_dnaseq_sample"]
    )

    # Keep unique DNA-RNA-subject relationships.
    dna_rna = mapping[
        [
            "dbgap_dnaseq_sample",
            "dbgap_rnaseq_sample",
            "dbgap_subject_id",
        ]
    ].drop_duplicates()

    # Identify DNA samples mapping to multiple RNA samples.
    mapping_summary = (
        dna_rna.groupby("dbgap_dnaseq_sample")
        .agg(
            unique_rna_samples=(
                "dbgap_rnaseq_sample",
                "nunique",
            ),
            unique_subjects=(
                "dbgap_subject_id",
                "nunique",
            ),
        )
        .reset_index()
    )

    mapping_summary["mapping_status"] = "unmapped"

    mapping_summary.loc[
        mapping_summary["unique_rna_samples"] == 1,
        "mapping_status",
    ] = "unique"

    mapping_summary.loc[
        mapping_summary["unique_rna_samples"] > 1,
        "mapping_status",
    ] = "ambiguous"

    # Only DNA IDs with exactly one non-missing RNA ID are safe to map.
    unique_dna = mapping_summary.loc[
        mapping_summary["unique_rna_samples"] == 1,
        "dbgap_dnaseq_sample",
    ]

    unique_mapping = dna_rna[
        dna_rna["dbgap_dnaseq_sample"].isin(unique_dna)
        & dna_rna["dbgap_rnaseq_sample"].notna()
    ].drop_duplicates(
        subset=["dbgap_dnaseq_sample"]
    )

    print("\nDNA-to-RNA mapping:")
    print(
        mapping_summary["mapping_status"]
        .value_counts()
        .to_string()
    )

    # Prepare mutation identifiers.
    mutation["dbgap_sample_id"] = clean_text(
        mutation["dbgap_sample_id"]
    )

    mutation = mutation.dropna(
        subset=["dbgap_sample_id"]
    ).copy()

    mutation = mutation.rename(
        columns={
            "dbgap_sample_id": "dbgap_dnaseq_sample"
        }
    )

    print("\nMatching mutation records to DNA samples...")

    # Attach mapping status to mutation records.
    mutation = mutation.merge(
        mapping_summary[
            [
                "dbgap_dnaseq_sample",
                "mapping_status",
            ]
        ],
        on="dbgap_dnaseq_sample",
        how="left",
        validate="many_to_one",
    )

    mutation["mapping_status"] = (
        mutation["mapping_status"].fillna("unmapped")
    )

    # Assign RNA ID only where mapping is unique.
    mutation = mutation.merge(
        unique_mapping[
            [
                "dbgap_dnaseq_sample",
                "dbgap_rnaseq_sample",
                "dbgap_subject_id",
            ]
        ],
        on="dbgap_dnaseq_sample",
        how="left",
        validate="many_to_one",
        suffixes=("", "_mapping"),
    )

    # Preserve only records with a unique RNA assignment
    # in the mapped variant-level file.
    matched = mutation[
        mutation["mapping_status"] == "unique"
    ].copy()

    matched.to_csv(
        outdir / "mutation_variants_matched_to_rna.csv",
        index=False,
    )

    # Save unresolved records separately.
    unresolved = mutation[
        mutation["mapping_status"] != "unique"
    ].copy()

    unresolved.to_csv(
        outdir / "mutation_variants_unresolved.csv",
        index=False,
    )

    # Mapping summary.
    mapping_summary.to_csv(
        outdir / "dna_rna_mapping_summary.csv",
        index=False,
    )

    # Load integrated metadata.
    print("\nLoading integrated specimen metadata...")

    metadata = read_csv(
        args.metadata,
        "Integrated specimen metadata",
    )

    metadata["dbgap_rnaseq_sample"] = clean_text(
        metadata["dbgap_rnaseq_sample"]
    )

    if metadata["dbgap_rnaseq_sample"].duplicated().any():
        raise ValueError(
            "Integrated metadata contains duplicate RNA specimen IDs."
        )

    # Summarise variants per RNA specimen.
    if matched.empty:
        variant_summary = pd.DataFrame(
            columns=[
                "dbgap_rnaseq_sample",
                "mutation_record_count",
                "unique_genes",
                "unique_variant_classifications",
            ]
        )
    else:
        matched["gene"] = clean_text(matched["gene"])
        matched["variant_classification"] = clean_text(
            matched["variant_classification"]
        )

        variant_summary = (
            matched.groupby("dbgap_rnaseq_sample")
            .agg(
                mutation_record_count=("gene", "size"),
                unique_genes=("gene", "nunique"),
                unique_variant_classifications=(
                    "variant_classification",
                    "nunique",
                ),
            )
            .reset_index()
        )

    # Count tumour-only and non-tumour-only records.
    tumor_only_counts = matched.copy()

    tumor_only_counts["tumor_only_clean"] = (
        tumor_only_counts["tumor_only"]
        .astype("string")
        .str.strip()
        .str.lower()
    )

    tumor_only_counts["is_tumor_only"] = (
        tumor_only_counts["tumor_only_clean"]
        .isin(["1", "true", "yes"])
    )

    tumor_summary = (
        tumor_only_counts.groupby("dbgap_rnaseq_sample")
        .agg(
            tumor_only_variant_records=("is_tumor_only", "sum"),
            non_tumor_only_variant_records=(
                "is_tumor_only",
                lambda x: int((~x).sum()),
            ),
        )
        .reset_index()
    )

    # Integrate mutation availability into specimen metadata.
    metadata = metadata.merge(
        variant_summary,
        on="dbgap_rnaseq_sample",
        how="left",
        validate="one_to_one",
    )

    metadata = metadata.merge(
        tumor_summary,
        on="dbgap_rnaseq_sample",
        how="left",
        validate="one_to_one",
    )

    count_columns = [
        "mutation_record_count",
        "unique_genes",
        "unique_variant_classifications",
        "tumor_only_variant_records",
        "non_tumor_only_variant_records",
    ]

    for column in count_columns:
        metadata[column] = (
            metadata[column].fillna(0).astype(int)
        )

    metadata["mutation_data_available"] = (
        metadata["mutation_record_count"] > 0
    )

    metadata.to_csv(
        outdir / "integrated_specimen_metadata_with_mutations.csv",
        index=False,
    )

    # Summarise mutation coverage.
    total_specimens = len(metadata)

    mutation_available = int(
        metadata["mutation_data_available"].sum()
    )

    aml = metadata[
        metadata["cohort_class"] == "AML_related"
    ]

    aml_mutation_available = int(
        aml["mutation_data_available"].sum()
    )

    summary = pd.DataFrame([
        {
            "metric": "total_specimens",
            "value": total_specimens,
        },
        {
            "metric": "specimens_with_mutation_records",
            "value": mutation_available,
        },
        {
            "metric": "specimens_without_mutation_records",
            "value": total_specimens - mutation_available,
        },
        {
            "metric": "aml_related_specimens",
            "value": len(aml),
        },
        {
            "metric": "aml_related_with_mutation_records",
            "value": aml_mutation_available,
        },
        {
            "metric": "aml_related_without_mutation_records",
            "value": len(aml) - aml_mutation_available,
        },
        {
            "metric": "matched_variant_records",
            "value": len(matched),
        },
        {
            "metric": "unresolved_variant_records",
            "value": len(unresolved),
        },
    ])

    summary.to_csv(
        outdir / "mutation_matching_summary.csv",
        index=False,
    )

    # Variant classification inventory.
    classification_summary = (
        matched["variant_classification"]
        .value_counts(dropna=False)
        .rename_axis("variant_classification")
        .reset_index(name="record_count")
    )

    classification_summary.to_csv(
        outdir / "variant_classification_summary.csv",
        index=False,
    )

    print("\n========== MUTATION MATCHING SUMMARY ==========")
    print(summary.to_string(index=False))

    print("\nMutation availability:")
    print(
        metadata["mutation_data_available"]
        .value_counts()
        .to_string()
    )

    print("\nVariant classifications:")
    print(classification_summary.to_string(index=False))

    print("\nOutputs saved to:", outdir.resolve())


if __name__ == "__main__":
    main()
