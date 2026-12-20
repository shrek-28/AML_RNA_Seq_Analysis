#!/usr/bin/env python3

import argparse
import os
import sys

import pandas as pd


def load_data(filepath):

    if not os.path.exists(filepath):
        raise FileNotFoundError(f"File not found: {filepath}")

    extension = os.path.splitext(filepath)[1].lower()

    if extension == ".csv":
        df = pd.read_csv(filepath)

    elif extension in [".tsv", ".txt"]:
        df = pd.read_csv(filepath, sep="\t")

    elif extension in [".xlsx", ".xls"]:
        df = pd.read_excel(filepath)

    else:
        raise ValueError(
            "Unsupported format. Use CSV, TSV, TXT or XLSX."
        )

    # Clean column names
    df.columns = df.columns.astype(str).str.strip()

    return df


def validate_columns(df):

    required_columns = ["inhibitor", "type"]

    missing = [
        col for col in required_columns
        if col not in df.columns
    ]

    if missing:
        raise ValueError(
            f"Required columns missing: {missing}"
        )


def summarise_column(df, column, output_path):

    summary = (
        df[column]
        .fillna("<MISSING>")
        .astype(str)
        .str.strip()
        .value_counts(dropna=False)
        .reset_index()
    )

    summary.columns = [column, "record_count"]

    summary["percentage"] = (
        summary["record_count"] / len(df) * 100
    ).round(2) if len(df) else 0

    summary.to_csv(output_path, index=False)

    return summary


def filter_treatment_records(df):

    df = df.copy()

    # Standardise treatment labels for comparison
    treatment_type = (
        df["type"]
        .fillna("")
        .astype(str)
        .str.strip()
        .str.lower()
    )

    single_agent_mask = treatment_type == "single-agent"

    missing_mask = treatment_type == ""

    single_agent = df[single_agent_mask].copy()

    non_single_agent = df[
        (~single_agent_mask) & (~missing_mask)
    ].copy()

    unclassified = df[missing_mask].copy()

    return single_agent, non_single_agent, unclassified


def create_filtering_summary(
    original,
    single_agent,
    non_single_agent,
    unclassified
):

    categories = {
        "original_records": len(original),
        "single_agent_records": len(single_agent),
        "other_treatment_type_records": len(non_single_agent),
        "missing_treatment_type_records": len(unclassified),
    }

    summary = pd.DataFrame(
        list(categories.items()),
        columns=["category", "record_count"]
    )

    summary["percentage"] = (
        summary["record_count"] / len(original) * 100
    ).round(2) if len(original) else 0

    return summary


def main():

    parser = argparse.ArgumentParser(
        description="Filter Beat AML single-agent drug-response records."
    )

    parser.add_argument(
        "--input",
        required=True,
        help="Path to drug-response dataset."
    )

    parser.add_argument(
        "--output_dir",
        default="results/week1/task3",
        help="Output directory."
    )

    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    print("\nLoading Beat AML drug-response dataset...")

    df = load_data(args.input)

    print(f"Original dimensions: {df.shape}")

    validate_columns(df)

    # Inspect treatment type values before filtering
    treatment_summary = summarise_column(
        df,
        "type",
        os.path.join(
            args.output_dir,
            "treatment_type_summary.csv"
        )
    )

    print("\nTreatment types identified:")
    print(treatment_summary.to_string(index=False))

    # Separate treatment records
    single_agent, non_single_agent, unclassified = (
        filter_treatment_records(df)
    )

    # Save filtered datasets
    single_agent.to_csv(
        os.path.join(
            args.output_dir,
            "single_agent_response.csv"
        ),
        index=False
    )

    non_single_agent.to_csv(
        os.path.join(
            args.output_dir,
            "non_single_agent_response.csv"
        ),
        index=False
    )

    unclassified.to_csv(
        os.path.join(
            args.output_dir,
            "unclassified_response.csv"
        ),
        index=False
    )

    # Summarise drug labels in single-agent records
    drug_summary = (
        single_agent["inhibitor"]
        .fillna("<MISSING>")
        .astype(str)
        .str.strip()
        .value_counts(dropna=False)
        .reset_index()
    )

    drug_summary.columns = [
        "inhibitor",
        "record_count"
    ]

    drug_summary["percentage"] = (
        drug_summary["record_count"]
        / len(single_agent) * 100
    ).round(2) if len(single_agent) else 0

    drug_summary.to_csv(
        os.path.join(
            args.output_dir,
            "drug_name_summary.csv"
        ),
        index=False
    )

    # Inspect train/test or other status categories
    status_summary = summarise_column(
        single_agent,
        "status",
        os.path.join(
            args.output_dir,
            "status_summary.csv"
        )
    )

    # Generate audit report
    filtering_summary = create_filtering_summary(
        df,
        single_agent,
        non_single_agent,
        unclassified
    )

    filtering_summary.to_csv(
        os.path.join(
            args.output_dir,
            "filtering_summary.csv"
        ),
        index=False
    )

    # Console report
    print("\n========== FILTERING RESULTS ==========")

    print(f"Original records: {len(df)}")
    print(f"Single-agent records: {len(single_agent)}")
    print(f"Other treatment records: {len(non_single_agent)}")
    print(f"Unclassified records: {len(unclassified)}")

    print("\nSingle-agent records by status:")
    print(status_summary.to_string(index=False))

    print("\nTop 20 inhibitors:")
    print(drug_summary.head(20).to_string(index=False))

    print("\nOutputs saved to:")
    print(os.path.abspath(args.output_dir))


if __name__ == "__main__":
    main()
