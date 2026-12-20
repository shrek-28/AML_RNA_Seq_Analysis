#!/usr/bin/env python3

import argparse
import os
import numpy as np
import pandas as pd


# ============================================================
# 1. FILE LOADING
# ============================================================

def load_file(path):
    """Load CSV, TSV or TXT files into a pandas DataFrame."""

    extension = os.path.splitext(path)[1].lower()

    if extension == ".csv":
        return pd.read_csv(path, low_memory=False)

    elif extension in [".tsv", ".txt"]:
        return pd.read_csv(path, sep="\t", low_memory=False)

    elif extension in [".xlsx", ".xls"]:
        return pd.read_excel(path)

    else:
        raise ValueError(f"Unsupported file format: {extension}")


# ============================================================
# 2. BASIC FILE INSPECTION
# ============================================================

def inspect_file(df, dataset_name):
    """
    Report dataset dimensions, column names and data types.
    """

    print(f"\n{'=' * 60}")
    print(f"DATASET: {dataset_name}")
    print(f"{'=' * 60}")

    print(f"Rows: {df.shape[0]:,}")
    print(f"Columns: {df.shape[1]:,}")

    print("\nColumn names:")
    for column in df.columns:
        print(f" - {column}")

    print("\nData types:")
    print(df.dtypes)

    print("\nFirst five records:")
    print(df.head())

    return {
        "dataset": dataset_name,
        "rows": df.shape[0],
        "columns": df.shape[1],
        "duplicate_rows": df.duplicated().sum()
    }


# ============================================================
# 3. MISSINGNESS REPORT
# ============================================================

def missingness_report(df, dataset_name):
    """
    Calculate missing values and missingness percentage
    for every column.
    """

    report = pd.DataFrame({
        "dataset": dataset_name,
        "column": df.columns,
        "missing_count": df.isna().sum().values,
        "missing_percentage": (
            df.isna().mean().values * 100
        ).round(2),
        "non_missing_count": df.notna().sum().values
    })

    return report


# ============================================================
# 4. DUPLICATE REPORT
# ============================================================

def duplicate_report(df, dataset_name):
    """
    Identify complete duplicate rows and report
    duplicated values in individual columns.
    """

    results = []

    complete_duplicates = df.duplicated().sum()

    results.append({
        "dataset": dataset_name,
        "variable": "ALL_COLUMNS",
        "duplicate_count": complete_duplicates
    })

    for column in df.columns:

        duplicate_count = df[column].duplicated().sum()

        results.append({
            "dataset": dataset_name,
            "variable": column,
            "duplicate_count": duplicate_count
        })

    return pd.DataFrame(results)


# ============================================================
# 5. CATEGORICAL SUMMARY
# ============================================================


def categorical_summary(df, dataset_name):
    """
    Summarise categorical variables while excluding
    patient, specimen and sample identifiers.
    """

    identifier_keywords = [
        "id",
        "sample",
        "patient",
        "specimen",
        "subject",
        "rnaseq"
    ]

    results = []

    categorical_columns = df.select_dtypes(
        include=["object", "category", "bool"]
    ).columns

    for column in categorical_columns:

        # Exclude identifier columns
        if any(
            keyword in column.lower()
            for keyword in identifier_keywords
        ):
            continue

        value_counts = df[column].value_counts(
            dropna=False
        )

        for value, count in value_counts.items():

            results.append({
                "dataset": dataset_name,
                "column": column,
                "value": str(value),
                "frequency": count,
                "percentage": round(
                    (count / len(df)) * 100, 2
                ) if len(df) > 0 else 0
            })

    return pd.DataFrame(results)


# ============================================================
# 6. NUMERICAL SUMMARY
# ============================================================

def numerical_summary(df, dataset_name):
    """
    Calculate descriptive statistics for numerical columns.
    """

    numerical_columns = df.select_dtypes(
        include=[np.number]
    ).columns

    if len(numerical_columns) == 0:
        return pd.DataFrame()

    summary = df[numerical_columns].describe().T

    summary = summary.reset_index().rename(
        columns={"index": "column"}
    )

    summary.insert(0, "dataset", dataset_name)

    summary["missing_count"] = (
        df[numerical_columns].isna().sum().values
    )

    summary["unique_values"] = (
        df[numerical_columns].nunique().values
    )

    return summary


# ============================================================
# 7. IDENTIFIER FORMAT INSPECTION
# ============================================================

def identifier_summary(df, dataset_name):
    """
    Inspect columns whose names suggest they contain
    sample, patient or specimen identifiers.
    """

    identifier_keywords = [
        "id", "sample", "patient",
        "specimen", "subject", "rnaseq"
    ]

    results = []

    for column in df.columns:

        if any(
            keyword in str(column).lower()
            for keyword in identifier_keywords
        ):

            values = df[column].dropna().astype(str)

            lengths = values.str.len()

            results.append({
                "dataset": dataset_name,
                "column": column,
                "total_values": len(values),
                "unique_values": values.nunique(),
                "missing_values": df[column].isna().sum(),
                "minimum_length": (
                    lengths.min() if len(lengths) else np.nan
                ),
                "maximum_length": (
                    lengths.max() if len(lengths) else np.nan
                ),
                "example_values": " | ".join(
                    values.drop_duplicates().head(5).tolist()
                )
            })

    return pd.DataFrame(results)


# ============================================================
# 8. MAIN DATASET INSPECTION
# ============================================================

def inspect_dataset(df, dataset_name):

    basic = inspect_file(df, dataset_name)

    missing = missingness_report(df, dataset_name)

    duplicates = duplicate_report(df, dataset_name)

    categorical = categorical_summary(df, dataset_name)

    numerical = numerical_summary(df, dataset_name)

    identifiers = identifier_summary(df, dataset_name)

    return {
        "basic": basic,
        "missingness": missing,
        "duplicates": duplicates,
        "categorical": categorical,
        "numerical": numerical,
        "identifiers": identifiers
    }


# ============================================================
# 9. SAVE REPORTS
# ============================================================

def save_reports(results, output_dir):

    os.makedirs(output_dir, exist_ok=True)

    all_missingness = []
    all_duplicates = []
    all_categorical = []
    all_numerical = []
    all_identifiers = []

    for dataset_name, result in results.items():

        prefix = dataset_name.lower()

        # Individual missingness report
        result["missingness"].to_csv(
            os.path.join(
                output_dir,
                f"{prefix}_missingness.csv"
            ),
            index=False
        )

        # Individual duplicate report
        result["duplicates"].to_csv(
            os.path.join(
                output_dir,
                f"{prefix}_duplicates.csv"
            ),
            index=False
        )

        # Individual categorical report
        result["categorical"].to_csv(
            os.path.join(
                output_dir,
                f"{prefix}_categorical.csv"
            ),
            index=False
        )

        # Individual numerical report
        result["numerical"].to_csv(
            os.path.join(
                output_dir,
                f"{prefix}_numerical.csv"
            ),
            index=False
        )

        # Individual identifier report
        result["identifiers"].to_csv(
            os.path.join(
                output_dir,
                f"{prefix}_identifiers.csv"
            ),
            index=False
        )

        all_missingness.append(result["missingness"])
        all_duplicates.append(result["duplicates"])
        all_categorical.append(result["categorical"])
        all_numerical.append(result["numerical"])
        all_identifiers.append(result["identifiers"])

    # Consolidated dataset summary
    basic_summary = pd.DataFrame([
        result["basic"]
        for result in results.values()
    ])

    basic_summary.to_csv(
        os.path.join(
            output_dir,
            "dataset_overview.csv"
        ),
        index=False
    )

    # Consolidated missingness report
    pd.concat(
        all_missingness,
        ignore_index=True
    ).to_csv(
        os.path.join(
            output_dir,
            "missingness_report.csv"
        ),
        index=False
    )

    # Consolidated duplicate report
    pd.concat(
        all_duplicates,
        ignore_index=True
    ).to_csv(
        os.path.join(
            output_dir,
            "duplicate_report.csv"
        ),
        index=False
    )

    # Consolidated categorical report
    pd.concat(
        all_categorical,
        ignore_index=True
    ).to_csv(
        os.path.join(
            output_dir,
            "categorical_summary.csv"
        ),
        index=False
    )

    # Consolidated numerical report
    pd.concat(
        all_numerical,
        ignore_index=True
    ).to_csv(
        os.path.join(
            output_dir,
            "numerical_summary.csv"
        ),
        index=False
    )

    # Consolidated identifier report
    pd.concat(
        all_identifiers,
        ignore_index=True
    ).to_csv(
        os.path.join(
            output_dir,
            "identifier_summary.csv"
        ),
        index=False
    )

    print("\nAll reports saved successfully.")


# ============================================================
# 10. COMMAND-LINE INTERFACE
# ============================================================

def main():

    parser = argparse.ArgumentParser(
        description=(
            "Inspect Beat AML 2.0 dataset structures "
            "and generate quality reports."
        )
    )

    parser.add_argument(
        "--drug_response",
        required=True,
        help="Path to drug-response file"
    )

    parser.add_argument(
        "--sample_mapping",
        required=True,
        help="Path to sample-mapping file"
    )

    parser.add_argument(
        "--rna_expression",
        required=True,
        help="Path to normalised RNA-seq expression file"
    )

    parser.add_argument(
        "--mutation",
        required=True,
        help="Path to mutation file"
    )

    parser.add_argument(
        "--clinical",
        required=True,
        help="Path to clinical annotation file"
    )

    parser.add_argument(
        "--output_dir",
        default="results/dataset_inspection",
        help="Directory for generated reports"
    )

    args = parser.parse_args()

    input_files = {
        "drug_response": args.drug_response,
        "sample_mapping": args.sample_mapping,
        "rna_expression": args.rna_expression,
        "mutation": args.mutation,
        "clinical": args.clinical
    }

    results = {}

    for dataset_name, path in input_files.items():

        print(f"\nLoading {dataset_name}...")

        if not os.path.exists(path):
            raise FileNotFoundError(
                f"Input file not found: {path}"
            )

        df = load_file(path)

        results[dataset_name] = inspect_dataset(
            df,
            dataset_name
        )

    save_reports(results, args.output_dir)

    print("\nDataset inspection completed.")


if __name__ == "__main__":
    main()
