
#!/usr/bin/env python3

import argparse
import os
import numpy as np
import pandas as pd


# --------------------------------------------------
# 1. Load dataset
# --------------------------------------------------

def load_data(filepath):

    if not os.path.exists(filepath):
        raise FileNotFoundError(
            f"Input file not found: {filepath}"
        )

    extension = os.path.splitext(filepath)[1].lower()

    if extension == ".csv":
        df = pd.read_csv(filepath)

    elif extension in [".tsv", ".txt"]:
        df = pd.read_csv(filepath, sep="\t")

    elif extension in [".xlsx", ".xls"]:
        df = pd.read_excel(filepath)

    else:
        raise ValueError(
            "Unsupported input format."
        )

    df.columns = df.columns.astype(str).str.strip()

    return df


# --------------------------------------------------
# 2. Validate required columns
# --------------------------------------------------

def validate_columns(df):

    required = [
        "converged",
        "curve_type",
        "all_gt_50",
        "all_lt_50",
        "ic10",
        "ic25",
        "ic50",
        "ic75",
        "ic90",
        "auc",
        "beta_p",
        "pearson_chisq",
        "deviance",
    ]

    missing = [
        col for col in required
        if col not in df.columns
    ]

    if missing:
        raise ValueError(
            f"Missing expected columns: {missing}"
        )


# --------------------------------------------------
# 3. Standardise boolean values
# --------------------------------------------------

def standardise_boolean(series):

    mapping = {
        "true": True,
        "false": False,
        "1": True,
        "0": False,
        "yes": True,
        "no": False,
    }

    return (
        series.astype("string")
        .str.strip()
        .str.lower()
        .map(mapping)
    )


# --------------------------------------------------
# 4. Convert numerical columns
# --------------------------------------------------

def convert_numeric_columns(df):

    numeric_columns = [
        "min_conc",
        "max_conc",
        "intercept",
        "beta",
        "beta_z",
        "beta_p",
        "aic",
        "pearson_chisq",
        "deviance",
        "ic10",
        "ic25",
        "ic50",
        "ic75",
        "ic90",
        "auc",
    ]

    for col in numeric_columns:

        if col in df.columns:
            df[col] = pd.to_numeric(
                df[col],
                errors="coerce"
            )

    return df


# --------------------------------------------------
# 5. Generic categorical summary
# --------------------------------------------------

def categorical_summary(df, column):

    summary = (
        df[column]
        .astype("string")
        .fillna("<MISSING>")
        .value_counts(dropna=False)
        .reset_index()
    )

    summary.columns = [
        column,
        "record_count"
    ]

    summary["percentage"] = (
        summary["record_count"]
        / len(df) * 100
    ).round(2)

    return summary


# --------------------------------------------------
# 6. Convergence summary
# --------------------------------------------------

def convergence_assessment(df):

    summary = categorical_summary(
        df,
        "converged"
    )

    return summary


# --------------------------------------------------
# 7. Curve-type summary
# --------------------------------------------------

def curve_type_assessment(df):

    summary = categorical_summary(
        df,
        "curve_type"
    )

    return summary


# --------------------------------------------------
# 8. Boundary response assessment
# --------------------------------------------------

def boundary_response_assessment(df):

    records = []

    for column in ["all_gt_50", "all_lt_50"]:

        values = standardise_boolean(
            df[column]
        )

        counts = values.value_counts(
            dropna=False
        )

        for value, count in counts.items():

            records.append({
                "variable": column,
                "value": (
                    str(value)
                    if pd.notna(value)
                    else "<MISSING>"
                ),
                "record_count": int(count),
                "percentage": round(
                    count / len(df) * 100, 2
                ) if len(df) else 0
            })

    return pd.DataFrame(records)


# --------------------------------------------------
# 9. Numerical metric summaries
# --------------------------------------------------

def numerical_metric_summary(df):

    metrics = [
        "min_conc",
        "max_conc",
        "beta",
        "beta_z",
        "beta_p",
        "aic",
        "pearson_chisq",
        "deviance",
        "ic10",
        "ic25",
        "ic50",
        "ic75",
        "ic90",
        "auc",
    ]

    rows = []

    for column in metrics:

        if column not in df.columns:
            continue

        values = df[column].dropna()

        if len(values) == 0:
            continue

        rows.append({
            "metric": column,
            "n": len(values),
            "missing": df[column].isna().sum(),
            "mean": values.mean(),
            "median": values.median(),
            "std": values.std(),
            "min": values.min(),
            "q25": values.quantile(0.25),
            "q75": values.quantile(0.75),
            "max": values.max(),
        })

    return pd.DataFrame(rows)


# --------------------------------------------------
# 10. Missingness summary
# --------------------------------------------------

def missingness_assessment(df):

    summary = pd.DataFrame({
        "column": df.columns,
        "missing_count": [
            df[col].isna().sum()
            for col in df.columns
        ],
    })

    summary["missing_percentage"] = (
        summary["missing_count"]
        / len(df) * 100
    ).round(2) if len(df) else 0

    return summary.sort_values(
        "missing_percentage",
        ascending=False
    )


# --------------------------------------------------
# 11. Convergence by curve type
# --------------------------------------------------

def convergence_by_curve_type(df):

    temp = df.copy()

    temp["converged_clean"] = (
        standardise_boolean(temp["converged"])
        .astype("string")
        .fillna("<MISSING>")
    )

    summary = (
        temp.groupby(
            ["curve_type", "converged_clean"],
            dropna=False
        )
        .size()
        .reset_index(name="record_count")
    )

    summary["percentage_within_curve_type"] = (
        summary["record_count"]
        / summary.groupby("curve_type")[
            "record_count"
        ].transform("sum")
        * 100
    ).round(2)

    return summary


# --------------------------------------------------
# 12. Create descriptive quality flags
# --------------------------------------------------

def create_quality_flags(df):

    result = df.copy()

    result["converged_clean"] = (
        standardise_boolean(result["converged"])
    )

    result["all_gt_50_clean"] = (
        standardise_boolean(result["all_gt_50"])
    )

    result["all_lt_50_clean"] = (
        standardise_boolean(result["all_lt_50"])
    )

    result["ic50_available"] = (
        result["ic50"].notna()
    )

    result["auc_available"] = (
        result["auc"].notna()
    )

    result["ic50_outside_tested_range"] = (
        result["ic50"].notna()
        & (
            (result["ic50"] < result["min_conc"])
            | (result["ic50"] > result["max_conc"])
        )
    )

    result["boundary_limited_response"] = (
        (result["all_gt_50_clean"] == True)
        | (result["all_lt_50_clean"] == True)
    )

    result["potentially_unreliable_ic50"] = (
        (result["converged_clean"] == False)
        | result["boundary_limited_response"]
        | (~result["ic50_available"])
        | result["ic50_outside_tested_range"]
    )

    return result


# --------------------------------------------------
# 13. Overall assessment
# --------------------------------------------------

def create_overall_summary(df, flagged):

    total = len(df)

    categories = {
        "total_records": total,
        "converged_records": (
            flagged["converged_clean"] == True
        ).sum(),
        "non_converged_records": (
            flagged["converged_clean"] == False
        ).sum(),
        "missing_convergence_status": (
            flagged["converged_clean"].isna()
        ).sum(),
        "records_with_ic50": (
            flagged["ic50_available"]
        ).sum(),
        "records_with_auc": (
            flagged["auc_available"]
        ).sum(),
        "boundary_limited_records": (
            flagged["boundary_limited_response"]
        ).sum(),
        "ic50_outside_tested_range": (
            flagged["ic50_outside_tested_range"]
        ).sum(),
        "potentially_unreliable_ic50": (
            flagged["potentially_unreliable_ic50"]
        ).sum(),
    }

    summary = pd.DataFrame(
        list(categories.items()),
        columns=["category", "record_count"]
    )

    summary["percentage"] = (
        summary["record_count"]
        / total * 100
    ).round(2) if total else 0

    return summary


# --------------------------------------------------
# 14. Main execution
# --------------------------------------------------

def main():

    parser = argparse.ArgumentParser(
        description="Assess Beat AML drug-response curve quality."
    )

    parser.add_argument(
        "--input",
        required=True,
        help="Path to single-agent response CSV."
    )

    parser.add_argument(
        "--output_dir",
        default="results/week1/task4",
        help="Output directory."
    )

    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    print("\nLoading single-agent response dataset...")

    df = load_data(args.input)

    print(f"Dataset dimensions: {df.shape}")

    validate_columns(df)

    df = convert_numeric_columns(df)

    # 1. Convergence
    convergence = convergence_assessment(df)

    convergence.to_csv(
        os.path.join(
            args.output_dir,
            "convergence_summary.csv"
        ),
        index=False
    )

    # 2. Curve types
    curve_types = curve_type_assessment(df)

    curve_types.to_csv(
        os.path.join(
            args.output_dir,
            "curve_type_summary.csv"
        ),
        index=False
    )

    # 3. Boundary response
    boundary = boundary_response_assessment(df)

    boundary.to_csv(
        os.path.join(
            args.output_dir,
            "boundary_response_summary.csv"
        ),
        index=False
    )

    # 4. Numerical metrics
    numerical = numerical_metric_summary(df)

    numerical.to_csv(
        os.path.join(
            args.output_dir,
            "response_metric_summary.csv"
        ),
        index=False
    )

    # 5. Missingness
    missingness = missingness_assessment(df)

    missingness.to_csv(
        os.path.join(
            args.output_dir,
            "missingness_summary.csv"
        ),
        index=False
    )

    # 6. Convergence by curve type
    convergence_curve = convergence_by_curve_type(df)

    convergence_curve.to_csv(
        os.path.join(
            args.output_dir,
            "convergence_by_curve_type.csv"
        ),
        index=False
    )

    # 7. Descriptive flags
    flagged = create_quality_flags(df)

    flagged.to_csv(
        os.path.join(
            args.output_dir,
            "response_quality_flags.csv"
        ),
        index=False
    )

    # 8. Overall summary
    overall = create_overall_summary(
        df,
        flagged
    )

    overall.to_csv(
        os.path.join(
            args.output_dir,
            "quality_assessment_summary.csv"
        ),
        index=False
    )

    # Console output
    print("\n========== QUALITY ASSESSMENT ==========")

    print(overall.to_string(index=False))

    print("\nCurve types:")
    print(curve_types.to_string(index=False))

    print("\nConvergence:")
    print(convergence.to_string(index=False))

    print("\nOutputs saved to:")
    print(os.path.abspath(args.output_dir))

    print("\nNo records were removed.")

    print(
        "Review the reports before defining final "
        "response-quality filters."
    )


if __name__ == "__main__":
    main()
