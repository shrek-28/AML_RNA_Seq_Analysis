
#!/usr/bin/env python3

"""
Audit increasing versus decreasing BeatAML drug-response curves.

Does not modify existing eligibility tables or assume that increasing
curves are biologically invalid.

Investigates:
- Curve direction and fitted beta sign.
- Curve direction and boundary flags.
- Curve direction by inhibitor.
- Curve direction by status.
- IC50/AUC distributions.
- Representative increasing and decreasing records.
- Whether increasing curves have valid fitted parameters.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--response",
        required=True,
        help="Original BeatAML drug-response file.",
    )

    parser.add_argument(
        "--outdir",
        default="data/curve_direction_resolution",
    )

    return parser.parse_args()


def read_response(path):
    expected_columns = {
        "inhibitor",
        "curve_type",
        "beta",
        "beta_z",
        "beta_p",
        "intercept",
        "ic50",
        "auc",
        "min_conc",
        "max_conc",
        "all_gt_50",
        "all_lt_50",
        "converged",
        "status",
    }

    # Try common delimiters and select the one that
    # successfully identifies the expected columns.
    for delimiter in ["\t", ",", ";"]:
        df = pd.read_csv(
            path,
            sep=delimiter,
            low_memory=False,
        )

        df.columns = (
            df.columns.astype(str)
            .str.strip()
            .str.replace("\ufeff", "", regex=False)
        )

        matched = expected_columns.intersection(df.columns)

        if len(matched) >= 10:
            print(f"Detected delimiter: {repr(delimiter)}")
            print(f"Recognised expected columns: {len(matched)}")
            return df

    # If none worked, show the actual parsed columns.
    raise ValueError(
        "Could not identify the response-file delimiter.\n"
        f"Parsed columns: {df.columns.tolist()}\n"
        "Inspect the input file's header."
    )


def clean_bool(series):
    return (
        series.astype("string")
        .str.strip()
        .str.lower()
        .isin(["true", "1", "yes", "t"])
    )


def safe_numeric(df, columns):
    for column in columns:
        if column in df.columns:
            df[column] = pd.to_numeric(
                df[column],
                errors="coerce",
            )


def main():
    args = parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print("\nLoading original response data...")

    df = read_response(args.response)

    required = [
        "inhibitor",
        "curve_type",
        "beta",
        "beta_z",
        "beta_p",
        "intercept",
        "ic50",
        "auc",
        "min_conc",
        "max_conc",
        "all_gt_50",
        "all_lt_50",
        "converged",
        "status",
    ]

    missing = set(required) - set(df.columns)

    if missing:
        raise ValueError(
            f"Missing required columns: {sorted(missing)}"
        )

    numeric_columns = [
        "beta",
        "beta_z",
        "beta_p",
        "intercept",
        "ic50",
        "auc",
        "min_conc",
        "max_conc",
    ]

    safe_numeric(df, numeric_columns)

    df["curve_type"] = (
        df["curve_type"]
        .astype("string")
        .str.strip()
        .str.lower()
    )

    df["all_gt_50_bool"] = clean_bool(df["all_gt_50"])
    df["all_lt_50_bool"] = clean_bool(df["all_lt_50"])
    df["converged_bool"] = clean_bool(df["converged"])

    df["boundary_flag"] = (
        df["all_gt_50_bool"]
        | df["all_lt_50_bool"]
    )

    # Restrict the principal audit to converged records.
    converged = df[df["converged_bool"]].copy()

    print("Total records:", f"{len(df):,}")
    print("Converged records:", f"{len(converged):,}")

    # ---------------------------------------------------------
    # 1. Curve direction versus beta sign
    # ---------------------------------------------------------

    converged["beta_sign"] = np.select(
        [
            converged["beta"] > 0,
            converged["beta"] < 0,
            converged["beta"].isna(),
        ],
        [
            "positive",
            "negative",
            "missing",
        ],
        default="zero",
    )

    beta_cross = pd.crosstab(
        converged["curve_type"],
        converged["beta_sign"],
        margins=True,
    )

    beta_cross.to_csv(
        outdir / "curve_direction_vs_beta_sign.csv"
    )

    beta_summary = (
    converged.groupby("curve_type", dropna=False)
    .agg(
        records=("curve_type", "size"),
        beta_median=("beta", "median"),
        beta_mean=("beta", "mean"),
        beta_positive=("beta", lambda x: (x > 0).sum()),
        beta_negative=("beta", lambda x: (x < 0).sum()),
        beta_zero=("beta", lambda x: (x == 0).sum()),
        beta_missing=("beta", lambda x: x.isna().sum()),
        beta_z_median=("beta_z", "median"),
        beta_p_median=("beta_p", "median"),
    )
    .reset_index()
    )

    beta_summary.to_csv(
        outdir / "beta_summary_by_curve_direction.csv",
        index=False,
    )

    # ---------------------------------------------------------
    # 2. Boundary flags versus curve direction
    # ---------------------------------------------------------

    boundary_summary = (
        converged.groupby("curve_type", dropna=False)
        .agg(
            records=("curve_type", "size"),
            all_gt_50_records=("all_gt_50_bool", "sum"),
            all_lt_50_records=("all_lt_50_bool", "sum"),
            boundary_flagged_records=("boundary_flag", "sum"),
        )
        .reset_index()
    )

    boundary_summary["boundary_percentage"] = (
        boundary_summary["boundary_flagged_records"]
        / boundary_summary["records"]
        * 100
    )

    boundary_summary.to_csv(
        outdir / "boundary_summary_by_curve_direction.csv",
        index=False,
    )

    # ---------------------------------------------------------
    # 3. Curve direction by inhibitor
    # ---------------------------------------------------------

    inhibitor_summary = (
        converged.groupby(
            ["inhibitor", "curve_type"],
            dropna=False,
        )
        .size()
        .unstack(fill_value=0)
        .reset_index()
    )

    direction_columns = [
        col for col in inhibitor_summary.columns
        if col != "inhibitor"
    ]

    inhibitor_summary["total_records"] = (
        inhibitor_summary[direction_columns].sum(axis=1)
    )

    if "increasing" in inhibitor_summary.columns:
        inhibitor_summary["increasing_percentage"] = (
            inhibitor_summary["increasing"]
            / inhibitor_summary["total_records"]
            * 100
        )
    else:
        inhibitor_summary["increasing_percentage"] = 0

    inhibitor_summary = inhibitor_summary.sort_values(
        "increasing_percentage",
        ascending=False,
    )

    inhibitor_summary.to_csv(
        outdir / "curve_direction_by_inhibitor.csv",
        index=False,
    )

    # ---------------------------------------------------------
    # 4. Curve direction by response status
    # ---------------------------------------------------------

    status_summary = pd.crosstab(
        converged["status"],
        converged["curve_type"],
        margins=True,
    )

    status_summary.to_csv(
        outdir / "curve_direction_by_status.csv"
    )

    # ---------------------------------------------------------
    # 5. Endpoint distributions
    # ---------------------------------------------------------

    endpoint_summary = (
        converged.groupby("curve_type", dropna=False)
        .agg(
            records=("curve_type", "size"),
            ic50_median=("ic50", "median"),
            ic50_q25=("ic50", lambda x: x.quantile(0.25)),
            ic50_q75=("ic50", lambda x: x.quantile(0.75)),
            auc_median=("auc", "median"),
            auc_q25=("auc", lambda x: x.quantile(0.25)),
            auc_q75=("auc", lambda x: x.quantile(0.75)),
            min_conc_median=("min_conc", "median"),
            max_conc_median=("max_conc", "median"),
        )
        .reset_index()
    )

    endpoint_summary.to_csv(
        outdir / "endpoint_summary_by_curve_direction.csv",
        index=False,
    )

    # ---------------------------------------------------------
    # 6. Validity of fitted parameters
    # ---------------------------------------------------------

    converged["valid_ic50"] = (
        converged["ic50"].notna()
        & np.isfinite(converged["ic50"])
        & (converged["ic50"] > 0)
    )

    converged["valid_auc"] = (
        converged["auc"].notna()
        & np.isfinite(converged["auc"])
    )

    converged["valid_concentration_range"] = (
        converged["min_conc"].notna()
        & converged["max_conc"].notna()
        & (converged["min_conc"] > 0)
        & (converged["max_conc"] > converged["min_conc"])
    )

    validity_summary = (
        converged.groupby("curve_type", dropna=False)
        .agg(
            records=("curve_type", "size"),
            valid_ic50=("valid_ic50", "sum"),
            valid_auc=("valid_auc", "sum"),
            valid_concentration_range=(
                "valid_concentration_range",
                "sum",
            ),
        )
        .reset_index()
    )

    validity_summary.to_csv(
        outdir / "fitted_parameter_validity.csv",
        index=False,
    )

    # ---------------------------------------------------------
    # 7. Representative records
    # ---------------------------------------------------------

    representative_columns = [
        col for col in [
            "dbgap_subject_id",
            "dbgap_dnaseq_sample",
            "dbgap_rnaseq_sample",
            "inhibitor",
            "curve_type",
            "beta",
            "beta_z",
            "beta_p",
            "intercept",
            "ic50",
            "auc",
            "min_conc",
            "max_conc",
            "all_gt_50",
            "all_lt_50",
            "status",
            "converged",
        ]
        if col in converged.columns
    ]

    examples = pd.concat([
        converged[
            converged["curve_type"] == "increasing"
        ].head(100),
        converged[
            converged["curve_type"] == "decreasing"
        ].head(100),
    ])

    examples[representative_columns].to_csv(
        outdir / "representative_curve_records.csv",
        index=False,
    )

    # ---------------------------------------------------------
    # 8. Final audit inventory
    # ---------------------------------------------------------

    inventory = pd.DataFrame([
        {
            "metric": "total_records",
            "value": len(df),
        },
        {
            "metric": "converged_records",
            "value": len(converged),
        },
        {
            "metric": "increasing_curves",
            "value": int(
                (converged["curve_type"] == "increasing").sum()
            ),
        },
        {
            "metric": "decreasing_curves",
            "value": int(
                (converged["curve_type"] == "decreasing").sum()
            ),
        },
        {
            "metric": "increasing_curves_with_valid_ic50",
            "value": int(
                (
                    (converged["curve_type"] == "increasing")
                    & converged["valid_ic50"]
                ).sum()
            ),
        },
        {
            "metric": "increasing_curves_with_valid_auc",
            "value": int(
                (
                    (converged["curve_type"] == "increasing")
                    & converged["valid_auc"]
                ).sum()
            ),
        },
    ])

    inventory.to_csv(
        outdir / "curve_direction_audit_inventory.csv",
        index=False,
    )

    print("\n========== CURVE DIRECTION AUDIT ==========")

    print("\nBeta sign:")
    print(beta_cross.to_string())

    print("\nBeta summary:")
    print(beta_summary.to_string(index=False))

    print("\nBoundary flags:")
    print(boundary_summary.to_string(index=False))

    print("\nEndpoint distributions:")
    print(endpoint_summary.to_string(index=False))

    print("\nFitted parameter validity:")
    print(validity_summary.to_string(index=False))

    print("\nAudit inventory:")
    print(inventory.to_string(index=False))

    print("\nOutputs saved to:", outdir.resolve())


if __name__ == "__main__":
    main()
