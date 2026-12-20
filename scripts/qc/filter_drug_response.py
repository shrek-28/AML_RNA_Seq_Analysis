
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def parse_bool(series, column):
    """Convert common boolean representations into True/False."""
    values = series.astype(str).str.strip().str.lower()

    mapping = {
        "true": True,
        "false": False,
        "1": True,
        "0": False,
        "yes": True,
        "no": False
    }

    result = values.map(mapping)

    if result.isna().any():
        invalid = sorted(values[result.isna()].unique())
        raise ValueError(
            f"Unexpected boolean values in {column}: {invalid}"
        )

    return result.astype(bool)


def add_reason(reasons, mask, reason):
    """Append an exclusion reason to selected records."""
    for idx in reasons.index[mask]:
        if reasons.loc[idx]:
            reasons.loc[idx] += ";" + reason
        else:
            reasons.loc[idx] = reason


def main():
    parser = argparse.ArgumentParser(
        description="Apply endpoint-specific eligibility filters "
                    "to BeatAML drug-response records."
    )

    parser.add_argument("--input", required=True)
    parser.add_argument(
        "--output-dir",
        default="results/week1/drug_response"
    )
    parser.add_argument(
        "--sep",
        default=None,
        help="Input delimiter. Auto-detected if omitted."
    )

    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # --------------------------------------------------
    # 1. Load data
    # --------------------------------------------------

    if args.sep:
        df = pd.read_csv(args.input, sep=args.sep)
    else:
        df = pd.read_csv(args.input, sep=None, engine="python")

    df.columns = (
        df.columns.astype(str)
        .str.replace("\ufeff", "", regex=False)
        .str.strip()
    )

    required_columns = [
        "type",
        "paper_inclusion",
        "converged",
        "curve_type",
        "min_conc",
        "max_conc",
        "ic50",
        "auc",
        "all_gt_50",
        "all_lt_50"
    ]

    missing = set(required_columns) - set(df.columns)

    if missing:
        raise ValueError(
            f"Missing required columns: {sorted(missing)}"
        )

    print(f"Input records: {len(df)}")

    # --------------------------------------------------
    # 2. Parse fields
    # --------------------------------------------------

    df["paper_inclusion"] = parse_bool(
        df["paper_inclusion"], "paper_inclusion"
    )

    df["converged"] = parse_bool(
        df["converged"], "converged"
    )

    # Preserve original values of boundary flags,
    # but validate their boolean representations.
    df["all_gt_50"] = parse_bool(
        df["all_gt_50"], "all_gt_50"
    )

    df["all_lt_50"] = parse_bool(
        df["all_lt_50"], "all_lt_50"
    )

    df["curve_type"] = (
        df["curve_type"].astype(str).str.strip().str.lower()
    )

    df["type"] = (
        df["type"].astype(str).str.strip().str.lower()
    )

    for column in ["min_conc", "max_conc", "ic50", "auc"]:
        df[column] = pd.to_numeric(
            df[column], errors="coerce"
        )

    # --------------------------------------------------
    # 3. Common eligibility criteria
    # --------------------------------------------------

    single_agent = df["type"].eq("single-agent")
    paper_included = df["paper_inclusion"]
    converged = df["converged"]

    common_eligible = (
        single_agent
        & paper_included
        & converged
    )

    common_reasons = pd.Series(
        "", index=df.index, dtype="object"
    )

    add_reason(
        common_reasons,
        ~single_agent,
        "not_single_agent"
    )

    add_reason(
        common_reasons,
        ~paper_included,
        "paper_inclusion_false"
    )

    add_reason(
        common_reasons,
        ~converged,
        "non_converged"
    )

    # --------------------------------------------------
    # 4. IC50 eligibility
    # --------------------------------------------------

    valid_ic50 = (
        df["ic50"].notna()
        & np.isfinite(df["ic50"])
        & (df["ic50"] > 0)
    )

    valid_concentration_range = (
        df["min_conc"].notna()
        & df["max_conc"].notna()
        & np.isfinite(df["min_conc"])
        & np.isfinite(df["max_conc"])
        & (df["min_conc"] > 0)
        & (df["max_conc"] >= df["min_conc"])
    )

    ic50_within_range = (
        valid_ic50
        & valid_concentration_range
        & (df["ic50"] >= df["min_conc"])
        & (df["ic50"] <= df["max_conc"])
    )

    decreasing_curve = df["curve_type"].eq("decreasing")

    ic50_eligible = (
        common_eligible
        & valid_ic50
        & valid_concentration_range
        & ic50_within_range
        & decreasing_curve
    )

    ic50_reasons = common_reasons.copy()

    add_reason(
        ic50_reasons,
        ~valid_ic50,
        "missing_or_invalid_ic50"
    )

    add_reason(
        ic50_reasons,
        valid_ic50 & ~valid_concentration_range,
        "invalid_concentration_range"
    )

    add_reason(
        ic50_reasons,
        valid_ic50
        & valid_concentration_range
        & ~ic50_within_range,
        "ic50_outside_tested_range"
    )

    add_reason(
        ic50_reasons,
        ~decreasing_curve,
        "non_decreasing_curve"
    )

    # --------------------------------------------------
    # 5. AUC eligibility
    # --------------------------------------------------

    valid_auc = (
        df["auc"].notna()
        & np.isfinite(df["auc"])
    )

    auc_eligible = (
        common_eligible
        & valid_auc
        & decreasing_curve
    )

    auc_reasons = common_reasons.copy()

    add_reason(
        auc_reasons,
        ~valid_auc,
        "missing_or_invalid_auc"
    )

    add_reason(
        auc_reasons,
        ~decreasing_curve,
        "non_decreasing_curve"
    )

    # --------------------------------------------------
    # 6. Add eligibility annotations
    # --------------------------------------------------

    df["common_eligible"] = common_eligible
    df["ic50_eligible"] = ic50_eligible
    df["auc_eligible"] = auc_eligible

    df["ic50_exclusion_reason"] = ic50_reasons
    df["auc_exclusion_reason"] = auc_reasons

    # --------------------------------------------------
    # 7. Save master and eligible datasets
    # --------------------------------------------------

    df.to_csv(
        output_dir / "drug_response_master.csv",
        index=False
    )

    df.loc[ic50_eligible].to_csv(
        output_dir / "ic50_eligible.csv",
        index=False
    )

    df.loc[auc_eligible].to_csv(
        output_dir / "auc_eligible.csv",
        index=False
    )

    # --------------------------------------------------
    # 8. Generate exclusion summary
    # --------------------------------------------------

    summary_rows = []

    for endpoint, eligible, reasons in [
        ("IC50", ic50_eligible, ic50_reasons),
        ("AUC", auc_eligible, auc_reasons)
    ]:
        summary_rows.append({
            "endpoint": endpoint,
            "category": "input_records",
            "count": len(df)
        })

        summary_rows.append({
            "endpoint": endpoint,
            "category": "eligible_records",
            "count": int(eligible.sum())
        })

        summary_rows.append({
            "endpoint": endpoint,
            "category": "excluded_records",
            "count": int((~eligible).sum())
        })

        reason_counts = (
            reasons[~eligible]
            .str.split(";")
            .explode()
            .value_counts()
        )

        for reason, count in reason_counts.items():
            if reason:
                summary_rows.append({
                    "endpoint": endpoint,
                    "category": reason,
                    "count": int(count)
                })

    summary = pd.DataFrame(summary_rows)

    summary.to_csv(
        output_dir / "drug_response_exclusion_summary.csv",
        index=False
    )

    # --------------------------------------------------
    # 9. Print results
    # --------------------------------------------------

    print("\n--- Drug Response Eligibility ---")
    print(f"Input records: {len(df)}")
    print(f"Common eligible records: {common_eligible.sum()}")

    print("\nIC50")
    print(f"Eligible: {ic50_eligible.sum()}")
    print(f"Excluded: {(~ic50_eligible).sum()}")

    print("\nAUC")
    print(f"Eligible: {auc_eligible.sum()}")
    print(f"Excluded: {(~auc_eligible).sum()}")

    print(f"\nOutputs saved to: {output_dir}")


if __name__ == "__main__":
    main()
