import pandas as pd

df = pd.read_csv("beataml_data/beataml_waves1to4_counts_dbgap.txt", sep="\t")

treated_1_metadata = pd.read_csv("beataml_data/analysed/metadata/treated_1.csv")
treated_2_metadata = pd.read_csv("beataml_data/analysed/metadata/treated_2.csv")
control_metadata = pd.read_csv("beataml_data/analysed/metadata/control.csv")

unique_ids_treated_1 = treated_1_metadata["dbgap_rnaseq_sample"].to_list()
unique_ids_treated_2 = treated_2_metadata["dbgap_rnaseq_sample"].to_list()
unique_ids_control = control_metadata["dbgap_rnaseq_sample"].to_list()

reqd_columns = ["stable_id", "display_label", "description", "biotype"]

total_columns_treated_1 = reqd_columns + unique_ids_treated_1
total_columns_treated_2 = reqd_columns + unique_ids_treated_2
total_columns_control = reqd_columns + unique_ids_control

total_columns_treated_1 = (
    treated_1_metadata["dbgap_rnaseq_sample"]
    .dropna()
    .tolist()
)
total_columns_treated_2 = (
    treated_2_metadata["dbgap_rnaseq_sample"]
    .dropna()
    .tolist()
)
total_columns_control = (
    control_metadata["dbgap_rnaseq_sample"].dropna()
    .tolist()
)

total_columns_treated_1 = reqd_columns + [
    x for x in total_columns_treated_1
    if pd.notna(x) and x in df.columns
] 
total_columns_treated_2 = reqd_columns + [
    x for x in total_columns_treated_2 
    if pd.notna(x) and x in df.columns
] 
total_columns_control = reqd_columns + [
    x for x in total_columns_control
    if pd.notna(x) and x in df.columns
] 

filtered_df_treated1 = df[total_columns_treated_1]
filtered_df_treated2 = df[total_columns_treated_2]
filtered_df_control = df[total_columns_control]

filtered_df_treated1.to_csv("beataml_data/analysed/counts_data/filtered_counts_data_treated1.csv", index=False)
filtered_df_treated2.to_csv("beataml_data/analysed/counts_data/filtered_counts_data_treated2.csv", index=False)
filtered_df_control.to_csv("beataml_data/analysed/counts_data/filtered_counts_data_control.csv", index=False)