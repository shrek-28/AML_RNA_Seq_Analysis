import pandas as pd 
import numpy as np

df = pd.read_csv("beataml_data/summary-Table 1.csv")

df = df[(df["rnaSeq"]=="y") & (df["analysisRnaSeq"]=="y")]

# Convert blank strings to NaN
df = df.replace(r'^\s*$', np.nan, regex=True)

# Remove rows where either column is NaN or "Unknown"
df = df[
    df["specimenGroups"].notna() &
    df["diseaseStageAtSpecimenCollection"].notna() &
    (~df["specimenGroups"].str.strip().str.lower().eq("unknown")) &
    (~df["diseaseStageAtSpecimenCollection"].str.strip().str.lower().eq("unknown"))
]

print("removed blank and unknown:", df.shape)

treated_1 = df[(df["specimenGroups"]=="Post-Chemotherapy|Residual Disease") & (df["diseaseStageAtSpecimenCollection"]=="Residual")]
treated_2 = df[(df["specimenGroups"]=="Residual Disease|Post-Chemotherapy") & (df["diseaseStageAtSpecimenCollection"]=="Residual")]
control = df[(df["specimenGroups"]=="Post-Chemotherapy") & (df["diseaseStageAtSpecimenCollection"]=="Remission")]

treated_1.to_csv("beataml_data/analysed/metadata/treated_1.csv", index=False)
treated_2.to_csv("beataml_data/analysed/metadata/treated_2.csv", index=False)
control.to_csv("beataml_data/analysed/metadata/control.csv", index=False)