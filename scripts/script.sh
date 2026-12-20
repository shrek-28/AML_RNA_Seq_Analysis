cd /Users/shreyasree/Documents/GitHub/AML_RNA_Seq_Analysis
mkdir data
mkdir scripts
mkdir plots 

cd scripts
mkdir qc 

# qc script run 
cd /Users/shreyasree/Documents/GitHub/AML_RNA_Seq_Analysis
python scripts/qc/inspection_data.py --drug_response data/raw/beataml_probit_curve_fits_v4_dbgap.txt --sample_mapping data/raw/beataml_waves1to4_sample_mapping.csv --rna_expression data/raw/beataml_waves1to4_norm_exp_dbgap.txt --mutation data/raw/beataml_wes_wv1to4_mutations_dbgap.txt --clinical data/raw/beataml_wv1to4_clinical_summary.csv --output_dir data/qc 

# navigate to data directory and create subdirectories for different tables' data
cd data/qc
mkdir drug_response
mkdir sample_mapping
mkdir rna_expression
mkdir mutation 
mkdir clinical

# filter all single-agent data 
cd /Users/shreyasree/Documents/GitHub/AML_RNA_Seq_Analysis
python scripts/qc/single_agent_filter.py --input data/raw/beataml_probit_curve_fits_v4_dbgap.txt --output data/single_agent_filter