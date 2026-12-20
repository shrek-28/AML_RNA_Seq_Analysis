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

# remove non-single agent and unclassified treatments (there are none)
cd /Users/shreyasree/Documents/GitHub/AML_RNA_Seq_Analysis/data/single_agent_filter
rm non_single_agent_response.csv unclassified_response.csv

# drug-response QC
cd /Users/shreyasree/Documents/GitHub/AML_RNA_Seq_Analysis
python scripts/qc/drug_response_qc.py --input data/single_agent_filter/single_agent_response.csv --output data/drug_response_qc

# specimen-level inventory for RNA-Seq data matching
cd /Users/shreyasree/Documents/GitHub/AML_RNA_Seq_Analysis
python scripts/qc/specimen_inventory.py --input data/single_agent_filter/single_agent_response.csv --output-dir data/specimen_inventory
python scripts/qc/inspect_specimen_mapping.py --input data/single_agent_filter/single_agent_response.csv --output-dir data/specimen_inventory
python scripts/qc/characterise_multiple_samples.py --input data/single_agent_filter/single_agent_response.csv --output-dir data/specimen_inventory
python scripts/qc/check_multiple_sample_responses.py --input data/single_agent_filter/single_agent_response.csv --output-dir data/specimen_inventory
python scripts/qc/check_dup_sample_inhib_pairs.py --input data/single_agent_filter/single_agent_response.csv --output-dir data/specimen_inventory

# inspect RNA-seq data 
cd /Users/shreyasree/Documents/GitHub/AML_RNA_Seq_Analysis
python scripts/qc/inspect_expression_data.py --expression data/raw/beataml_waves1to4_counts_dbgap.txt --mapping data/raw/beataml_waves1to4_sample_mapping.csv --response data/single_agent_filter/single_agent_response.csv --output-dir data/expression_inspection
python scripts/qc/resolve_sample_IDs.py --expression data/raw/beataml_waves1to4_counts_dbgap.txt --mapping data/raw/beataml_waves1to4_sample_mapping.csv --response data/single_agent_filter/single_agent_response.csv --output-dir data/expression_inspection

# build matched expression matrix 
cd /Users/shreyasree/Documents/GitHub/AML_RNA_Seq_Analysis
python scripts/qc/build_matched_expn_matrix.py --expression data/raw/beataml_waves1to4_counts_dbgap.txt --mapping data/raw/beataml_waves1to4_sample_mapping.csv --resolution data/expression_inspection/expression_identifier_resolution.csv --output-dir data/matched_expression_matrix

# filtering based on drug response
cd /Users/shreyasree/Documents/GitHub/AML_RNA_Seq_Analysis
python scripts/qc/filter_drug_response.py --input data/raw/beataml_probit_curve_fits_v4_dbgap.txt --output-dir data/filtered_drug_response

# build matched sample metadata
cd /Users/shreyasree/Documents/GitHub/AML_RNA_Seq_Analysis
python scripts/qc/build_matched_sample_metadata.py --response data/filtered_drug_response/drug_response_master.csv --mapping data/raw/beataml_waves1to4_sample_mapping.csv --expression data/raw/beataml_waves1to4_counts_dbgap.txt --output-dir data/sample_metadata

# clinical data matching 
cd /Users/shreyasree/Documents/GitHub/AML_RNA_Seq_Analysis
python scripts/qc/clinical_matching.py --clinical data/raw/beataml_wv1to4_clinical_summary.csv --mapping data/raw/beataml_waves1to4_sample_mapping.csv --outdir data/clinical_matching
python scripts/qc/build_cohort_metadata.py --mapping data/raw/beataml_waves1to4_sample_mapping.csv --clinical data/raw/beataml_wv1to4_clinical_summary.csv --norm-expression data/raw/beataml_waves1to4_norm_exp_dbgap.txt --raw-counts data/raw/beataml_waves1to4_counts_dbgap.txt --ic50 data/filtered_drug_response/ic50_eligible.csv --auc data/filtered_drug_response/auc_eligible.csv --outdir data/cohort_metadata

# mutation-rna match 
cd /Users/shreyasree/Documents/GitHub/AML_RNA_Seq_Analysis
python scripts/qc/mutation_rna_match.py --mutation data/raw/beataml_wes_wv1to4_mutations_dbgap.txt --mapping data/raw/beataml_waves1to4_sample_mapping.csv --metadata data/cohort_metadata/integrated_specimen_metadata.csv --outdir data/mutation_rna_match

python scripts/qc/resolve_curve_direction.py --response data/raw/beataml_probit_curve_fits_v4_dbgap.txt --outdir data/curve_direction_resolution