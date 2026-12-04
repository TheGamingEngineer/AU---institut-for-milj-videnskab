### TRIM READS ####

./trim_samples.sh

################################################################################################################

### READ DEDUPLICATION, POOLING, REPAIRING, AND ASSEMBLY ###

conda activate rna_pipeline
./reads_assemble_pool.sh
conda deactivate

################################################################################################################

### VIRAL IDENTIFICATION ###
./pooled_ID_and_annotation_pipeline.sh

################################################################################################################

### READ MAPPING ###
conda activate bbmap_wrap
./pooled_read_mapping_depth_cov50.sh
conda deactivate

################################################################################################################

### GENE ANNOTATION AND TAXONOMIC ASSIGNMENT ###
conda activate viral_tools
./final_annotation.sh
conda deactivate

################################################################################################################

### EXTRACTION OF MAPPED COUNT, COVERAGE, AND DEPTH BASED ON COVERAGE>=50 THRESHOLD ###
conda activate bbmap_wrap
./pooled_read_depth_cov50.sh
conda deactivate

################################################################################################################