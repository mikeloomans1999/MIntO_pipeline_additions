#!/usr/bin/env python

'''
concatenating and merging of .faa files. 

Author: Mike Loomans
'''

# Imports
from os import path

# Get common config variables
# These are:
#   config_path, project_id, omics, working_dir, local_dir, minto_dir, script_dir, metadata, relative_best_hit_path
include: 'concat_config_parser.smk'

# Input
relative_best_hit_path = config["relative_best_hit_path"]
omics = config["omics"]
local_dir = config["local_dir"]
minto_dir = config["minto_dir"]
threshold = float(config["threshold"])
working_dir = config["working_dir"]
omics = config["omics"]
diet = config["diet"]
requested_samples = config["requested_samples"]

# Input concat
mag_concat_script = path.join(minto_dir, "scripts/mag_abundance_merge.py")
mag_dir = os.path.join(working_dir, diet, omics, "9-MAGs-post-analysis-prokka")
threads = config["threads"]

# Input diversity
diversity_script = path.join(minto_dir,"scripts/alpha_beta_diversity.R")
beta_diversity_metric = config["beta_diversity_metric"]

# Output concat
output_dir_concat = os.path.join(local_dir, omics, "9-1-MAGS-post-analysis", "sequence_concat")
boolean_matrix_path = os.path.join(output_dir_concat, "boolean_matrix_{}.tsv".format(threshold))
merged_days_path =  os.path.join(output_dir_concat, "all_merged_mags_{}.faa".format(threshold))

# Output diversity
output_dir_diversity  = os.path.join(local_dir, omics, "9-1-MAGS-post-analysis", "diversity_metrics")
beta_diversity_path = os.path.join(output_dir_diversity, "beta_diversity_{}.tsv".format(beta_diversity_metric))
alpha_diversity_path = os.path.join(output_dir_diversity, "alpha_diversity.tsv")    

rule all:
    input:
        boolean_matrix_path,
        merged_days_path,
        alpha_diversity_path,
        beta_diversity_path

rule create_boolean_matrix:
    input:
        relative_best_hit_path = relative_best_hit_path,
        mag_dir = mag_dir,
        
    params:
        threshold = str(threshold),
        samples = requested_samples

    output:
        boolean_matrix_path = boolean_matrix_path,
        merged_days_path = merged_days_path 
        
    threads:
        threads
        
    shell:
        """
        outdir=$(dirname {output.boolean_matrix_path})        
        mkdir -p $outdir
        echo python3 {mag_concat_script} \
            --relative_best_hit_path {input.relative_best_hit_path} \
            --mag_dir {input.mag_dir} \
            --samples {params.samples} \
            --threshold {params.threshold} \
            --processes {threads} \
            --output_dir $outdir
          
        python3 {mag_concat_script} \
            --relative_best_hit_path {input.relative_best_hit_path} \
            --mag_dir {input.mag_dir} \
            --samples {params.samples} \
            --threshold {params.threshold} \
            --processes {threads} \
            --output_dir $outdir
        """

rule beta_alpha_diversity:
    input:
        relative_best_hit_path = relative_best_hit_path
        
    params:
        beta_diversity_metric = beta_diversity_metric
    
    output:
        beta_diversity_path = beta_diversity_path,
        alpha_diversity_path = alpha_diversity_path
    
    conda:
        config["minto_dir"]+"/envs/r_pkgs.yml"
        
    shell:
        """
        outdir=$(dirname {output.beta_diversity_path})
        mkdir -p $outdir
        
        echo Rscript {diversity_script} \
            {input.relative_best_hit_path} \
            $outdir \
            {params.beta_diversity_metric}
            
        Rscript {diversity_script} \
            {input.relative_best_hit_path} \
            $outdir \
            {params.beta_diversity_metric} \
            &>/dev/null
        """
        
        