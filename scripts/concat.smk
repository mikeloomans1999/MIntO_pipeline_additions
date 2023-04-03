#!/usr/bin/env python

'''
concatenating and merging of .faa files. 

Author: Mike Loomans
'''

# Imports
from os import path

# Get common config variables
# These are:
#   config_path, project_id, omics, working_dir, local_dir, minto_dir, script_dir, metadata, relative_best_hit_file
include: 'config_parser.smk'

# input
relative_best_hit_file = config["relative_best_hit_file"]
omics = config["omics"]
local_dir = config["local_dir"]
minto_dir = config["minto_dir"]
threshold = config["threshold"] # Crashes program for some reason. 
working_dir = config["working_dir"]
omics = config["omics"]
diet = config["diet"]

mag_merge_script = "/projects/arumugam/people/mnc390/minto_general/pipeline_additions_minto/scripts/mag_abundance_merge_per_day.py"
output_dir = "{}/{}/{}".format(local_dir, omics, "9-1-MAGS-post-analysis-sequence-merge")
mag_dir = "{}/{}/{}/{}".format(working_dir, diet, omics, "9-MAGs-post-analysis-prokka")
threads = config["threads"]

# output
boolean_matrix_path = os.path.join(output_dir, "boolean_matrix_{}.tsv".format(threshold))
print(boolean_matrix_path)
merged_days_path =  os.path.join(output_dir, "all_merged_mags.faa")

rule create_boolean_matrix:
    input:
        relative_best_hit_file = relative_best_hit_file,
        mag_dir = mag_dir,
        mag_merge_script = mag_merge_script
        
    params:
        threshold = str(threshold)
        
    output:
        boolean_matrix_path = boolean_matrix_path,
        merged_days_path = merged_days_path 
        
    threads:
        threads
        
    shell:
        """
        outdir=$(dirname {output.boolean_matrix_path})        
        mkdir -p $outdir            
        python3 {mag_merge_script} \
            --relative_best_hit_file {input.relative_best_hit_file} \
            --mag_dir {input.mag_dir} \
            --processes {threads} \
            --output_dir $outdir
        """