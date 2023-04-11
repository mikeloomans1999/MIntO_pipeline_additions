#!/usr/bin/env python

'''
concatenating and merging of .faa files. 

Author: Mike Loomans
'''

# Imports
import os 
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
threshold = config["threshold"]
omics = config["omics"]
output_dir = "{}/{}/{}".format(local_dir, omics, "9-1-MAGS-post-analysis-sequence-merge")
mag_merge_script =  "{}/scripts/mag_abundance_merge_per_day.py".format(local_dir)


# output
boolean_matrix_path = os.path.join(output_dir, "boolean_matrix.tsv")
merged_days_path =  os.path.join(output_dir, "all_merged_mags.faa")

rule create_boolean_matrix:
    input:
        relative_best_hit_file = relative_best_hit_file,
        local_dir = local_dir,
        mag_merge_script = mag_merge_script        
    output:
        boolean_matrix_path = boolean_matrix_path,
        merged_days_path = merged_days_path 
    shell:
        """
        outdir=$(dirname {output.boolean_matrix_path})
        echo $outdir
        
        mkdir -p $outdir

        
        touch {output.merged_days_path}
        touch {output.boolean_matrix_path}
        """