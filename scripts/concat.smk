#!/usr/bin/env python

'''
concatenating and merging of .faa files. 

Author: Mike Loomans
'''
# Get common config variables
# These are:
#   config_path, project_id, omics, working_dir, local_dir, minto_dir, script_dir, metadata
include: 'config_parser.smk'

# We need the main dir and the output dir of the local directory. 
mag_merge_script = 'mag_abundance_merge_per_day.py' # From conda environment. 
# Define all outputs. 
def concat_best_hit_mags():
    result = expand("{wd}/{omics}/1-trimmed/{sample}/{sample}.{group}.paired.fq.gz", 
                    wd = working_dir,
                    omics = omics,
                    sample = config["ILLUMINA"] if "ILLUMINA" in config else [],
                    group=['1', '2']
                    )

def merged_faa_files_output():

    output_files = [diet + '_' + day + '_merged_mags.faa']
    result=expand("{output_folder}/metaG/9-MAGs-post-analysis-prokka/{}")

def boolean_matrix():
    result=output_file(output_file)

rule all:
    input:
        output_file,
        merged_faa_files_output()
        
rule create_boolean_matrix:
    input:
        relative_best_hit_file = relative_best_hit_file,
        local_dir = local_dir,
        threshold = threshold
    output:
        boolean_matrix = f"{output_folder}/boolean_matrix.txt"
        # What does my output look like
        output_dir = expand("{local_dir}/metaG/9-1-MAGS-post-analysis-sequence-merge/{}")
    shell:
        """
        mkdir -p {output_dir}
         {mag_merge_script}
        --relative_best_hit_file {input.relative_best_hit_file} 
        --local_dir {input.local_dir}
        --output_dir {output_dir}
        --threshold {threshold}
        """
