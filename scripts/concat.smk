#!/usr/bin/env python

'''
concatenating and merging of .faa files. 

Author: Mike Loomans

'''
# Get common config variables
# These are:
#   config_path, project_id, omics, working_dir, local_dir, minto_dir, script_dir, metadata
include: 'config_parser.smk'



# We need the main dir and the output dir of the SHIME directory. 
mag_merge_script = 'mag_abundance_merge_per_day.py' # From conda environment. 
# Define all outputs. 
def concat_best_hit_mags():
    result = expand("{wd}/{omics}/1-trimmed/{sample}/{sample}.{group}.paired.fq.gz", 
                    wd = working_dir,
                    omics = omics,
                    sample = config["ILLUMINA"] if "ILLUMINA" in config else [],
                    group=['1', '2']
                    )
    
rule create_boolean_matrix:
    input:
        relative_best_hit_file = relative_best_hit_file,
        shime_dir = shime_dir,
        threshold = threshold
    output:
        boolean_matrix = f"{output_folder}/boolean_matrix.txt"
    shell:
        """
         {mag_merge_script}
        --relative_best_hit_file {input.relative_best_hit_file} 
        --shime_dir {input.shime_dir} 
        --output_file {output.boolean_matrix} 
        --threshold {threshold}
        """
