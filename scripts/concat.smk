#!/usr/bin/env python

'''
concatenating and merging of .faa files. 

Author: Mike Loomans

'''
# Get common config variables
# These are:
#   config_path, project_id, omics, working_dir, local_dir, minto_dir, script_dir, metadata
include: 'config_parser.smk'


if config['raw_reads_dir'] is None:
    print('ERROR in ', config_path, ': raw_reads_dir variable in configuration yaml file is empty. Please, complete ', config_path)
else:
    raw_dir = config['raw_reads_dir']

if config['TRIMMOMATIC_threads'] is None:
    print('ERROR in ', config_path, ': TRIMMOMATIC_threads variable is empty. Please, complete ', config_path)
elif type(config['TRIMMOMATIC_threads']) != int:
    print('ERROR in ', config_path, ': TRIMMOMATIC_threads variable is not an integer. Please, complete ', config_path)

if config['TRIMMOMATIC_memory'] is None:
    print('ERROR in ', config_path, ': TRIMMOMATIC_memory variable is empty. Please, complete ', config_path)
elif type(config['TRIMMOMATIC_memory']) != int:
    print('ERROR in ', config_path, ': TRIMMOMATIC_memory variable is not an integer. Please, complete ', config_path)

if config['trimmomatic_adaptors'] in ('Skip', 'Quality'):
    pass
elif config['trimmomatic_adaptors'] is None:
    print('ERROR in ', config_path, ': trimmomatic_adaptors variable is empty. Please, complete ', config_path)
elif path.exists(config['trimmomatic_adaptors']) is False:
    print('ERROR in ', config_path, ': trimmomatic_adaptors variable path does not exit. Please, complete ', config_path)

trimmomatic_simple_clip_threshold = 10
if 'TRIMMOMATIC_simple_clip_threshold' in config:
    trimmomatic_simple_clip_threshold = config['TRIMMOMATIC_simple_clip_threshold']

if config['perc_remaining_reads'] is None:
    print('ERROR in ', config_path, ': perc_remaining_reads variable is empty. Please, complete ', config_path)

# So half of these are irrelevant 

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
