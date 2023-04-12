#!/usr/bin/env python

'''
Reading of beta and alpha diversity paramters. 
Authors: Carmen Saenz, Mani Arumugam
'''
import snakemake
import pandas as pd 

config_path = 'configuration yaml file' # + args[args_idx+1]
print(" *******************************")
print(" Reading configuration yaml file: ", config_path)
print(" *******************************")

def check_strings_in_list(str_list, main_str):
    for string in str_list:
        if string not in main_str:
            return False
    return True


# Variables from configuration yaml file
# PROJECT NAME
if config['PROJECT'] is None:
    print('ERROR in ', config_path, ': PROJECT variable is empty. Please, complete ', config_path)
else:
    project_id = config['PROJECT']
 
# WORKING DIR PATH
if config['working_dir'] is None:
    print('ERROR in ', config_path, ': working_dir variable is empty. Please, complete ', config_path)
elif path.exists(config['working_dir']) is False:
    print('WARNING in ', config_path, ': working_dir path does not exit. The directory will be created by MIntO')
    working_dir = config['working_dir']
else:
    working_dir = config['working_dir']

# THREADS
if config['threads'] is None:
    print('ERROR in ', config_path, ': threads variable is empty. Please, complete ', config_path)
elif type(config['threads']) != int:
    print('ERROR in ', config_path, ': threads variable is not an integer. Please, complete ', config_path)

# OMICS
if config['omics'] in ('metaG', 'metaT'):
    omics = config['omics']
else:
    print('ERROR in ', config_path, ': omics variable is not correct. "omics" variable should be metaG or metaT.')

# LOCAL DIR
if config['local_dir'] is None:
    print('ERROR in ', config_path, ': local_dir variable is empty. Please, complete ', config_path)
else:
    local_dir = config['local_dir']

# MINTO DIR
if config['minto_dir'] is None:
    print('ERROR in ', config_path, ': minto_dir variable in configuration yaml file is empty. Please, complete ', config_path)
elif path.exists(config['minto_dir']) is False:
    print('ERROR in ', config_path, ': minto_dir variable path does not exit. Please, complete ', config_path)
else:
    minto_dir=config["minto_dir"]
    script_dir=config["minto_dir"]+"/scripts"
# METADATA FILE
if config['METADATA'] is None:
    print('WARNING in ', config_path, ': METADATA variable is empty. Samples will be analyzed excluding the metadata.')
    metadata=config["METADATA"]
    #metadata="None"
elif config['METADATA'] == "None":
    print('WARNING in ', config_path, ': METADATA variable is empty. Samples will be analyzed excluding the metadata.')
    metadata=config["METADATA"]
if config['METADATA'] is not None:
    if path.exists(config['METADATA']) is False:
        print('ERROR in ', config_path, ': METADATA variable path does not exit. Please, complete ', config_path)
    else:
        metadata=config["METADATA"]

# relative best hit
if config['relative_best_hit_path'] is None:
    print('WARNING in ', config_path, ': relative_best_hit_path variable is empty. ')
    relative_best_hit_path=config["relative_best_hit_path"]
elif config['relative_best_hit_path'] == "None":
    print('WARNING in ', config_path, ': relative_best_hit_path variable is empty. ')
    relative_best_hit_path=config["relative_best_hit_path"]
if config['relative_best_hit_path'] is not None:
    if path.exists(config['relative_best_hit_path']) is False:
        print('ERROR in ', config_path, ': relative_best_hit_path variable path does not exit. Please, complete ', config_path)
    else:
        relative_best_hit_path=config["relative_best_hit_path"]
        
# Beta diversity matrix
list_metrics = ["unifrac","wunifrac","dpcoa","jsd","manhattan","euclidean","canberra","bray","kulczynski","jaccard"
,"gower","altGower","morisita","horn","mountford","raup","binomial","chao","cao","maximum","binary","minkowski"]
if config['beta_diversity_metric'] is None:
    print('WARNING in ', config_path, ': beta_diversity_metric variable is empty. ')
    beta_diversity_metric=config["beta_diversity_metric"]
elif config['beta_diversity_metric'] == "None":
    print('WARNING in ', config_path, ': beta_diversity_metric variable is empty. ')
    beta_diversity_metric=config["beta_diversity_metric"]
if config['beta_diversity_metric'] is not None:
    if config['beta_diversity_metric'] in list_metrics:
        beta_diversity_metric=config["beta_diversity_metric"]
    else:
        print('ERROR in ', beta_diversity_metric, ': beta_diversity_metric metric does not exit. Please, complete ', beta_diversity_metric)

# Requested samples
if config['requested_samples'] is None:
    print('WARNING in ', config_path, ': requested_samples variable is empty. ')
    requested_samples=config["requested_samples"]
elif config['requested_samples'] == "None":
    print('WARNING in ', config_path, ': requested_samples variable is empty. ')
    requested_samples=config["requested_samples"]
if config['requested_samples'] is not None:
    list_samples = pd.read_csv(relative_best_hit_path, sep="\t").columns.tolist()[1:]
    if config['requested_samples'] == "all":
        requested_samples=config["requested_samples"]
    elif check_strings_in_list(config['requested_samples'].split(","), list_samples):
        requested_samples=config["requested_samples"]
    else:
        print('ERROR in ', requested_samples, ': requested_samples metric does not exit. Please, complete ', beta_diversity_metric)
