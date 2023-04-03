#!/usr/bin/env python

'''
Reading of beta and alpha diversity paramters. 
Authors: Carmen Saenz, Mani Arumugam
'''
import snakemake

config_path = 'configuration yaml file' # + args[args_idx+1]
print(" *******************************")
print(" Reading configuration yaml file: ", config_path)
print(" *******************************")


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
if config['relative_best_hit_file'] is None:
    print('WARNING in ', config_path, ': relative_best_hit_file variable is empty. Samples will be analyzed excluding the metadata.')
    metadata=config["relative_best_hit_file"]
    #metadata="None"
elif config['relative_best_hit_file'] == "None":
    print('WARNING in ', config_path, ': relative_best_hit_file variable is empty. Samples will be analyzed excluding the metadata.')
    metadata=config["relative_best_hit_file"]
if config['METADATA'] is not None:
    if path.exists(config['relative_best_hit_file']) is False:
        print('ERROR in ', config_path, ': relative_best_hit_file variable path does not exit. Please, complete ', config_path)
    else:
        metadata=config["relative_best_hit_file"]