# imports 
import argparse
import glob
import itertools
import multiprocessing
from collections import defaultdict
from os import makedirs, path
from multiprocessing import Pool

import numpy as np
import pandas as pd


####################
# Define functions #
####################

def read_params():
    p = argparse.ArgumentParser(description = ( 
        """ Given a relative best hit file [--relative_best_hit_file] for MAGs and associated shime directory [--shime_dir]
        with a given output directory [--output_folder] it transforms the relative best hit matrix into a boolean matrix
        using a threshold [--threshold]. The various faa files are concatenated per day and diet, this can be done in parallel 
        with the [--processes] option. 
        """),
        formatter_class = argparse.ArgumentDefaultsHelpFormatter )
    
    
    p.add_argument(
        "-i",
        '--relative_best_hit_file',
        help='Relative best hit file.',
        type=str
    )
    p.add_argument(
        "-o",
        '--output_folder',
        help='Output directory.',
        type=str
    )
    p.add_argument(
        "-s",
        '--shime_dir',
        help='Directory that contains the aminoacid and MAG profiles of each sample for the specific diet.',
        type=str
    )
    p.add_argument(
        '-p',
        '--processes',
        help='Number of processes that can be used in the execution of this script. The default is set to 1 process. ',
        type=int,
        default=1
    )
    p.add_argument(
        '-t',
        '--threshold',
        help="""Relative best hit file threshold where any value greater than this threshold is denoted as present [TRUE] and any 
        value lesser than the threshold is denoted as absent [FALSE]. The default is set to 0. """,
        type=float,
        default=0
    )
    return p.parse_args()

def create_boolean_matrix(df, threshold):
    """
    Store 'TRUE' for in a matrix of identical shape when a float cell value is greater than the threshold and vice versa.
    """
    # Store the header and index
    header = list(df.columns)
    index = df.index

    # Create a boolean matrix based on the threshold
    boolean_matrix = (df > threshold)

    # Add the header and index back to the binary matrix
    boolean_matrix.columns = header
    boolean_matrix.index = index
    return boolean_matrix

def get_faa_file_path(shime_dir, sample):
    """
    Get the faa file from a given directory and sample.                       
    """

    file_search_path = path.join(shime_dir, sample, '*.faa')
    try:
        file_of_interest = glob.glob(file_search_path)[0]
    except:
        print(sample + ' File was not found')
        file_of_interest = ''
    return file_of_interest

def read_faa_to_dict(faa_file_path):
    """
    Reads an .faa files with the associated configuration to a python dictionary object.
    """

    # If the faa file exists, append its contents to the output file
    seq_id = ''
    sequence = ''
    aa_seq_dict={}
    with open(faa_file_path, 'r') as faa_file:
        for line in faa_file:
            line = line.strip()
            if line.startswith('>'):
                if sequence:
                    aa_seq_dict[seq_id] = sequence
                    sequence = ''
                seq_id = line[1:]
            else:
                sequence += line
        aa_seq_dict[seq_id] = sequence  # Add last sequence to dictionary                    
    return aa_seq_dict

def find_dict_overlap(dict1, dict2): # Redundant as of yet. 
    """
    Get overlap between two dictionaries. 
    """
    overlap = {}
    for key in dict1:
        # Find seq_id match and check if the sequences are the same. 
        if key in dict2 and dict1[key] == dict2[key]:
            overlap[key] = dict1[key]
    return overlap

def write_faa_from_dict(dict_obj, output_file):
    """
    Write a .faa file from a python dictionary object. 
    """

    with open(output_file, 'w') as f:
        for key, value in dict_obj.items():
            f.write('>' + key + '\n')
            f.write(value + '\n')

def read_write_faa(boolean_matrix, day, diet, shime_dir, output_folder):
    """
    Read the different .faa files concat those files and write the concatenated files to the out_dir. 
    """
    aa_seq_dict = {}
    dir_output_file = path.join(output_folder, diet + '_' + day + '_merged_mags.faa')
    mag_dirs = boolean_matrix.index

    # get list of mag files specific for each day.
    filtered_mag_files_names = [i for (i, v) in zip(mag_dirs, boolean_matrix[day]) if v]

    # Read each mag file and make a sum mag file.
    for mag_file_name in filtered_mag_files_names:
        # Read faa file and concat
        absolute_mag_file_path = get_faa_file_path(shime_dir, mag_file_name)
        try:
            mag_dict = read_faa_to_dict(absolute_mag_file_path)
        except:
            print(absolute_mag_file_path)
            continue
        aa_seq_dict = {**aa_seq_dict, **mag_dict}  # merge so there are no duplicate sequences.


    # write aa seq dict
    write_faa_from_dict(aa_seq_dict, dir_output_file)

    # return aa seq dict
    return aa_seq_dict


def merge_write_mags(boolean_matrix, output_folder, diet, shime_dir, processes):
    """
    Divide tasks into different days and get the faa files per day for intersect and merge operations.
    """

    merged_dict = {}
    days = boolean_matrix.columns

    with Pool(processes) as p:  # Create pool
        # make and write a faa dir per day.
        faa_dicts = p.starmap(read_write_faa, zip(itertools.repeat(boolean_matrix), days, itertools.repeat(diet),
                                                  itertools.repeat(shime_dir), itertools.repeat(output_folder)))

    for faa_dict in faa_dicts:
        merged_dict.update(faa_dict)

    merged_faa_file_path = path.join(output_folder, diet + '_all_merged_mags.faa')
    write_faa_from_dict(merged_dict, merged_faa_file_path)


###########################################
# Reading params and performing functions #
###########################################

# Variables
args = read_params()

relative_best_hit_file = args.relative_best_hit_file
output_folder = args.output_folder
shime_dir = args.shime_dir
processes = args.processes
threshold = args.threshold


# Make output dir if it does not exist yet. 
if not path.exists(output_folder):
    makedirs(output_folder, exist_ok=True)

diet = [directory for directory in shime_dir.split('/') if 'Diet' in directory][0]


# Read the best hit file using Pandas
df = pd.read_csv(relative_best_hit_file, delimiter='\t', header=0, index_col=0)
boolean_matrix = create_boolean_matrix(df, threshold)
boolean_matrix.to_csv(path.join(output_folder, 'binary_matrix_file.tsv') , sep='\t')

# Merge and concatenate
merge_write_mags(boolean_matrix, output_folder, diet, shime_dir, processes)

# Calculate alpha and beta diversity. 




