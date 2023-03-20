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


# Variables
def read_params()
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-i",
        '--input',
        help='Relative best hit file.',
        type=str
    )
    parser.add_argument(
        "-o",
        '--out_dir',
        help='Output directory.',
        type=str
    )
    parser.add_argument(
        "-s",
        '--shime_dir',
        help='Directory that contains the aminoacid and MAG profiles of each sample for the specific diet.',
        type=str
    )
    parser.add_argument(
        '-c',
        '--processes',
        help='Number of processes that can be used in the execution of this script.',
        type=int,
        default=1
    )
    return parser.parse_args()

args = read_params()
# Make output dir if it does not exist yet. 
if not path.exists(args.input):
    makedirs(args.input, exist_ok=True)

diet = [directory for directory in args.shime_dir.split('/') if 'Diet' in directory][0]

####################
# Define functions #
####################
def create_boolean_matrix(df, threshold=0):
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

def get_faa_file_path(shime_dir, diet, sample):
    """
    Get the faa file from a given directory, diet (donor) and day.                       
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

def find_dict_overlap(dict1, dict2):
    """

    """
    overlap = {}
    for key in dict1:
        # Find seq_id match and check if the sequences are the same. 
        if key in dict2 and dict1[key] == dict2[key]:
            overlap[key] = dict1[key]
    return overlap

def write_faa_from_dict(dict_obj, output_file):
    """

    """

    with open(output_file, 'w') as f:
        for key, value in dict_obj.items():
            f.write('>' + key + '\n')
            f.write(value + '\n')

def read_write_faa(boolean_matrix, day, diet, shime_dir, out_dir):
    """
    First read the different .faa files concat those files and write the concatenated files to the out_dir. 
    """
    aa_seq_dict = {}
    dir_output_file = path.join(out_dir, diet + '_' + day + '_merged_mags.faa')
    mag_dirs = boolean_matrix.index

    # get list of mag files specific for each day.
    filtered_mag_files_names = [i for (i, v) in zip(mag_dirs, boolean_matrix[day]) if v]

    # Read each mag file and make a sum mag file.
    for mag_file_name in filtered_mag_files_names:
        # Read faa file and concat
        absolute_mag_file_path = get_faa_file_path(shime_dir, diet, mag_file_name)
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


def merge_write_mags(boolean_matrix, out_dir, diet, shime_dir, pool_size):
    """
    Divide tasks into different days and get the faa files per day for intersect and merge operations.
    """

    merged_dict = {}
    days = boolean_matrix.columns

    with Pool(pool_size) as p:  # Create pool
        # make and write a faa dir per day.
        faa_dicts = p.starmap(read_write_faa, zip(itertools.repeat(boolean_matrix), days, itertools.repeat(diet),
                                                  itertools.repeat(shime_dir), itertools.repeat(out_dir)))

    for faa_dict in faa_dicts:
        merged_dict.update(faa_dict)

    merged_faa_file_path = path.join(out_dir, diet + '_all_merged_mags.faa')
    write_faa_from_dict(merged_dict, merged_faa_file_path)

# Read the best hit file using Pandas
df = pd.read_csv(args.input, delimiter='\t', header=0, index_col=0)
boolean_matrix = create_boolean_matrix(df)
boolean_matrix.to_csv(path.join(args.out_dir, 'binary_matrix_file.tsv') , sep='\t')

# Merge and concatenate
merge_write_mags(boolean_matrix, args.out_dir, diet, args.shime_dir, args.processes)

# Calculate alpha and beta diversity. 




