# imports 
import argparse
import glob
import itertools
from os import makedirs, path
from multiprocessing import Pool
import pandas as pd


####################
# Define functions #
####################

def read_params():
    p = argparse.ArgumentParser(description = ( 
        """ Given a relative best hit file [--relative_best_hit_file] for MAGs and associated local directory [--local_dir]
        with a given output directory [--output_folder] it transforms the relative best hit matrix into a boolean matrix
        using a threshold [--threshold]. The various faa files are concatenated per day, this can be done in parallel 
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
        '--local_dir',
        help='Directory that contains the aminoacid and MAG profiles of each sample.',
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

def get_faa_file_path(local_dir, sample):
    """
    Get the faa file from a given directory and sample.                       
    """

    file_search_path = path.join(local_dir, sample, '*.faa')
    try:
        file_of_interest = glob.glob(file_search_path)[0]
    except:
        # print(sample + ' File was not found')
        file_of_interest = ''
    return file_of_interest

def read_faa_to_dict(faa_file_path):
    """
    Reads an .faa files with the associated configuration to a python dictionary object.
    """

    # If the faa file exists, append its contents to the output file
    seq_id = ''
    sequence = ''
    seq_dict={}
    with open(faa_file_path, 'r') as faa_file:
        for line in faa_file:
            line = line.strip()
            if line.startswith('>'):
                if sequence:
                    seq_dict[seq_id] = sequence
                    sequence = ''
                seq_id = line[1:]
            else:
                sequence += line
        seq_dict[seq_id] = sequence  # Add last sequence to dictionary                    
    return seq_dict


def write_faa_from_dict(dict_obj, output_file):
    """
    Write a .faa file from a python dictionary object. 
    """

    with open(output_file, 'w') as f:
        for key, value in dict_obj.items():
            f.write('>' + key + '\n')
            f.write(value + '\n')

def read_write_faa(boolean_matrix, day, local_dir, output_folder):
    """
    Read the different .faa files concat those files and write the concatenated files to the out_dir. 
    """
    aa_seq_dict = {}
    output_file = path.join(output_folder, day + '_merged_mags.faa')
    mag_dirs = boolean_matrix.index

    # get list of mag files specific for each day.
    filtered_mag_files_names = [i for (i, v) in zip(mag_dirs, boolean_matrix[day]) if v]

    # Read each mag file and make a sum mag file.
    for mag_file_name in filtered_mag_files_names:
        # Read faa file and concat
        absolute_mag_file_path = get_faa_file_path(local_dir, mag_file_name)
        if "unknown" not in mag_file_name:
            mag_dict = read_faa_to_dict(absolute_mag_file_path)
        aa_seq_dict = {**aa_seq_dict, **mag_dict}  # merge so there are no duplicate sequences.
    # write aa seq dict
    write_faa_from_dict(aa_seq_dict, output_file)

    # return aa seq dict
    return aa_seq_dict

def read_or_write_merge_faa(boolean_matrix, day, local_dir, output_folder):
    """
    Read the previously created merged faa file for one day if this file does not exist you will create it. 
    """

    if not path.join(output_folder, day + '_merged_mags.faa').exists():
        # If the merged faa file does not exist this function will write it and return the merged faa file. 
        day_merge_faa = read_write_faa(boolean_matrix, day, local_dir, output_folder)
    else:
        # The merged faa file already exists so it can be read to memory and returned for final merge between all days. 
        output_file = path.join(output_folder, day + '_merged_mags.faa')
        day_merge_faa = read_faa_to_dict(output_file)
    return day_merge_faa

def merge_write_mags(boolean_matrix, output_folder, local_dir, processes):
    """
    Divide tasks into different days and get the faa files per day for intersect and merge operations.
    """

    merged_dict = {}
    days = boolean_matrix.columns

    with Pool(processes) as p:  # Create pool
        # make and write a faa dir per day.
        faa_dicts = p.starmap(read_or_write_merge_faa, zip(itertools.repeat(boolean_matrix), days,
                                                  itertools.repeat(local_dir), itertools.repeat(output_folder)))

    for faa_dict in faa_dicts:
        merged_dict.update(faa_dict)

    merged_faa_file_path = path.join(output_folder, 'all_merged_mags.faa')
    write_faa_from_dict(merged_dict, merged_faa_file_path)

###########################################
# Reading params and performing functions #
###########################################

# Variables
args = read_params()

relative_best_hit_file = args.relative_best_hit_file
output_folder = args.output_folder
local_dir = args.local_dir
processes = args.processes
threshold = args.threshold

# Make output dir if it does not exist yet. 
if not path.exists(output_folder):
    makedirs(output_folder, exist_ok=True)

# Read the best hit file using Pandas
df = pd.read_csv(relative_best_hit_file, delimiter='\t', header=0, index_col=0)
boolean_matrix = create_boolean_matrix(df, threshold)
boolean_matrix.to_csv(path.join(output_folder, 'binary_matrix_file.tsv') , sep='\t')

# Merge and concatenate
merge_write_mags(boolean_matrix, output_folder, local_dir, processes)

