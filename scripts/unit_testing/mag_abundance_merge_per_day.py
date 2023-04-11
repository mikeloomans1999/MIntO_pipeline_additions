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
        with a given output directory [--output_dir] it transforms the relative best hit matrix into a boolean matrix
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
        '--output_dir',
        help='Output directory.',
        type=str
    )
    p.add_argument(
        "-m",
        '--mag_dir',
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
    file_of_interest = ''
    file_search_path = path.join(local_dir, sample, '*.faa')
    files_found = glob.glob(file_search_path)
    if len(files_found) != 0:
        file_of_interest = files_found[0]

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

def merge_faa(boolean_matrix, day, mag_dir, output_dir):
    """
    Read the different .faa files concat those files and write the concatenated files to the out_dir. 
    """
    aa_seq_dict = {}
    output_file = path.join(output_dir, day + '_merged_mags.faa')
    mag_dirs = boolean_matrix.index

    # get list of mag files specific for each day.
    filtered_mag_files_names = [i for (i, v) in zip(mag_dirs, boolean_matrix[day]) if v]

    # Read each mag file and make a sum mag file.
    for mag_file_name in filtered_mag_files_names:
        # Read faa file and concat
        absolute_mag_file_path = get_faa_file_path(mag_dir, mag_file_name)
        if absolute_mag_file_path != "":
            mag_dict = read_faa_to_dict(absolute_mag_file_path)
        elif "Unknown" not in mag_file_name:
            print(mag_file_name, "does not exist in given mag direcory")
           
        aa_seq_dict = {**aa_seq_dict, **mag_dict}  # merge so there are no duplicate sequences.
    # write aa seq dict
    write_faa_from_dict(aa_seq_dict, output_file)

    # return aa seq dict
    return aa_seq_dict

def read_or_merge_faa(boolean_matrix, day, mag_dir, output_dir):
    """
    Read the previously created merged faa file for one day if this file does not exist you will create it. 
    """
    merged_faa_day_path = path.join(output_dir, day + '_merged_mags.faa')
    if not path.exists(merged_faa_day_path):
        # If the merged faa file does not exist this function will write it and return the merged faa file. 
        merged_faa_day_file = merge_faa(boolean_matrix, day, mag_dir, output_dir)
    else:
        # The merged faa file already exists so it can be read to memory and returned for final merge between all days. 
        merged_faa_day_file = read_faa_to_dict(merged_faa_day_path)
    return merged_faa_day_file

def merge_write_mags(boolean_matrix, output_dir, mag_dir, processes, threshold):
    """
    Divide tasks into different days and get the faa files per day for intersect and merge operations.
    """

    merged_dict = {}
    days = boolean_matrix.columns

    with Pool(processes) as p:  # Create pool
        # make and write a faa dir per day.
        faa_dicts = p.starmap(read_or_merge_faa, zip(itertools.repeat(boolean_matrix), days,
                                                  itertools.repeat(mag_dir), itertools.repeat(output_dir)))

    for faa_dict in faa_dicts:
        merged_dict.update(faa_dict)

    merged_faa_file_path = path.join(output_dir, 'all_merged_mags_{}.faa'.format(threshold))
    write_faa_from_dict(merged_dict, merged_faa_file_path)

###########################################
# Reading params and performing functions #
###########################################

# Variables
args = read_params()

relative_best_hit_file = args.relative_best_hit_file
output_dir = args.output_dir
mag_dir = args.mag_dir
processes = args.processes
threshold = args.threshold

# Read the best hit file using Pandas
df = pd.read_csv(relative_best_hit_file, delimiter='\t', header=0, index_col=0)
boolean_matrix = create_boolean_matrix(df, threshold)
boolean_matrix.to_csv(path.join(output_dir, 'boolean_matrix_{}.tsv'.format(threshold)) , sep='\t')

# Merge and concatenate
merge_write_mags(boolean_matrix, output_dir, mag_dir, processes, threshold)

