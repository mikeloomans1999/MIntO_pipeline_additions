# imports 
import argparse
import glob
import itertools
from os import makedirs, path
from multiprocessing import Pool, Manager
import pandas as pd

####################
# Define functions #
####################

def read_params():
    p = argparse.ArgumentParser(description = ( 
        """ Given a relative best hit file [--relative_best_hit_file] for MAGs and associated local directory [--local_dir]
        with a given output directory [--output_dir] it transforms the relative best hit matrix into a boolean matrix
        using a threshold [--threshold]. The various faa files are concatenated per sample, this can be done in parallel 
        with the [--processes] option. A specific subset of samples can be provdided with the [--samples] option, 
        if none are mentioned or "all" is entered this script will concatenate all the files in the merged_file.faa and 
        produce .faa files for each sample.
        """),
        formatter_class = argparse.ArgumentDefaultsHelpFormatter )
    
    p.add_argument(
        "-i",
        '--relative_best_hit_path',
        help='Relative best hit path.',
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
    p.add_argument(
        '-s',
        '--samples',
        help="""Samples names of samples that are needed, if all samples are needed fill in 'all' """,
        type=str,
        default="all"
    )
    return p.parse_args()

def create_boolean_matrix(df, threshold):
    """
    Store 'TRUE' for in a matrix of identical shape when a float cell value is greater than the threshold and vice versa.
    """
    index = df.index.tolist()
    columns = df.columns.tolist()
    boolean_matrix = pd.DataFrame(df.applymap(lambda x: x > threshold), index=index, columns=columns)    
    return boolean_matrix


def get_faa_file_path(local_dir, sample):
    """
    Get the faa file from a given directory and sample.                       
    """
    files = glob.glob(path.join(local_dir, sample, '*.faa'))
    if len(files):
        faa_file = files[0]
    else:
        faa_file = ""
    return faa_file

def read_faa_to_dict(faa_file_path):
    """
    Reads an .faa files with the associated configuration to a python dictionary object.
    """
    seq_dict={}
    with open(faa_file_path, 'r') as faa_file:
        for line in faa_file:
            line = line.strip()
            if line.startswith('>'):
                seq_id = line[1:]
                sequence = ''
                while True:
                    line = faa_file.readline().strip()
                    if not line or line.startswith('>'):
                        seq_dict[seq_id] = sequence
                        break
                    sequence += line
    return seq_dict

def write_faa_from_dict(dict_obj, output_file):
    """
    Write a .faa file from a python dictionary object. 
    """
    seq_lines = ['>{}\n{}\n'.format(k, v) for k, v in dict_obj.items()]
    with open(output_file, 'w') as f:
        f.writelines(seq_lines)


def merge_faa(boolean_matrix, sample, mag_dir, output_dir):
    """
    Read the different .faa files concat those files and write the concatenated files to the out_dir. 
    """
    aa_seq_dict = {}

    # get list of mag files specific for each sample
    mag_files = boolean_matrix.loc[boolean_matrix[sample], :].index

    # Read each mag file and concatenate sequences
    for mag_file in mag_files:
        # Get faa file path
        faa_file_path = get_faa_file_path(mag_dir, mag_file)
        if faa_file_path:
            mag_dict = read_faa_to_dict(faa_file_path)
            # Merge dictionaries without duplicates
            aa_seq_dict.update(mag_dict) # will keep latest entry. 
        elif "Unknown" not in mag_file:
            print(mag_file, "does not exist in given mag directory")

    # Return aa_seq_dict with the output file. 
    return aa_seq_dict

def read_merge_faa(tasks):
    """
    Read the previously created merged faa file for one sample if this file does not exist you will create it. 
    """
    
    boolean_matrix, sample, mag_dir, output_dir = tasks
    merged_faa_sample_path = path.join(output_dir, sample + '_merged_mags.faa')
    if not path.exists(merged_faa_sample_path):
        # If the merged faa file does not exist this function will write it and return the merged faa file. 
        merged_faa_sample_file = merge_faa(boolean_matrix, sample, mag_dir, output_dir)
        write_faa_from_dict(merged_faa_sample_file, merged_faa_sample_path)
    else:
        # The merged faa file already exists so it can be read to memory and returned for final merge between all samples. 
        merged_faa_sample_file = read_faa_to_dict(merged_faa_sample_path)
    return merged_faa_sample_file

def merge_write_mags(boolean_matrix, output_dir, mag_dir, processes, threshold, samples):
    """
    Divide tasks into different samples and get the faa files per sample for intersect and merge operations.
    """

    manager = Manager()
    merged_dict = manager.dict()
    if samples == None:
        samples = boolean_matrix.columns
    with Pool(processes) as pool:
        # make and write a faa dir per sample.
        tasks = [(boolean_matrix, sample, mag_dir, output_dir) for sample in samples]
        for faa_dict in pool.imap(read_merge_faa, tasks):
            merged_dict.update(faa_dict)

    merged_faa_file_path = path.join(output_dir, "all_merged_mags_{}.faa".format(threshold))
    
    # The merged dict is create depending on what samples you want to have, so if you don't want to you have all samples all only includes the sequences from your files.
    write_faa_from_dict(merged_dict, merged_faa_file_path)

###########################################
# Reading params and performing functions #
###########################################

# Variables
args = read_params()

relative_best_hit_path = args.relative_best_hit_path
output_dir = args.output_dir
mag_dir = args.mag_dir
processes = args.processes
threshold = args.threshold
samples = args.samples.split(',') if args.samples != 'all' else None

# Read the best hit file using Pandas
df = pd.read_csv(relative_best_hit_path, delimiter='\t', header=0, index_col=0)
boolean_matrix = create_boolean_matrix(df, threshold)
boolean_matrix.to_csv(path.join(output_dir, 'boolean_matrix_{}.tsv'.format(threshold)) , sep='\t')

# Merge and concatenate
merge_write_mags(boolean_matrix, output_dir, mag_dir, processes, threshold, samples)

