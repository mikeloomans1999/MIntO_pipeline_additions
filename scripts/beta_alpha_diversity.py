# imports 
import argparse
import glob
import itertools
import multiprocessing
from collections import defaultdict
from os import makedirs, path
from multiprocessing import Pool
from scipy.spatial.distance import pdist, squareform

import numpy as np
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

def beta_diversity(df):
    """
    Calculate beta diversity from a pandas DataFrame containing relative proportions. 
    Each column represents species and each row a different sample. 
    """
    # Calculate the Jaccard distance between each column of the DataFrame
    distance_matrix = pdist(df, metric='braycurtis')

    # Convert distance to similarity matrix
    distance_matrix_sim = 1 - squareform(distance_matrix)

    distance_matrix_df = pd.DataFrame(distance_matrix_sim, index = df.index, columns=df.index)
    return distance_matrix_df


def alpha_diversity(proportions):
    """
    Calculate alpha diversity from a boolean pandas DataFrame, with the columns being samples and the rows indicating different MAGs.
    """
    proportions = [value for value in proportions if value !=0]
    
    # Calculate the Shannon entropy of the distribution of True values for each column (sample)
    alpha_div = -np.sum(proportions * np.log2(proportions), axis=0)
    return alpha_div

# Read the boolean matrix from the TSV file
matrix = pd.read_csv(relative_best_hit_file, delimiter='\t', header=0, index_col=0)

# Calculate alpha diversity
for sample in matrix.columns:   
    alpha_div = alpha_diversity(matrix[sample].to_list())

alpha_diversity_list = [alpha_diversity(matrix[sample].to_list()) for sample in matrix.columns]

with open(path.join(output_folder, "alpha_diversity.tsv"), 'w') as alpha_diversity_file:
    alpha_diversity_file.write("Sample\tAlpha Diversity\n")  # Write header
    
    for sample, alpha_val in zip(matrix.columns, alpha_diversity_list):
        alpha_diversity_file.write(f"{sample}\t{alpha_val}\n")


# Calculate beta diversity, transpose the dataframe so sample names are the index. 
beta_div_df = beta_diversity(matrix.T)
beta_div_df.to_csv(path.join(output_folder, "beta_diversity.tsv"), sep="/t")
