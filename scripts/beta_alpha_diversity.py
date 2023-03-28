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

def read_matrix_file(filename):
    """
    This function reads a boolean matrix file with rows representing unique species and columns representing unique
    samples using pandas.
    """
    matrix = pd.read_csv(filename, sep='\t', index_col=0)
    return matrix


def alpha_diversity(matrix, sample_names):
    """
    This function calculates the alpha diversity of a boolean matrix where the rows represent unique species and the
    columns represent unique samples.
    """
    num_rows, num_cols = matrix.shape
    num_unique_rows = matrix.drop_duplicates().shape[0]
    alpha_diversity = num_unique_rows / num_rows
    return alpha_diversity


def beta_diversity(matrix, sample_names):
    """
    This function calculates the beta diversity of a boolean matrix where the rows represent unique species and the
    columns represent unique samples.
    """
    dist_matrix = pdist(matrix.transpose(), metric='jaccard')
    beta_diversity = squareform(dist_matrix)
    beta_diversity = pd.DataFrame(beta_diversity, index=sample_names, columns=sample_names)
    return beta_diversity

# Read the boolean matrix from the TSV file
matrix = pd.read_csv(filename, sep='\t', index_col=0)
sample_names = list(matrix.columns)

# Calculate alpha diversity
alpha_div = alpha_diversity(matrix, sample_names)

# Calculate beta diversity
beta_div = beta_diversity(matrix, sample_names)

