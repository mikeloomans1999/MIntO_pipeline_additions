# imports 
import argparse
from os import path
from multiprocessing import Pool
import numpy as np
import pandas as pd
from scipy import pairwise_distances, squareform

####################
# Define functions #
####################

def read_params():
    p = argparse.ArgumentParser(description = ( 
        """ Given a relative best hit matrix containiung species as index and samples as columns [--relative_best_hit_path] with a given output directory [--output_folder].
        it calculates the alpha and beta diversity measurements using the given metrics [--alpha_metric] and [--beta_metric].
        The beta metric can be calculted in parallel using the [--processes] option to specify the number of processes. 
        """),
        formatter_class = argparse.ArgumentDefaultsHelpFormatter )
    
    
    p.add_argument(
        "-i",
        '--relative_best_hit_path',
        help='relative best hit file path.',
        type=str
    )
    p.add_argument(
        "-o",
        '--output_dir',
        help='Output directory.',
        type=str
    )
    p.add_argument(
        '-p',
        '--processes',
        help='Number of processes that can be used in the execution of this script. The default is set to 1 process. ',
        type=int,
        default=1
    )
    return p.parse_args()


def beta_diversity(df):
    """
    Calculate beta diversity from a pandas DataFrame containing relative proportions. 
    Each column represents species and each row a different sample. 
    """
    # Calculate the distance between each row of the DataFrame. 
    distance_matrix = pairwise_distances(x = df, metric='braycurtis', n_jobs = processes)

    # Convert distance to similarity matrix
    distance_matrix_sim = 1 - squareform(distance_matrix)

    distance_matrix_df = pd.DataFrame(distance_matrix_sim, index = df.index, columns=df.index)
    return distance_matrix_df


def alpha_diversity(proportions_df):
    """
    Calculate alpha diversity from a boolean pandas DataFrame, with the columns being samples and the rows indicating different MAGs.
    """
    proportions_df = [value for value in proportions_df if value != 0]
    
    # Calculate the Shannon entropy of the distribution of True values for each column (sample)
    alpha_div = -np.sum(proportions_df * np.log2(proportions_df), axis=0)
    return alpha_div



###########################################
# Reading params and performing functions #
###########################################

# Variables
args = read_params()
output_folder = args.output_dir
processes = args.processes
relative_best_hit_path = args.relative_best_hit_path

# Read the boolean matrix from the TSV file
relative_best_hit_df = pd.read_csv(relative_best_hit_path, delimiter='\t', header=0, index_col=0)

# Calculate alpha diversity
for sample in relative_best_hit_df.columns:   
    alpha_div = alpha_diversity(relative_best_hit_df[sample].to_list())

alpha_diversity_list = [alpha_diversity(relative_best_hit_df[sample].to_list()) for sample in relative_best_hit_df.columns]

with open(path.join(output_folder, "alpha_diversity.tsv"), 'w') as alpha_diversity_file:
    alpha_diversity_file.write("Sample\tAlpha Diversity\n")  # Write header
    
    for sample, alpha_val in zip(relative_best_hit_df.columns, alpha_diversity_list):
        alpha_diversity_file.write("{sample}\t{alpha_val}\n".format(sample=sample, alpha_val=alpha_val))


# Calculate beta diversity, transpose the dataframe so sample names are the index. 
beta_div_df = beta_diversity(relative_best_hit_df.T)
beta_div_df.to_csv(path.join(output_folder, "beta_diversity.tsv"), sep='\t')
