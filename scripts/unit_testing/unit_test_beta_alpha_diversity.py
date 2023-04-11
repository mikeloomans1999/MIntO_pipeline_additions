
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform
from beta_alpha_diversity import read_matrix_file, alpha_diversity, beta_diversity

# Define test data
data = {
    'sample1': [True, False, True, False],
    'sample2': [True, True, False, False],
    'sample3': [False, False, True, True]
}
matrix = pd.DataFrame.from_dict(data, orient='index', columns=['sp1', 'sp2', 'sp3', 'sp4'])
sample_names = list(matrix.columns)

# Define expected outputs
expected_alpha_div = 0.75
expected_beta_div = pd.DataFrame.from_dict({
    'sample1': [0, 0.5, 1],
    'sample2': [0.5, 0, 0.67],
    'sample3': [1, 0.67, 0]
})

# Define unit tests
def test_read_matrix_file():
    filename = 'test.tsv'
    matrix = read_matrix_file(filename)
    expected_matrix = pd.DataFrame.from_dict(data, orient='index', columns=['sp1', 'sp2', 'sp3', 'sp4'])
    assert matrix.equals(expected_matrix)

def test_alpha_diversity():
    alpha_div = alpha_diversity(matrix, sample_names)
    assert np.isclose(alpha_div, expected_alpha_div)

def test_beta_diversity():
    beta_div = beta_diversity(matrix, sample_names)
    assert beta_div.equals(expected_beta_div)

# Run unit tests
test_read_matrix_file()
test_alpha_diversity()
test_beta_diversity()
