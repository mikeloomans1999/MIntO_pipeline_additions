#!/bin/bash

# Activate MIntO env
conda activate MIntO

# Set cwd
cd /projects/arumugam/people/mnc390/pipeline_additions_minto/

# Make output dir
mkdir -p scripts/unit_testing/output

# Run snakemake dir with various testing config files. #
# Run with false subset.
snakemake --snakefile scripts/concat.smk --configfile scripts/unit_testing/data/concat_false_subset.yaml --use-conda -j 4 > scripts/unit_testing/output/concat_false_subset.log

# Run without minto directory
snakemake --snakefile scripts/concat.smk --configfile scripts/unit_testing/data/concat_false_mintodir.yaml --use-conda -j 4 > scripts/unit_testing/output/concat_false_mintodir.log

# Run with non existent beta diversity metric.
snakemake --snakefile scripts/concat.smk --configfile scripts/unit_testing/data/concat_false_beta_metric.yaml --use-conda -j 4  > scripts/unit_testing/output/concat_false_beta_metric.log


