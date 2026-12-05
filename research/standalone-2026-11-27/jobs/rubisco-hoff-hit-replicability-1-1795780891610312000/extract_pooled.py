"""Convert the authors' archived R data frame to the fields used here.

This source-preparation step requires rdata. Analysis reads the cached derivative.
"""
import sys
import warnings

import rdata

warnings.filterwarnings("ignore", message="Missing constructor for R class")
source, output = sys.argv[1:]
frame = rdata.read_rda(source)["DESeq_result_table"]
columns = ["sgRNA_target", "condition", "mean_fitness", "norm",
           "WT_fitness", "K214_fitness"]
frame[columns].drop_duplicates().to_csv(output, index=False)
