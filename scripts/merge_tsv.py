import pandas as pd
import os
import argparse
from Bio import SeqIO


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('--inputfile1', required=True, help='First TSV input file')
    parser.add_argument('--inputfile2', required=True, help='Second TSV input file')
    parser.add_argument('--outputfile',  required=True, help='Merged output file')
    
    return parser.parse_args()


def merge_tsv(inputfile1, inputfile2, outputfile):
    df1 = pd.read_csv(inputfile1, sep="\t")
    df2 = pd.read_csv(inputfile2, sep="\t")

    # print("metadata.tsv columns:", df1.columns.tolist())
    # print("PF2_UoN_NL_metadata.tsv columns:", df2.columns.tolist())

    merged = pd.merge(df1, df2, on=["accession", "country", "date"], how="outer")
    merged.to_csv(outputfile, sep="\t", index=False)


if __name__ == "__main__":
    args = parse_args()
    merge_tsv(args.inputfile1, args.inputfile2, args.outputfile)