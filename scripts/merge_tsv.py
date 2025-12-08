import pandas as pd
import os
import argparse
from Bio import SeqIO
import numpy as np


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('--inputfile1', required=True, help='First TSV input file')
    parser.add_argument('--inputfile2', required=True, help='Excel with unpublished sample metadata')
    parser.add_argument('--inputfile3', required=True, help='TSV with published clades,sex, age')
    parser.add_argument('--inputfile4', required=True, help='Excel with updated dates')
    parser.add_argument('--outputfile',  required=True, help='Merged output file')
    
    return parser.parse_args()


def merge_tsv(inputfile1, inputfile2, inputfile3, inputfile4,outputfile):
    df1 = pd.read_csv(inputfile1, sep="\t",dtype=str)
    df2 = pd.read_excel(inputfile2,dtype=str)
    df2["date"] = pd.to_datetime(df2["date"], errors="coerce").dt.strftime("%Y-%m-%d")
    
    df3 = pd.read_csv(inputfile3, sep="\t",dtype=str)
    df4 = pd.read_excel(inputfile4)
    
    merged12 = pd.merge(df1, df2, on=["accession", "country", "date", "region", "host"], how="outer")
    merged = pd.merge(merged12, df3, on=["accession"], how="outer", suffixes=("_left", "_right"))
    
    def coalesce(a, b):
        return a if pd.notna(a) and a != "" else b

    merged["sex"] = merged.apply(lambda x: coalesce(x["sex_left"], x["sex_right"]), axis=1)
    merged["age"] = merged.apply(lambda x: coalesce(x["age_left"], x["age_right"]), axis=1)

    merged = merged.drop(columns=["sex_left", "sex_right", "age_left", "age_right"])

    for age in merged["age"]:
        try:
            merged["age"] = pd.to_numeric(merged["age"], errors='coerce')
        except:
            pass 
        
    bins = [0, 1, 5, 10, 15, 25, 45, 66, np.inf] 
    labels = ["<1", "1-4", "5-9", "10-14", "15-24", "25-44", "45-65", ">65"]
    big_bins = [0, 18, 64, np.inf]
    big_labels = ["0-17:child", "18-60:adult", "64+:elderly"]
    merged["age_category"] = pd.cut(merged["age"], bins=bins, labels=labels, right=False)
    merged["age_range"] = pd.cut(merged["age"], bins=big_bins, labels=big_labels, right=False)
    merged123 = merged
    merged123.set_index('accession', inplace=True)
    df4.set_index('accession', inplace=True)
    merged123.update(df4)
    
    merged123["clade"] = merged123["clade"].astype(str)  
    
    merged123.to_csv(outputfile, sep="\t", index=True)

if __name__ == "__main__":
    args = parse_args()
    merge_tsv(args.inputfile1, args.inputfile2, args.inputfile3, args.inputfile4,args.outputfile)