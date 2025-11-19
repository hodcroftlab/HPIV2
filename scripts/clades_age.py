import pandas as pd
import matplotlib.pyplot as plt
import argparse
import numpy as np


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('--inputfile1', required=True, help='First TSV input file')
    parser.add_argument('--outputfile1', required=True, help='Clades over time output file')
    parser.add_argument('--outputfile2', required=True, help='Age over time output file')
    parser.add_argument('--outputfile3', required=True, help='Age vs Clade output file')
    
    return parser.parse_args()

def clades_over_time(inputfile1, outputfile1, outputfile2, outputfile3):
    df = pd.read_csv(inputfile1, sep="\t")

    date = "date"
    clade = "clade_membership"
    age = "age_category"
    
    # Convert dates → years
    df[date] = pd.to_datetime(df[date], errors="coerce")
    df["year"] = df[date].dt.year

    # Count strains per clade per year
    clade_counts = (
        df.groupby(["year", clade])
        .size()
        .reset_index(name="count")
    )
    
    # Count age groups per year
    age_year_counts = (
        df.groupby(["year", age])
        .size()
        .reset_index(name="count")
    )
    
     # Count clade groups per age group
    age_clade_counts = (
        df.groupby([age, clade])
        .size()
        .reset_index(name="count")
    )
    
    # Changing to wide format to make stacking easier
    clade_counts = clade_counts.pivot(index="year", columns=clade, values="count").fillna(0).sort_index()
    age_year_counts = age_year_counts.pivot(index="year", columns=age, values="count").fillna(0).sort_index()
    
    age_cat_order = ["<1", "1-4", "5-9", "10-14", "15-24", "25-44", "45-65", ">65"]
    
    age_clade_counts = age_clade_counts.pivot(index=age, columns=clade, values="count").fillna(0).reindex(age_cat_order)    
  
    #Clade distribution over time plot
    plt.figure(figsize=(12, 6))
    plt.stackplot(
        clade_counts.index,
        clade_counts.T,                 
        labels=clade_counts.columns
    )

    plt.xlabel("Year")
    plt.ylabel("Number of Public Sequences")
    plt.title("Clade Distribution Over Time")
    plt.legend(title="Clade", loc="upper left", bbox_to_anchor=(1, 1))
    plt.tight_layout()
    plt.savefig(outputfile1, dpi=300)
    
    #Age distribution over time plot
    
    age_year_pct = age_year_counts.div(age_year_counts.sum(axis=1), axis=0) * 100
    
    fig, ax = plt.subplots(figsize=(12, 6))

    age_year_pct.plot(
        kind='bar',
        stacked=True,
        ax=ax
    )

    ax.set_ylabel("Percentage (%)")
    ax.set_xlabel("Year")
    ax.set_title("Age Category Distribution by Year (%)")
    ax.legend(title="Age Category", bbox_to_anchor=(1.05, 1), loc='upper left')
    plt.tight_layout()
    plt.savefig(outputfile2, dpi=300)
    
    #Age vs Clade 
    
    age_clade_pct = age_clade_counts.div(age_clade_counts.sum(axis=1), axis=0) * 100
    
    fig, ax = plt.subplots(figsize=(12, 6))

    age_clade_pct.plot(
        kind='bar',
        stacked=True,
        ax=ax
    )

    ax.set_ylabel("Percentage (%)")
    ax.set_xlabel("Age Category")
    ax.set_title("Distribution of Clades by Age Group")
    ax.legend(title="Age Category", bbox_to_anchor=(1.05, 1), loc='upper left')
    plt.tight_layout()
    plt.savefig(outputfile3, dpi=300)
    


if __name__ == "__main__":
    args = parse_args()
    clades_over_time(args.inputfile1, args.outputfile1, args.outputfile2, args.outputfile3)