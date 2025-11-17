import pandas as pd
import matplotlib.pyplot as plt
import argparse


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('--inputfile1', required=True, help='First TSV input file')
    parser.add_argument('--outputfile1', required=True, help='Clades over time output file')
    
    return parser.parse_args()

def clades_over_time(inputfile1, outputfile1):
    df = pd.read_csv(inputfile1, sep="\t")

    date = "date"
    clade = "clade_membership"
    
    # Convert dates → years
    df[date] = pd.to_datetime(df[date], errors="coerce")
    df["year"] = df[date].dt.year

    # Count strains per clade per year
    counts = (
        df.groupby(["year", clade])
        .size()
        .reset_index(name="count")
    )

    # Pivot to wide format for stacked area plot
    pivot = counts.pivot(index="year", columns=clade, values="count").fillna(0)

    # Sort by year
    pivot = pivot.sort_index()

    #Plot
    plt.figure(figsize=(12, 6))
    plt.stackplot(
        pivot.index,
        pivot.T,                 # transpose so each row is a clade
        labels=pivot.columns
    )

    plt.xlabel("Year")
    plt.ylabel("Number of Public Sequences")
    plt.title("Clade Distribution Over Time")
    plt.legend(title="Clade", loc="upper left", bbox_to_anchor=(1, 1))
    plt.tight_layout()
    plt.savefig(outputfile1, dpi=300)

if __name__ == "__main__":
    args = parse_args()
    clades_over_time(args.inputfile1, args.outputfile1)