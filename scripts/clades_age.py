import pandas as pd
import matplotlib.pyplot as plt
import argparse
import numpy as np
import os

plt.rcParams.update({
    "font.size": 17,
    "axes.titlesize": 21,
    "axes.labelsize": 18,
    "xtick.labelsize": 16,
    "ytick.labelsize": 16,
    "legend.fontsize": 16,
    "legend.title_fontsize": 17,
})


def savefig_with_pdf(path, dpi=300):
    plt.savefig(path, dpi=dpi)
    pdf_path = os.path.splitext(path)[0] + ".pdf"
    plt.savefig(pdf_path)


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('--inputfile1', required=True, help='First TSV input file')
    parser.add_argument('--outputfile1', required=True, help='Clades over time output file')
    parser.add_argument('--outputfile2', required=True, help='Age over time output file')
    parser.add_argument('--outputfile3', required=True, help='Age vs Clade output file')
    parser.add_argument('--outputfile4', required=True, help='Age range vs Clade output file')
    
    return parser.parse_args()

def clades_over_time(inputfile1, outputfile1, outputfile2, outputfile3, outputfile4):
    df = pd.read_csv(inputfile1, sep="\t")

    date = "date"
    clade = "clade_membership"
    age = "age_category"
    age_range = "age_range"
    epitopes = "HN"
    
    age_group_map = {
        "<1": "0-4",
        "1-4": "0-4",
        "5-9": "5-14",
        "10-14": "5-14",
        "15-24": "15-65",
        "25-44": "15-65",
        "45-65": "15-65",
        ">65": ">65",
    }

    df[age] = df[age].fillna("Unknown")
    df[age] = df[age].map(age_group_map).fillna("Unknown")
    df[age_range] = df[age_range].fillna("Unknown")

    age_cat_order = ["Unknown", "0-4", "5-14", "15-65", ">65"]

    epi_clades = ["1", "1-2", "1-3", "2", "2-2", "2-3", "2-4", "2-5 SKL", "2-5 STI", "2-5 ITI","2-6"]
    
    clade_colours = {
    "1": "#2150BC",
    "1-2": "#4fa3d1",
    "1-3": "#478F4B",
    "2": "#d62728",
    "2-2": "#ff7f0e",
    "2-3": "#f4a261",
    "2-4": "#e76f51",
    "2-5": "#9467bd",
    "2-6": "#FF007F"
    }

    # All 2-5 epitope variants share the clade's colour; hatching tells them apart.
    # SKL is grouped with SRL and any other/poor-coverage motif (no hatch).
    epi_hatches = {
        "2-5 SKL": None,
        "2-5 STI": "xx",
        "2-5 ITI": "//",
    }

    epi_colours = {c: clade_colours[c.split(" ")[0]] for c in epi_clades}

    age_cat_colours = {
    "Unknown": "#898781",
    "0-4": "#86b6ef",
    "5-14": "#3987e5",
    "15-65": "#1c5cab",
    ">65": "#0d366b"
    }

    age_range_order = ["Unknown","0-17:child", "18-60:adult", "64+:elderly"]
     
    # Convert dates → years
    df["year"] = df[date].astype(str).str.extract(r"(\d{4})").astype("Int64")  #only pulling out year as first 4 digits because some dates weird
    df["year"] = pd.to_datetime(df["year"], format="%Y").dt.year

    # For clade 2-5 only, split by HN epitope motif. SKL is grouped with SRL
    # and any other/poor-coverage motif; all other clades are left as-is.
    def assign_epi_clade(row):
        if row[clade] != "2-5":
            return row[clade]
        epi = row[epitopes]
        if epi == "STI":
            return "2-5 STI"
        if epi == "ITI":
            return "2-5 ITI"
        return "2-5 SKL"

    df["clade_group"] = df.apply(assign_epi_clade, axis=1)

    # Count strains per clade (with 2-5 split by epitope) per year
    clade_counts = (
        df.groupby(["year", "clade_group"])
        .size()
        .reset_index(name="count")
    )
    clade_counts.to_csv("clade_counts.tsv", index=False, sep="\t") 

    # # Changing to wide format to make stacking easier
    clade_counts = clade_counts.pivot(index="year", columns="clade_group", values="count").fillna(0).sort_index()

    for c in epi_clades:
        if c not in clade_counts.columns:
            clade_counts[c] = 0  # Add column with all zeros if missing

    clade_counts = clade_counts[epi_clades]
    #Clade distribution over time plot
    # plt.figure(figsize=(12, 6))
    # plt.stackplot(
    #     clade_counts.index,
    #     clade_counts.T,                 
    #     labels=clade_counts.columns
    # )

    # plt.xlabel("Year")
    # plt.ylabel("Number of Public Sequences")
    # plt.title("Clade Distribution Over Time")
    # plt.legend(title="Clade", loc="upper left", bbox_to_anchor=(1, 1))
    # plt.tight_layout()
    # plt.savefig(outputfile1, dpi=300)
    
    #Clade-time graph as a percentage
    
    clade_counts_pct = clade_counts.div(clade_counts.sum(axis=1), axis=0) * 100
    fig, ax = plt.subplots(figsize=(12, 6))

    clade_counts_pct.plot(
        kind='bar',
        stacked=True,
        ax=ax,
        color=[epi_colours[c] for c in clade_counts_pct.columns]
    )

    # Hatch the 2-5 epitope variants so they're distinguishable at the same colour.
    for container, label in zip(ax.containers, clade_counts_pct.columns):
        hatch = epi_hatches.get(label)
        if hatch:
            for patch in container:
                patch.set_hatch(hatch)
                patch.set_edgecolor("black")
                patch.set_linewidth(0.5)

    ax.set_ylabel("Percentage (%)")
    ax.set_xlabel("Year")
    ax.set_title("Distribution of Clades over Time", pad=40)
    ax.legend(title="Clades", bbox_to_anchor=(1.05, 1), loc='upper left', frameon=False)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    for idx, total in clade_counts.sum(axis=1).items():
        ax.text(
            x=list(clade_counts.index).index(idx),
            y=101,
            s=f"n={int(total)}",
            ha='left',
            va='bottom',
            fontsize=13,
            rotation=45,
            clip_on=False,
        )


    plt.tight_layout(rect=[0, 0, 1, 0.92])
    savefig_with_pdf(outputfile1)
    
    
    # Count age groups per year
    age_year_counts = (
        df.groupby(["year", age])
        .size()
        .reset_index(name="count")
    )
    
    age_year_counts = age_year_counts.pivot(index="year", columns=age, values="count").fillna(0).sort_index()
    age_year_counts = age_year_counts[age_cat_order]

    #Age distribution over time plot
    
    age_year_pct = age_year_counts.div(age_year_counts.sum(axis=1), axis=0) * 100

    fig, ax = plt.subplots(figsize=(12, 6))

    age_year_pct.plot(
        kind='bar',
        stacked=True,
        ax=ax,
        color=[age_cat_colours[a] for a in age_year_pct.columns]
    )

    ax.set_ylabel("Percentage (%)")
    ax.set_xlabel("Year")
    ax.set_title("Age Category Distribution by Year (%)", pad=40)
    ax.legend(title="Age Category", bbox_to_anchor=(1.05, 1), loc='upper left', frameon=False)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    for idx, total in age_year_counts.sum(axis=1).items():
        ax.text(
            x=list(age_year_counts.index).index(idx),
            y=101,
            s=f"n={int(total)}",
            ha='left',
            va='bottom',
            fontsize=13,
            rotation=45,
            clip_on=False,
        )

    plt.tight_layout(rect=[0, 0, 1, 0.92])
    savefig_with_pdf(outputfile2)
    
     # Count age groups per clade group
    age_clade_counts = (
        df.groupby([clade, age])
        .size()
        .reset_index(name="count")
    )
    
    age_clade_counts = age_clade_counts.pivot(index=clade, columns=age, values="count").fillna(0) 
    
    for a in age_cat_order:
        if a not in age_clade_counts.columns:
            age_clade_counts[a] = 0
    
      
    age_clade_counts = age_clade_counts[age_cat_order]
    
    #Age vs Clade 
    
    age_clade_pct = age_clade_counts.div(age_clade_counts.sum(axis=1), axis=0) * 100
    
    fig, ax = plt.subplots(figsize=(12, 6))

    age_clade_pct.plot(
        kind='bar',
        stacked=True,
        ax=ax,
        color=[age_cat_colours[a] for a in age_clade_pct.columns]
    )

    ax.set_ylabel("Percentage (%)")
    ax.set_xlabel("Clade")
    ax.set_title("Distribution of Age Groups per Clade")
    ax.legend(title="Age Category", bbox_to_anchor=(1.05, 1), loc='upper left', frameon=False)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    for idx, total in age_clade_counts.sum(axis=1).items():
        ax.text(
            x=list(age_clade_counts.index).index(idx),
            y=100,
            s=f"n={int(total)}",
            ha='center',
            va='bottom',
            fontsize=14,
        )
    plt.tight_layout()
    savefig_with_pdf(outputfile3)
    
    
    # Count age range per clade group
    age_range_clade_counts = (
        df.groupby([clade, age_range])
        .size()
        .reset_index(name="count")
    )
 
    
    age_range_clade_counts =  age_range_clade_counts.pivot(index=clade, columns=age_range, values="count").fillna(0) 

    
    for ar in age_range_order:
        if ar not in age_range_clade_counts.columns:
            age_range_clade_counts[ar] = 0
    
    age_range_clade_counts =  age_range_clade_counts[age_range_order]
  
    #Age vs Clade 
    
    age_range_clade_pct =  age_range_clade_counts.div(age_range_clade_counts.sum(axis=1), axis=0) * 100

    
    fig, ax = plt.subplots(figsize=(12, 6))

    age_range_clade_pct.plot(
        kind='bar',
        stacked=True,
        ax=ax
    )

    ax.set_ylabel("Percentage (%)")
    ax.set_xlabel("Clade")
    ax.set_title("Distribution of Age Groups per Clade")
    ax.legend(title="Age Category", bbox_to_anchor=(1.05, 1), loc='upper left', frameon=False)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    for idx, total in age_range_clade_counts.sum(axis=1).items():
        ax.text(
            x=list(age_range_clade_counts.index).index(idx),
            y=100,
            s=f"n={int(total)}",
            ha='center',
            va='bottom',
            fontsize=14,
        )
    plt.tight_layout()
    savefig_with_pdf(outputfile4)

if __name__ == "__main__":
    args = parse_args()
    clades_over_time(args.inputfile1, args.outputfile1, args.outputfile2, args.outputfile3, args.outputfile4)