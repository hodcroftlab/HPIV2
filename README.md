# HPIV2 Nextstrain Analysis
This repository provides a comprehensive Nextstrain analysis of Human Parainfluenza Virus 2 (HPIV2). The build includes curated sequences, metadata, and a full phylogenetic workflow powered by Snakemake.

You can run the build on full genome, hemagglutinin-neuraminidase, fusion, nucleopore, large protein, V or P protein sequences (typically ≥15000, ≥1700, ≥1600, ≥1500, ≥6700, ≥500, and ≥1100 bp, respectively) and visualize phylogenies using Auspice.

## Overview
This analysis includes:

A Snakemake-based workflow to run a full-genome, fusion or hemagglutinin-neuraminidase gene ¨[Nextstrain](https://nextstrain.org/) build

Sequence ingestion (automated or manual)

Configurable metadata and visualization settings

Output files compatible with Auspice for interactive exploration

If you're unfamiliar with Nextstrain or need help setting it up, refer to the official Nextstrain documentation.

## Configuration Files
Configuration files are located in config/ and whole_genome/config/. These include:

colors.tsv: Color assignments for clades or regions

geo_regions.tsv: Mapping of countries to regions

lat_longs.tsv: Latitude and longitude for geographic visualization

dropped_strains.txt: List of excluded strains

clades_genome.tsv: (Optional) Clade definitions for coloring or grouping

reference_sequence.gb: GenBank-formatted reference genome

auspice_config.json: Auspice settings for customizing visualization

## Ingest 

To fetch the reference sequence from Genbank

''' python3 ingest/bin/generate_from_genbank.py --reference "NC_003443" --output-dir ingest/data/references/ '''

CDS fields were specified manually and updated in the Snakefile to reflect the same  field names 

