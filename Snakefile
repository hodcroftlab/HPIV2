
wildcard_constraints:
    seg="fusion|hemagglutinin-neuraminidase|nucleocapsid|large-protein|v-protein|p-protein|whole-genome"  

# Define segments to analyze
segments = ["fusion", "hemagglutinin-neuraminidase", "nucleocapsid","large-protein", "v-protein", "p-protein", "whole-genome"] # This is only for the expand in rule all

# Expand augur JSON paths
rule all:
    input:
        augur_jsons = expand("auspice/HPIV2_{segs}.json", segs=segments),
        tip_frequencies = expand("auspice/HPIV2_{seg}_tip-frequencies.json", seg=segments)

##############################
# Rule to handle input and config files
###############################

rule files:
    input:
        sequence_length =   "{seg}",
        dropped_strains =   "config/dropped_strains.txt",
        reference =         "ingest/data/references/reference.gbk"    ,
        lat_longs =         "config/lat_longs.tsv",
        auspice_config =    "config/auspice_config.json",
        colors =            "config/colors.tsv",
        clades =            "{seg}/config/clades_genome.tsv",
        published_data =  "data/published_data.xlsx",
        regions=            "config/geo_regions.tsv",
        metadata=           "data/metadata.tsv",
        extended_metadata=  "data/PF2_UoN_NL_metadata.xlsx", 
        unpublished_sequences= "data/PF2_UoN_NL_Clair3_all.renamed.fas" ,
        updated_dates = "data/updated_dates.xlsx"

files = rules.files.input
FETCH_SEQUENCES = True

##############################
# Download from NBCI Virus with ingest snakefile
###############################

if FETCH_SEQUENCES == True:
    rule fetch:
        input:
            dir = "ingest"
        output:
            sequences="data/sequences.fasta",
            metadata=files.metadata
        params:
            seq="ingest/data/sequences.fasta",
            meta="ingest/data/metadata.tsv"
        shell:
            """
            cd {input.dir} 
            snakemake --cores 9 all
            cd ../
            cp -u {params.seq} {output.sequences}
            cp -u {params.meta} {output.metadata}
            """


###################################################

##############################
# Update strain names
# If strain name == accession -> fetching real strain names from genbank
# Depending on how many sequences you have, it will run for a long time! >30min. Comment out to skip!
###############################

rule update_strain_names:
    message:
        """
        Updating strain information in metadata.
        """
    input:
        file_in =  files.metadata
    params:
        backup = "data/strain_names_previous_run.tsv" 
    output:
        file_out = "data/updated_strain_names.tsv"
    shell:
        """
        time bash scripts/update_strain.sh {input.file_in} {params.backup} {output.file_out}
        """


##############################
#Merging public data with internal sample data 

###############################

rule merge_sequence_files:
    message:
        """
        Merging publicly available sequences with unpublished sequences"
        """
    input:
        public = rules.fetch.output.sequences,
        unpublished = files.unpublished_sequences 
    output:
        sequences = "results/all_sequences.fasta"
    shell:
        """
        cat {input.public} {input.unpublished} > {output.sequences}
        
        """

rule update_metadata:
    message: 
        """
        Merging metadata from publicly available sequences with metadata from unpublished sequences"
        """
    input: 
        public = files.metadata,
        unpublished = files.extended_metadata,
        published_clades = files.published_data,
        updated_dates = files.updated_dates
    output:
        final_metadata = "results/final_metadata.tsv"
    shell:
        """
       python scripts/merge_tsv.py \
       --inputfile1 {input.public}\
       --inputfile2 {input.unpublished} \
       --inputfile3 {input.published_clades} \
       --inputfile4 {input.updated_dates} \
       --outputfile {output.final_metadata}

        """    


###########################
#Nextclade needs the reference in fasta format, whereas Augur prefers the .gb format
# BLAST
# blast fasta files for HPIV2 proteins
# Extract protein-specific or whole-genome sequences
###############################

rule extract:
    input: 
        genbank_file = files.reference
    output: 
        extracted_fasta = "{seg}/results/extracted.fasta",    
        extracted_genbank = "{seg}/results/extracted.gbk" 
    params:
        product_name = "{seg}"
    shell:
        """
        python scripts/extract_gene_from_whole_genome.py \
        --genbank_file {input.genbank_file} \
        --output_fasta {output.extracted_fasta} \
        --product_name {params.product_name} \
        --output_genbank {output.extracted_genbank}

        """


rule blast:
    input: 
        blast_db_file = rules.extract.output.extracted_fasta,  
        seqs_to_blast = rules.merge_sequence_files.output.sequences
    output:
        blast_out = "{seg}/results/blast_out.csv"
    params:
        blast_db = "{seg}/results/blast_database"
    shell:
        """
        sed -i 's/-//g' {input.seqs_to_blast}
        makeblastdb -in {input.blast_db_file} -out {params.blast_db} -dbtype nucl
        blastn -task blastn -query {input.seqs_to_blast} -db {params.blast_db} \
            -outfmt '10 qseqid sseqid pident length mismatch gapopen qstart qend sstart \
            send evalue bitscore qcovs' \
            -out {output.blast_out} -evalue 0.0005
        """


rule blast_sort:
    input:
        blast_result = rules.blast.output.blast_out,  
        input_seqs = rules.merge_sequence_files.output.sequences
    output:
        sequences = "{seg}/results/sequences.fasta",
        blast_length= "{seg}/results/blast_{seg}_length.tsv"
    params:
        range = "{seg}",  # Determines which protein (or whole genome) is processed
        min_length = lambda wildcards: {"fusion": 990, "hemagglutinin-neuraminidase": 1543, "nucleocapsid" : 970,"large-protein" : 4000, "v-protein" : 406, "p-protein": 700,  "whole-genome": 9388}[wildcards.seg],  # Min length 
        max_length = lambda wildcards: {"fusion": 1670, "hemagglutinin-neuraminidase": 1725,  "nucleocapsid" : 1650,"large-protein" : 6800, "v-protein" : 680, "p-protein": 1200, "whole-genome": 15700}[wildcards.seg]  # Max length added 100 to actual length
    shell:
        """
        python scripts/blast_sort.py --blast {input.blast_result} \
            --seqs {input.input_seqs} \
            --out_seqs {output.sequences} \
            --out_length {output.blast_length} \
            --range {params.range} \
            --min_length {params.min_length} \
            --max_length {params.max_length}
        """

###########################################################

rule index_sequences:
    message:
        """
        Creating an index of sequence composition for filtering.
        """
    input:
        sequences = rules.blast_sort.output.sequences
    output:
        sequence_index = "{seg}/results/sequence_index.tsv"
    #conda: "ingest/workflow/envs/nextstrain.yaml"
    shell:
        """
        augur index \
            --sequences {input.sequences} \
            --output {output.sequence_index}
        """

rule filter:
    message:
    #- {params.sequences_per_group} sequence(s) per {params.group_by!s}
        """
        Filtering to
          
          - from {params.min_date} onwards
          - excluding strains in {input.exclude}
        """
    input:
        sequences = rules.blast_sort.output.sequences,
        sequence_index = rules.index_sequences.output.sequence_index,
        metadata = rules.update_metadata.output.final_metadata,
        exclude = files.dropped_strains
    output:
        sequences = "{seg}/results/filtered.fasta",
        metadata = "{seg}/results/filtered_metadata.tsv",
        log = "{seg}/results/output_log.tsv"
    params:
        min_date = 1940,
        strain_id_field= "accession",
        min_length = lambda wildcards: {"fusion": 990, "hemagglutinin-neuraminidase": 1543, "nucleocapsid" : 970,"large-protein" : 4000, "v-protein" : 406, "p-protein": 700,  "whole-genome": 9388}[wildcards.seg],  # Min length 
        max_length = lambda wildcards: {"fusion": 1670, "hemagglutinin-neuraminidase": 1725,  "nucleocapsid" : 1650,"large-protein" : 6800, "v-protein" : 680, "p-protein": 1200, "whole-genome": 15700}[wildcards.seg]  # Max length added 100 to actual length

    shell:
        """
        augur filter \
            --sequences {input.sequences} \
            --sequence-index {input.sequence_index} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id_field} \
            --metadata-delimiters "\t" \
            --exclude {input.exclude} \
            --exclude-ambiguous-dates-by year \
            --output-sequences {output.sequences} \
            --output-metadata {output.metadata} \
            --output-log {output.log} \
            --min-date {params.min_date} \
            --min-length {params.min_length} \
            --max-length {params.max_length}
        """


rule align:
    message:
            """
            Aligning sequences to {input.reference} using Nextalign.
            """
    input:
        sequences = rules.filter.output.sequences,
        reference = rules.extract.output.extracted_fasta,
    output:
        alignment = "{seg}/results/aligned.fasta",
        tsv = "{seg}/results/aligned.tsv"

    params:
            nuc_mismatch_all = 10,
            nuc_seed_length = 30
    shell:
        """
        nextclade run \
        {input.sequences}  \
        --input-ref {input.reference}\
        --allowed-mismatches {params.nuc_mismatch_all} \
        --min-length {params.nuc_seed_length} \
        --retry-reverse-complement true \
        --output-fasta {output.alignment} \
        --output-tsv {output.tsv}
        """


##############################
# Building a tree
###############################

rule tree:
    message:
        """
        Creating a maximum likelihood tree
        """
    input:
        alignment = rules.align.output.alignment

    output:
        tree = "{seg}/results/tree_raw.nwk"

    threads: 9
    shell:
        """
        augur tree \
            --alignment {input.alignment} \
            --nthreads {threads}\
            --output {output.tree}
        """

# ##############################
# # Refine to a timeline
# ###############################

rule refine:
    message:
        """
        Refining tree by rerooting and resolving polytomies
          - estimate timetree
          - use {params.coalescent} coalescent timescale
          - estimate {params.date_inference} node dates
          - filter tips more than {params.clock_filter_iqd} IQDs from clock expectation
          
        """
    input:
        tree = rules.tree.output.tree,
        alignment = rules.align.output.alignment,
        metadata = rules.filter.output.metadata,
    output:
        tree = "{seg}/results/tree.nwk",
        node_data = "{seg}/results/branch_lengths.json"
    params:
        coalescent = "opt",
        date_inference = "marginal",
        clock_filter_iqd = 4, 
        strain_id_field ="accession",
        
    shell:
        """
        augur refine \
            --tree {input.tree} \
            --alignment {input.alignment} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id_field} \
            --metadata-delimiters "\t" \
            --output-tree {output.tree} \
            --output-node-data {output.node_data} \
            --timetree \
            --coalescent {params.coalescent} \
            --date-confidence \
            --date-inference {params.date_inference} \
            --clock-filter-iqd {params.clock_filter_iqd} \
            --stochastic-resolve \
            --divergence-units mutations
        """

# ##############################
# # Ancestral sequences and amino acids
# ###############################

rule ancestral:
    message: "Reconstructing ancestral sequences and mutations"
    input:
        tree = rules.refine.output.tree,
        alignment = rules.align.output.alignment

    output:
        node_data = "{seg}/results/nt_muts.json"

    params:
        inference = "joint"
    shell:
        """
        augur ancestral \
            --tree {input.tree} \
            --alignment {input.alignment} \
            --output-node-data {output.node_data} \
            --keep-ambiguous\
            --inference {params.inference}
        """
 
rule translate:
    message: "Translating amino acid sequences"
    input:
        tree = rules.refine.output.tree,
        node_data = rules.ancestral.output.node_data,
        reference = rules.extract.output.extracted_genbank
    output:
        node_data = "{seg}/results/aa_muts.json"

    shell:
        """
        augur translate \
            --tree {input.tree} \
            --ancestral-sequences {input.node_data} \
            --reference-sequence {input.reference} \
            --output-node-data {output.node_data}
        """

rule traits:
    message: "Inferring ancestral traits for {params.traits!s}"
    input:
        tree = rules.refine.output.tree,
        metadata = rules.filter.output.metadata
    output:
        node_data = "{seg}/results/traits.json"
        
    params:
        traits = "country",
        strain_id_field= "accession"
    shell:
        """
        augur traits \
            --tree {input.tree} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id_field} \
            --metadata-delimiters "\t" \
            --output-node-data {output.node_data} \
            --columns {params.traits} \
            --confidence
        """

# ##############################
# # Assign clades or subgenotypes based on list provided
# ###############################
rule clades: 
    message: "Assigning clades according to nucleotide mutations"
    input:
        tree=rules.refine.output.tree,
        aa_muts = rules.translate.output.node_data,
        nuc_muts = rules.ancestral.output.node_data,
        clades = files.clades 
    output:
        clade_data = "{seg}/results/clades.json"

    shell:
        """
        augur clades --tree {input.tree} \
            --mutations {input.nuc_muts} {input.aa_muts} \
            --clades {input.clades} \
            --output-node-data {output.clade_data}
        """


rule tip_frequencies: 
    message: "Calculating tip frequencies over time"
    input:
        tree = rules.refine.output.tree,
        metadata = rules.filter.output.metadata
    output:
        node_data = "auspice/HPIV2_{seg}_tip-frequencies.json"
        
    params:
        pivot_interval = 3,
        pivot_interval_units = "months",
        narrow_bandwidth = 0.16,
        proportion_wide = 0,
        strain_id_field= "accession",
        min_date = "1980-01-01",
        
    shell:
        """
        augur frequencies \
            --method kde \
            --tree {input.tree} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id_field} \
            --metadata-delimiters "\t" \
            --pivot-interval {params.pivot_interval} \
            --pivot-interval-units {params.pivot_interval_units} \
            --narrow-bandwidth {params.narrow_bandwidth} \
            --proportion-wide {params.proportion_wide} \
            --min-date {params.min_date} \
            --output {output.node_data} 
        """


# Runs for both the whole-genome and HN-only builds
rule epitopes:
    wildcard_constraints:
        seg = "hemagglutinin-neuraminidase|whole-genome"
    input:
        anc_seqs = rules.ancestral.output.node_data,
        tree = rules.refine.output.tree,
        reference = rules.extract.output.extracted_genbank
    output:
        node_data = "{seg}/results/epitopes.json"
    params:
        epitopes = {'HN':[110,344,479]},
        min_count = 1
    run:
        import json
        from collections import defaultdict
        from augur.translate import safe_translate
        from Bio import Phylo, SeqIO

        # The HN CDS sits at the start of the alignment for the HN-only
        # build, but partway through it for the whole-genome build - read
        # its location from the reference genbank so both are handled the
        # same way.
        genome_record = next(SeqIO.parse(input.reference, "genbank"))
        hn_location = next(
            f.location for f in genome_record.features
            if f.type == "CDS" and f.qualifiers.get("gene", [None])[0] == "HN"
        )
        hn_start, hn_end = int(hn_location.start), int(hn_location.end)

        manyXList = ["XXX", "SXX", "XXL", "XXI", "XXN", "IXX", "XXD"]
        with open(input.anc_seqs) as fh:
            anc = json.load(fh)["nodes"]

        T = Phylo.read(input.tree, 'newick')
        for node in T.find_clades(order='preorder'):
            for child in node:
                child.parent = node

        nodes = {}
        epitope_counts = {epi: defaultdict(int) for epi in params.epitopes}

        for node in T.find_clades(order='preorder'):
            n = node.name
            aa = safe_translate(anc[n]["sequence"][hn_start:hn_end])
            nodes[n] = {}
            for epi,pos in params.epitopes.items():
                # params.epitopes positions are 1-based (matching Auspice's
                # Genotype color-by numbering), aa is 0-based.
                nodes[n][epi] = "".join([aa[p-1] for p in pos])
                if epi == 'HN':
                    if nodes[n]['HN'] in manyXList:
                        nodes[n]['HN'] = "Poor coverage"
                    elif 'X' in nodes[n]['HN']:
                        nodes[n]['HN'] = nodes[node.parent.name]['HN']
                if not n.startswith('NODE_'):
                    epitope_counts[epi][nodes[n][epi]] += 1

        for node in nodes:
            for epi,seq in nodes[node].items():
                if seq == "Poor coverage":
                    continue
                min_count2 = params.min_count if epi != "HN" else 4
                if epitope_counts[epi][seq]<min_count2:
                    nodes[node][epi]='other'

        with open(output.node_data, 'w') as fh:
            json.dump({"epitopes": params.epitopes, "nodes":nodes}, fh)


# #########################
# #  EXPORT
# #########################

def get_epitope_node_data(wildcards):
    if wildcards.seg in ("hemagglutinin-neuraminidase", "whole-genome"):
        return f"{wildcards.seg}/results/epitopes.json"
    return []

rule export:
    message: "Creating auspice JSONs"
    input:
        tree = rules.refine.output.tree,
        metadata = rules.filter.output.metadata,
        branch_lengths = rules.refine.output.node_data,
        traits = rules.traits.output.node_data,
        nt_muts = rules.ancestral.output.node_data,
        aa_muts = rules.translate.output.node_data,
        clades = rules.clades.output.clade_data,
        colors = files.colors,
        lat_longs = files.lat_longs,
        auspice_config = files.auspice_config,
        tip_frequencies = rules.tip_frequencies.output.node_data,
        epitopes = get_epitope_node_data,

    params:
        strain_id_field= "accession"

    output:
        auspice_json = "auspice/HPIV2_{seg}.json"

    shell:
        """
        augur export v2 \
            --tree {input.tree} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id_field} \
            --metadata-delimiters "\t" \
            --node-data {input.branch_lengths} {input.traits} {input.nt_muts} \
                {input.aa_muts} {input.clades} {input.tip_frequencies} {input.epitopes} \
            --colors {input.colors} \
            --lat-longs {input.lat_longs} \
            --auspice-config {input.auspice_config} \
            --output {output.auspice_json}
        """



rule clean:
    message: "Removing directories: {params}"
    params:
        "*/results/*",
        "results/*",
        "auspice/*",
        "temp/*", 
        "data/metadata.tsv",
        "data/sequences.fasta",
        "ingest/data/metadata.tsv",
        "ingest/sequences.fasta"

    shell:
        "rm {params}"