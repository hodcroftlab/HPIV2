rule all:
    input:
        augur_jsons = "auspice/HPIV2.json"

##############################
# Rule to handle input and config files
###############################

rule files:
    input:
        dropped_strains =   "config/dropped_strains.txt",
        reference =         "ingest/data/references/hpiv2_full_reference.gb"    ,
        lat_longs =         "config/lat_longs.tsv",
        auspice_config =    "config/auspice_config.json",
        colors =            "config/colors.tsv",
        clades =            "config/clades_genome.tsv",
        regions=            "config/geo_regions.tsv",
        metadata=           "data/metadata.tsv",
        extended_metadata=  "data/PF2_UoN_NL_metadata.tsv", 
        unpublished_sequences= "data/PF2_UoN_NL_Clair3_all.renamed.fas" 

files = rules.files.input

##############################
# Download from NBCI Virus with ingest snakefile
###############################

# workdir: "ingest"
# include: "ingest/Snakefile"
# workdir: ".."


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
        public = rules.fetch.output,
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
        unpublished = files.extended_metadata
    output:
        final_metadata = "results/final_metadata.tsv"
    shell:
        """
       python scripts/merge_tsv.py \
       --inputfile1 {input.public}\
       --inputfile2 {input.unpublished} \
       --outputfile {output.final_metadata}

        """    


###########################
#Nextclade needs the reference in fasta format, whereas Augur prefers the .gb format
###########################

rule reference_gb_to_fasta:
    message:
        """
        Converting reference sequence from genbank to fasta format and putting it in the results folders 
        """
    input:
        reference = files.reference

    output:
        reference = "results/reference_sequence.fasta"
    run:
        from Bio import SeqIO 
        SeqIO.convert(input.reference, "genbank", output.reference, "fasta")



# rule blast:
#     input: 
#         blast_db_file = rules.reference_gb_to_fasta.output.reference,  # Provide a BLAST reference
#         seqs_to_blast = rules.merge_sequence_files.output.sequences
#     output:
#         blast_out = "temp/blast_out.csv"
#     params:
#         blast_db = "temp/blast_database"
#     shell:
#         """
#         sed -i 's/-//g' {input.seqs_to_blast}
#         makeblastdb -in {input.blast_db_file} -out {params.blast_db} -dbtype nucl
#         blastn -task blastn -query {input.seqs_to_blast} -db {params.blast_db} \
#             -outfmt '10 qseqid sseqid pident length mismatch gapopen qstart qend sstart \
#             send evalue bitscore qcovs' \
#             -out {output.blast_out} -evalue 0.0005
#         """


# rule blast_sort:
#     input:
#         blast_result = rules.blast.output.blast_out,  # BLAST output for specific proteins
#         input_seqs = rules.fetch.output.sequences
#     output:
#         sequences = "results/sequences.fasta",
#         blast_length= "results/blast_length.tsv"
#     params:
#         min_length = 10000,  # Min length
#         max_length = 15646 # Max length added 100 to actual length
#     shell:
#         """
#         python scripts/blast_sort.py --blast {input.blast_result} \
#             --seqs {input.input_seqs} \
#             --out_seqs {output.sequences} \
#             --out_length {output.blast_length} \
#             --min_length {params.min_length} \
#             --max_length {params.max_length}

        
#         """


###########################################################

rule index_sequences:
    message:
        """
        Creating an index of sequence composition for filtering.
        """
    input:
        sequences = rules.merge_sequence_files.output.sequences
    output:
        sequence_index = "results/sequence_index.tsv"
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
        sequences = rules.merge_sequence_files.output.sequences,
        sequence_index = rules.index_sequences.output.sequence_index,
        # metadata = rules.curate_meta_dates.output.final_metadata,
        metadata = rules.update_metadata.output.final_metadata,
        exclude = files.dropped_strains
    output:
        sequences = "results/filtered.fasta",
        metadata = "results/filtered_metadata.tsv"
    params:
        #group_by = "country year month", --group-by {params.group_by} \
        #sequences_per_group = 20,  --sequences-per-group {params.sequences_per_group} \
        min_date = 1940,
        strain_id_field= "accession",
        min_length = 10000 #--min-length {params.min_length}

        
        
    #conda: "ingest/workflow/envs/nextstrain.yaml"
    shell:
        """
        augur filter \
            --sequences {input.sequences} \
            --sequence-index {input.sequence_index} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id_field} \
            --exclude {input.exclude} \
            --exclude-ambiguous-dates-by year \
            --output {output.sequences} \
            --output-metadata {output.metadata} \
            --min-date {params.min_date} \
            --min-length {params.min_length}
            
            
        """



rule align:
    message:
            """
            Aligning sequences to {input.reference} using Nextalign.
            """
    input:
        sequences = rules.filter.output.sequences,
        reference = rules.reference_gb_to_fasta.output.reference
    output:
        alignment = "results/aligned.fasta"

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
        --include-reference false \
        --retry-reverse-complement true \
        --output-fasta {output.alignment} 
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
        tree = "results/tree_raw.nwk"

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
        metadata = rules.update_metadata.output.final_metadata,
        reference = rules.filter.output.metadata
    output:
        tree = "results/tree.nwk",
        node_data = "results/branch_lengths.json"
    params:
        coalescent = "opt",
        date_inference = "marginal",
        clock_filter_iqd = 3, # set to 6 if you want more control over outliers
        strain_id_field ="accession",
        #clock_rate = 0.004, # remove for estimation by augur; check literature
        #clock_std_dev = 0.0015

    shell:
        """
        augur refine \
            --tree {input.tree} \
            --alignment {input.alignment} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id_field} \
            --output-tree {output.tree} \
            --output-node-data {output.node_data} \
            --timetree \
            --coalescent {params.coalescent} \
            --date-confidence \
            --date-inference {params.date_inference} \
            --clock-filter-iqd {params.clock_filter_iqd}
        """
#--clock-std-dev {params.clock_std_dev} \
#--clock-rate {params.clock_rate}\

# ##############################
# # Ancestral sequences and amino acids
# ###############################

rule ancestral:
    message: "Reconstructing ancestral sequences and mutations"
    input:
        tree = rules.refine.output.tree,
        alignment = rules.align.output.alignment

    output:
        node_data = "results/nt_muts.json"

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
        reference = files.reference
    output:
        node_data = "results/aa_muts.json"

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
        metadata = rules.update_metadata.output.final_metadata
    output:
        node_data = "results/traits.json"
        
    params:
        traits = "country",
        strain_id_field= "accession"
    shell:
        """
        augur traits \
            --tree {input.tree} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id_field} \
            --output-node-data {output.node_data} \
            --columns {params.traits} \
            --confidence
        """

# ##############################
# # Assign clades or subgenotypes based on list provided
# ###############################
# rule clades: 
#     message: "Assigning clades according to nucleotide mutations"
#     input:
#         tree=rules.refine.output.tree,
#         aa_muts = rules.translate.output.node_data,
#         nuc_muts = rules.ancestral.output.node_data,
#         clades = files.clades # TODO: assign mutations to specific clades
#     output:
#         clade_data = "results/clades.json"

#     shell:
#         """
#         augur clades --tree {input.tree} \
#             --mutations {input.nuc_muts} {input.aa_muts} \
#             --clades {input.clades} \
#             --output-node-data {output.clade_data}
#         """

# #########################
# #  EXPORT
# #########################
rule export:
    message: "Creating auspice JSONs"
    input:
        tree = rules.refine.output.tree,
        metadata = rules.update_metadata.output.final_metadata,
        branch_lengths = rules.refine.output.node_data,
        traits = rules.traits.output.node_data,
        nt_muts = rules.ancestral.output.node_data,
        aa_muts = rules.translate.output.node_data,
        # clades = rules.clades.output.clade_data,
        colors = files.colors,
        lat_longs = files.lat_longs,
        auspice_config = files.auspice_config
    params:
        strain_id_field= "accession"

    output:
        auspice_json = "auspice/HPIV2.json"
        
    shell:
        """
        augur export v2 \
            --tree {input.tree} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id_field} \
            --node-data {input.branch_lengths} {input.traits} {input.nt_muts} \
                {input.aa_muts} \
            --colors {input.colors} \
            --lat-longs {input.lat_longs} \
            --auspice-config {input.auspice_config} \
            --output {output.auspice_json}
        """
        
# ###############################
# # Change from accession to strain name view in tree
# ################################

# rule rename_json:
#     input:
#         auspice_json= rules.export.output.auspice_json,
#         metadata =files.metadata,
#     output:
#         auspice_json="auspice/HCoV_HPIV2_.json"
#     params:
#         strain_id_field="accession",
#         display_strain_field= "strain"
#     shell:
#         """
#         python3 scripts/set_final_strain_name.py --metadata {input.metadata} \
#                 --metadata-id-columns {params.strain_id_field} \
#                 --input-auspice-json {input.auspice_json} \
#                 --display-strain-name {params.display_strain_field} \
#                 --output {output.auspice_json}

#         mkdir -p auspice/accession/ && mv {input.auspice_json} auspice/accession/
#         """

rule clean:
    message: "Removing directories: {params}"
    params:
        "*/results/*",
        "auspice/*",
        "temp/*", 
        "data/metadata.tsv",
        "data/sequences.fasta",
        "ingest/data/metadata.tsv",
        "ingest/sequences.fasta"

    shell:
        "rm -rfv {params}"