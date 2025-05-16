import argparse
import pandas as pd
from Bio import SeqIO

def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('--blast', required=True, help='BLAST results file (CSV)')
    parser.add_argument('--seqs', required=True, help='Input sequences file (FASTA)')
    parser.add_argument('--out_seqs', required=True, help='Output sequences file (FASTA)')
    parser.add_argument('--out_length', required=True, help='Output file displaying accession and corresponding length')
    parser.add_argument('--min_length', type=int, required=True, help='Minimum sequence length')
    parser.add_argument('--max_length', type=int, required=True, help='Maximum sequence length')
    return parser.parse_args()

def main():
    args = parse_args()
    length_range = (args.min_length, args.max_length)

    # Load BLAST results
    blast_results = pd.read_csv(args.blast, 
                                names=["qseqid","sseqid","pident","length","mismatch","gapopen",
                                        "qstart","qend","sstart","send","evalue","bitscore","qcovs"])
    
    # Load sequences
    sequences = list(SeqIO.parse(args.seqs, "fasta"))
    
    # Filter blast results and remove duplicates
    blast_results = blast_results.sort_values(['length', 'evalue'], ascending=[False, True]).drop_duplicates(subset='qseqid', keep='first')
    blast_results["diff_length_ref"] = abs(blast_results["send"] - blast_results["sstart"])
    
    blast_results[["qseqid", "diff_length_ref"]].to_csv(args.out_length, index=False, header=False)  # Needed for later metadata
    
    selected_seqs = []
    
    for seq_record in sequences:
        seq_length = len(seq_record.seq)
        if length_range[0] <= seq_length <= length_range[1]:
            selected_seqs.append(seq_record)

    # Debug: Check how many sequences are selected
    print(f"Sequences selected for output: {len(selected_seqs)}")
    if selected_seqs:
        SeqIO.write(selected_seqs, args.out_seqs, "fasta")
        print(f"Output written to {args.out_seqs}")
    else:
        print("No sequences retained after filtering.")

    # Log filtering stats
    print(f"Total input sequences: {len(sequences)}")
    print(f"Sequences retained after length filtering: {len(selected_seqs)}")

if __name__ == "__main__":
    main()
