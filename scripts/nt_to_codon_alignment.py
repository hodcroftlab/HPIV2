#!/usr/bin/env python3

from Bio import SeqIO
from Bio.Seq import Seq
import subprocess
import sys
import tempfile
import os

# =======================
# INPUT / OUTPUT SETTINGS
# =======================
INPUT_NT_FASTA = "hemagglutinin-neuraminidase/results/sequences.fasta"    # your unaligned CDS FASTA
OUTPUT_CODON_ALIGNMENT = "results/hyphy/gene_codon_alignment.fasta"
REMOVED_SEQ_FILE = "results/hyphy/removed_sequences.txt"
GENETIC_CODE = 1  # standard genetic code

# =======================
# HELPER FUNCTION
# =======================
def die(msg):
    sys.exit(f"ERROR: {msg}")

# =======================
# STEP 0: Read sequences and filter problematic ones
# =======================
print("Step 0: Checking sequences for codon integrity...")

nt_records = list(SeqIO.parse(INPUT_NT_FASTA, "fasta"))
if not nt_records:
    die("No sequences read from input FASTA.")

valid_records = []
removed_records = []

for rec in nt_records:
    seq_len = len(rec.seq)
    if seq_len % 3 != 0:
        removed_records.append((rec.id, "length not divisible by 3"))
        continue
    protein = rec.seq.translate(table=GENETIC_CODE, to_stop=False)
    if "*" in protein[:-1]:
        removed_records.append((rec.id, "internal stop codon"))
        continue
    valid_records.append(rec)

if not valid_records:
    die("No valid sequences left after filtering.")

# Write removed sequence IDs to file
with open(REMOVED_SEQ_FILE, "w") as f:
    for seq_id, reason in removed_records:
        f.write(f"{seq_id}\t{reason}\n")

print(f"Removed {len(removed_records)} problematic sequences. See '{REMOVED_SEQ_FILE}'")
print(f"{len(valid_records)} sequences remain and will be used for analysis.")

# =======================
# STEP 1: Translate remaining nucleotide sequences to protein
# =======================
print("Step 1: Translating nucleotide sequences to protein...")

prot_records = []
for rec in valid_records:
    protein = rec.seq.translate(table=GENETIC_CODE, to_stop=False)
    rec_p = rec[:]  # copy
    rec_p.seq = protein
    prot_records.append(rec_p)

# =======================
# STEP 2: Align proteins with MAFFT
# =======================
print("Step 2: Aligning proteins with MAFFT...")

with tempfile.NamedTemporaryFile(delete=False, mode="w", suffix=".fasta") as prot_fh:
    prot_fasta = prot_fh.name
    SeqIO.write(prot_records, prot_fasta, "fasta")

aligned_prot_fasta = prot_fasta + ".aln"

try:
    with open(aligned_prot_fasta, "w") as out:
        subprocess.run(
            ["mafft", "--auto", prot_fasta],
            stdout=out,
            stderr=subprocess.PIPE,
            check=True
        )
except subprocess.CalledProcessError:
    die("MAFFT failed — check installation")

# =======================
# STEP 3: Back-translate protein alignment to codons
# =======================
print("Step 3: Back-translating protein alignment to codons...")

nt_dict = {rec.id: rec.seq for rec in valid_records}
codon_records = []

for prot_rec in SeqIO.parse(aligned_prot_fasta, "fasta"):
    nt_seq = nt_dict.get(prot_rec.id)
    if nt_seq is None:
        die(f"Protein ID not found in nucleotide sequences: {prot_rec.id}")

    codon_seq = []
    nt_pos = 0

    for aa in prot_rec.seq:
        if aa == "-":
            codon_seq.append("---")
        else:
            codon = nt_seq[nt_pos:nt_pos+3]
            if len(codon) != 3:
                die(f"{prot_rec.id}: codon extraction error")
            codon_seq.append(str(codon))
            nt_pos += 3

    codon_str = "".join(codon_seq)
    codon_rec = prot_rec[:]
    codon_rec.seq = Seq(codon_str)
    codon_records.append(codon_rec)

# =======================
# STEP 4: Write codon alignment
# =======================
print("Step 4: Writing codon alignment...")

SeqIO.write(codon_records, OUTPUT_CODON_ALIGNMENT, "fasta")

# Cleanup temporary files
os.remove(prot_fasta)
os.remove(aligned_prot_fasta)

print("\nSUCCESS!")
print(f"Codon alignment written to: {OUTPUT_CODON_ALIGNMENT}")
print(f"Removed sequences logged in: {REMOVED_SEQ_FILE}")
