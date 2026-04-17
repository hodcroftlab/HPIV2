from Bio import SeqIO
from Bio import Phylo

ALIGNMENT  = "results/hyphy/gene_codon_alignment.fasta"
TREE_IN    = "hemagglutinin-neuraminidase/results/tree.nwk"
TREE_OUT   = "results/hyphy/HN_tree_pruned.nwk"
ALIGN_OUT = "results/hyphy/gene_codon_alignment.pruned.fasta"

# Read alignment IDs
keep_ids = {rec.id for rec in SeqIO.parse(ALIGNMENT, "fasta")}

# Read tree
tree = Phylo.read(TREE_IN, "newick")

# Identify tips to remove
tips_to_prune = []
for tip in tree.get_terminals():
    if tip.name not in keep_ids:
        tips_to_prune.append(tip)

# Prune tips
for tip in tips_to_prune:
    tree.prune(tip)

# Write pruned tree
Phylo.write(tree, TREE_OUT, "newick")

# Filter alignment
tree = Phylo.read(TREE_OUT, "newick")
tree_ids = {t.name for t in tree.get_terminals()}
kept = []
for rec in SeqIO.parse(ALIGNMENT, "fasta"):
    if rec.id in tree_ids:
        kept.append(rec)

SeqIO.write(kept, ALIGN_OUT, "fasta")

print(f"Original tips: {len(tree.get_terminals()) + len(tips_to_prune)}")
print(f"Pruned tips:   {len(tree.get_terminals())}")
print(f"Output tree written to: {TREE_OUT}")
print(f"Sequences kept: {len(kept)}")