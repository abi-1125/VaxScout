from Bio import SeqIO

file = "sequences/dengue2_polyprotein.fasta"

record = SeqIO.read(file, "fasta")

print("Protein ID:", record.id)
print("Protein name:", record.description)
print("Sequence length:", len(record.seq))
print("First 20 amino acids:", record.seq[:20])
