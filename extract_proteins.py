from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
import os
import re

input_file = "sequences/dengue2_genome.gb"
output_dir = "sequences/individual_proteins"

os.makedirs(output_dir, exist_ok=True)

record = SeqIO.read(input_file, "genbank")

cds = None

for feature in record.features:
    if feature.type == "CDS" and "polyprotein" in feature.qualifiers.get("product", [""])[0].lower():
        cds = feature
        break

if cds is None:
    print("Polyprotein CDS not found!")
    exit()

protein_seq = cds.qualifiers["translation"][0]

count = 0

for feature in record.features:
    if feature.type != "mat_peptide":
        continue

    product = feature.qualifiers.get("product", ["protein"])[0]

    start = int(feature.location.start)
    end = int(feature.location.end)

    cds_start = int(cds.location.start)

    aa_start = (start - cds_start) // 3
    aa_end = (end - cds_start) // 3

    sequence = protein_seq[aa_start:aa_end]

    if not sequence:
        continue

    name = re.sub(r"[^A-Za-z0-9_]+", "_", product)

    output_file = os.path.join(output_dir, name + ".fasta")

    with open(output_file, "w") as f:
        f.write(f">{product} [Dengue virus 2]\n")
        f.write(str(sequence) + "\n")

    print(product, "Length:", len(sequence))
    count += 1

print("Total proteins extracted:", count)
