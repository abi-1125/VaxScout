from Bio import AlignIO
from collections import Counter
import pandas as pd

alignment = AlignIO.read(
    "sequences/dengue2_E_aligned.fasta",
    "fasta"
)

threshold = 80
min_length = 8

conserved_positions = []

for i in range(alignment.get_alignment_length()):
    column = alignment[:, i]

    # Ignore gaps
    residues = [aa for aa in column if aa != "-"]

    if not residues:
        continue

    counts = Counter(residues)
    amino_acid, count = counts.most_common(1)[0]

    coverage = len(residues) / len(alignment) * 100
    conservation = count / len(residues) * 100

    if conservation >= threshold and coverage >= threshold:
        conserved_positions.append(
            (i + 1, amino_acid, conservation)
        )

# Find continuous conserved regions
regions = []
current = []

for position in conserved_positions:
    if not current or position[0] == current[-1][0] + 1:
        current.append(position)
    else:
        if len(current) >= min_length:
            regions.append(current)
        current = [position]

if len(current) >= min_length:
    regions.append(current)

# Save results
results = []

for region in regions:
    peptide = "".join(item[1] for item in region)
    avg_conservation = sum(item[2] for item in region) / len(region)

    results.append({
        "Start": region[0][0],
        "End": region[-1][0],
        "Length": len(region),
        "Peptide": peptide,
        "Average_Conservation": round(avg_conservation, 2)
    })

df = pd.DataFrame(results)
df.to_csv("sequences/conserved_regions.csv", index=False)

print(df)
print("Total conserved regions:", len(df))
