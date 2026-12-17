from Bio import AlignIO
import pandas as pd

# Read aligned FASTA file
alignment = AlignIO.read(
    "sequences/dengue2_E_aligned.fasta",
    "fasta"
)

num_sequences = len(alignment)
alignment_length = alignment.get_alignment_length()

results = []

for position in range(alignment_length):

    column = alignment[:, position]

    # Ignore gaps
    amino_acids = [
        aa for aa in column if aa != "-"
    ]

    if len(amino_acids) == 0:
        conservation = 0
    else:
        most_common = max(
            set(amino_acids),
            key=amino_acids.count
        )

        conservation = (
            amino_acids.count(most_common)
            / num_sequences
        ) * 100

    results.append({
        "Position": position + 1,
        "Conservation_Percentage": round(
            conservation, 2
        )
    })

df = pd.DataFrame(results)

df.to_csv(
    "sequences/conservation.csv",
    index=False
)

print("Total sequences:", num_sequences)
print("Alignment length:", alignment_length)
print("Conservation analysis completed!")
print(df.head(10))
