from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import pandas as pd
from pathlib import Path

input_folder = Path("sequences/individual_proteins")

results = []

for file in input_folder.glob("*.fasta"):

    record = SeqIO.read(file, "fasta")
    sequence = str(record.seq)

    analysis = ProteinAnalysis(sequence)

    results.append({
        "Protein": record.description,
        "Length": len(sequence),
        "Molecular_Weight": round(
            analysis.molecular_weight(), 2
        ),
        "Isoelectric_Point": round(
            analysis.isoelectric_point(), 2
        ),
        "Instability_Index": round(
            analysis.instability_index(), 2
        ),
        "GRAVY": round(
            analysis.gravy(), 3
        ),
        "Aromaticity": round(
            analysis.aromaticity(), 3
        )
    })

df = pd.DataFrame(results)

df.to_csv(
    "sequences/properties.csv",
    index=False
)

print(df)
print("\nProperties analysis completed!")
print("Output: sequences/properties.csv")
