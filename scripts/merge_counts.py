import csv
from pathlib import Path

samples = [
    "ERR4553381", "ERR4553382", "ERR4553383",
    "ERR4553389", "ERR4553390", "ERR4553391",
]

counts = {}
for sample in samples:
    folder = "pilot" if sample == "ERR4553390" else "batch"
    path = Path("counts") / folder / f"{sample}.counts.tsv"
    genes = {}

    with path.open() as f:
        for gene, count in csv.reader(f, delimiter="\t"):
            if gene.startswith("__"):
                continue
            if gene in genes or not count.isdecimal():
                raise SystemExit(f"Invalid gene or count in {path}: {gene}")
            genes[gene] = int(count)

    if not genes or (counts and genes.keys() != counts[samples[0]].keys()):
        raise SystemExit(f"Missing or mismatched gene IDs in {path}")
    counts[sample] = genes

output = Path("results/gene_counts.csv")
with output.open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["gene_id", *samples])
    for gene in counts[samples[0]]:
        writer.writerow([gene, *(counts[sample][gene] for sample in samples)])

print(f"Created {output}: {len(counts[samples[0]])} genes × {len(samples)} samples")