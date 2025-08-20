import csv
from Bio import AlignIO

aln_file = 'aligned_drd4_aa.aln'
csv_file = 'alignment_variants.csv'

alignment = AlignIO.read(aln_file, 'fasta')

with open(csv_file, 'w', newline='') as f:
    writer = csv.writer(f)
    # Cabeçalho: posição 1, 2, ... N
    header = ['ID'] + [f'pos_{i+1}' for i in range(alignment.get_alignment_length())]
    writer.writerow(header)
    # Cada linha: id, aa1, aa2, ...
    for record in alignment:
        row = [record.id] + list(str(record.seq))
        writer.writerow(row)

print(f'Arquivo CSV gerado: {csv_file}')
