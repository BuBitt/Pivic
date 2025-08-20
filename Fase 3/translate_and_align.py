import os
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import subprocess

# Caminhos dos arquivos
input_fasta = 'Fase 2/drd4_sequences.fasta'
output_aa_fasta = 'drd4_aa.fasta'
output_aa_aln = 'aligned_drd4_aa.aln'

# Traduzir sequências do arquivo FASTA para aminoácidos
def translate_fasta_to_aa(input_file, output_file):
    aa_records = []
    print(f'Traduzindo sequências de {input_file} para aminoácidos...')
    for i, record in enumerate(SeqIO.parse(input_file, 'fasta'), 1):
        seq_str = str(record.seq)
        remainder = len(seq_str) % 3
        if remainder != 0:
            seq_str += 'N' * (3 - remainder)
        aa_seq = Seq(seq_str).translate(to_stop=False)
        aa_record = SeqRecord(aa_seq, id=record.id, description='translated')
        aa_records.append(aa_record)
        print(f'  [{i}] {record.id}: {len(record.seq)} nt -> {len(aa_seq)} aa')
    SeqIO.write(aa_records, output_file, 'fasta')
    print(f'Sequências traduzidas salvas em {output_file}')

# Alinhar sequências de aminoácidos usando MAFFT
def align_with_mafft(input_file, output_file):
    print(f'Alinhando proteínas com MAFFT: {input_file} -> {output_file}')
    cmd = [
        'mafft', '--auto', input_file
    ]
    with open(output_file, 'w') as out_f:
        subprocess.run(cmd, stdout=out_f, check=True)
    print(f'Alinhamento salvo em {output_file}')

if __name__ == '__main__':
    translate_fasta_to_aa(input_fasta, output_aa_fasta)
    align_with_mafft(output_aa_fasta, output_aa_aln)
    print('Processo concluído.')
