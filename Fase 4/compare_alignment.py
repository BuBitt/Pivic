from Bio import AlignIO
from termcolor import colored

# Caminho do arquivo de alinhamento
aln_file = 'aligned_drd4_aa.aln'

# Classes de aminoácidos
AA_CLASSES = {
    'A': 'apolar', 'V': 'apolar', 'L': 'apolar', 'I': 'apolar', 'M': 'apolar', 'F': 'apolar', 'W': 'apolar', 'P': 'apolar', 'G': 'apolar',
    'S': 'polar', 'T': 'polar', 'C': 'polar', 'N': 'polar', 'Q': 'polar', 'Y': 'polar',
    'D': 'acid', 'E': 'acid',
    'K': 'basic', 'R': 'basic', 'H': 'basic',
    '-': 'gap', 'X': 'other', 'B': 'other', 'Z': 'other', 'J': 'other', 'U': 'other', 'O': 'other'
}
CLASS_COLORS = {
    'apolar': 'green',
    'polar': 'blue',
    'acid': 'red',
    'basic': 'magenta',
    'gap': None,
    'other': 'grey'
}
BLOCK_SIZE = 30
COL_WIDTH = 4  # largura fixa para cada coluna

# Opção para ocultar colunas só com gaps
HIDE_GAP_COLUMNS = True

def color_aa(aa):
    aa_class = AA_CLASSES.get(aa, 'other')
    color = CLASS_COLORS.get(aa_class, 'grey')
    if color:
        return colored(f'{aa:^{COL_WIDTH}}', color, attrs=['bold'])
    return f'{aa:^{COL_WIDTH}}'

def print_alignment(file_path):
    alignment = AlignIO.read(file_path, 'fasta')
    seqs = [str(rec.seq) for rec in alignment]
    names = [rec.id for rec in alignment]
    aln_len = alignment.get_alignment_length()
    print('Legenda: verde=apolar, azul=polar, vermelho=ácido, magenta=básico, cinza=outros/gap')
    # Determinar colunas a mostrar
    columns_to_show = []
    for pos in range(aln_len):
        # Ignorar referência (primeira sequência) na verificação de gaps
        column = [seq[pos] for seq in seqs[1:]] if HIDE_GAP_COLUMNS else [seq[pos] for seq in seqs]
        if HIDE_GAP_COLUMNS:
            if all(aa == '-' for aa in column):
                continue
        columns_to_show.append(pos)
    # Renderizar em blocos
    for block_start in range(0, len(columns_to_show), BLOCK_SIZE):
        block_end = min(block_start + BLOCK_SIZE, len(columns_to_show))
        block_cols = columns_to_show[block_start:block_end]
        # Cabeçalho de posições (vertical)
        print(' ' * 20, end='')
        for pos in block_cols:
            num = str(pos+1)
            print(f'{num:^{COL_WIDTH}}', end='')
        print()
        # Sequências em linha única por bloco
        for idx, seq in enumerate(seqs):
            print(f'{names[idx]: <20}', end='')
            for pos in block_cols:
                print(color_aa(seq[pos]), end='')
            print()
        print()

if __name__ == '__main__':
    print_alignment(aln_file)
