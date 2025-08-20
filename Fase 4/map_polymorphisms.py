from Bio import AlignIO
from termcolor import colored
from collections import defaultdict, Counter

# Caminho do arquivo de alinhamento
aln_file = 'aligned_drd4_aa.aln'
ref_id = 'REF_NM_000797.4'

SHOW_ONLY_NONCONSERV = True
HIDE_GAP_VARIANT = True

# Classes de aminoácidos para cor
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

def color_aa_freq(aa, freq):
    aa_class = AA_CLASSES.get(aa, 'other')
    color = CLASS_COLORS.get(aa_class, 'grey')
    if color:
        return colored(f'{aa} {freq:.1f}%', color, attrs=['bold'])
    return f'{aa} {freq:.1f}%'

def suggest_hotspot_threshold(changes_by_pos, n_variants):
    # Distribuição de número de variantes diferentes por posição
    counts = [len([v for v in var_list if v[2] != '-']) for var_list in changes_by_pos.values()]
    if not counts:
        return 2, 'Não há posições variantes suficientes, sugerido threshold mínimo: 2.'
    # Estatísticas
    max_count = max(counts)
    mean_count = sum(counts)/len(counts)
    # Estratégia: sugerir threshold que destaque ~10% das posições mais variáveis
    sorted_counts = sorted(counts, reverse=True)
    top_10pct = sorted_counts[max(1, int(0.1*len(sorted_counts)))-1]
    # Sugerir threshold entre 2 e top_10pct, mas não maior que metade dos variantes
    threshold = min(max(2, top_10pct), max(2, n_variants//2))
    # Explicação
    explanation = f"O threshold sugerido ({threshold}) foi escolhido para destacar aproximadamente as 10% posições mais variáveis, sem exceder metade do número total de variantes ({n_variants}). Estatísticas: máximo de variantes diferentes por posição = {max_count}, média = {mean_count:.2f}."
    return threshold, explanation

# HOTSPOT_THRESHOLD: Este parâmetro define o número mínimo de variantes diferentes da referência em uma posição para que ela seja considerada um hotspot.
# Ou seja, só serão destacados como hotspots as posições onde pelo menos esse número de variantes apresenta uma diferença em relação à referência.
# Isso permite filtrar posições menos relevantes e focar nas regiões do alinhamento com maior variabilidade, facilitando a identificação de possíveis regiões funcionais, alvos de estudo ou marcadores genéticos.
# O valor ideal depende do tamanho do conjunto de variantes e do objetivo da análise (exploratório ou focado).

# Função principal

def map_polymorphisms_all(file_path, ref_id):
    alignment = AlignIO.read(file_path, 'fasta')
    ref_seq = None
    variants = []
    for rec in alignment:
        if rec.id == ref_id:
            ref_seq = str(rec.seq)
        else:
            variants.append((rec.id, str(rec.seq)))
    if ref_seq is None:
        print('Referência não encontrada.')
        return
    aln_len = len(ref_seq)
    n_variants = len(variants)
    # Mapeamento de mudanças por posição
    changes_by_pos = defaultdict(list)
    aa_freq_by_pos = defaultdict(list)
    for var_id, var_seq in variants:
        print(colored(f'--- {var_id} ---', 'cyan', attrs=['bold']))
        print(f"{'Posição':<8} {'Ref':<6} {'Variante':<18} {'Conservado':<12}")
        for i in range(aln_len):
            ref_aa = ref_seq[i]
            var_aa = var_seq[i]
            pos = i+1
            conservado = (ref_aa == var_aa)
            if HIDE_GAP_VARIANT and var_aa == '-':
                continue
            if conservado:
                if not SHOW_ONLY_NONCONSERV:
                    out = colored(f"{pos:<8} {ref_aa:<6} {var_aa:<18} Sim", 'green')
                    print(out)
            else:
                change_str = f"({ref_aa} -> {var_aa})"
                out = colored(f"{pos:<8} {ref_aa:<6} {var_aa:<10} {change_str:<8} Não", 'red', attrs=['bold'])
                print(out)
                changes_by_pos[i].append((var_id, ref_aa, var_aa))
            # Frequência de variantes (exclui gaps)
            if var_aa != '-':
                aa_freq_by_pos[i].append(var_aa)
        print()
    # Sugerir melhor threshold
    threshold, explanation = suggest_hotspot_threshold(changes_by_pos, n_variants)
    
    #
    # Como o melhor HOTSPOT_THRESHOLD foi sugerido:
    # 1. Calcula-se o número de variantes diferentes da referência em cada posição.
    # 2. Ordena-se essas contagens e seleciona-se o valor que destaca aproximadamente as 10% posições mais variáveis.
    # 3. O threshold sugerido nunca excede metade do número total de variantes, evitando que apenas posições extremas sejam consideradas.
    # 4. Estatísticas como máximo e média de variantes por posição são exibidas para transparência.
    # 5. Isso permite identificar hotspots reais sem perder posições relevantes em alinhamentos grandes ou pequenos.
    # Explicação gerada: 
    #
    # Hotspots
    print(colored('Hotspots de mudança:', 'yellow', attrs=['bold', 'underline']))
    for i in sorted(changes_by_pos.keys()):
        var_list = changes_by_pos[i]
        filtered = [(vid, raa, vaa) for (vid, raa, vaa) in var_list if not (HIDE_GAP_VARIANT and vaa == '-')]
        if len(filtered) >= threshold:
            pos = i+1
            print(colored(f'Posição {pos}: {len(filtered)} variantes diferentes da referência', 'yellow', attrs=['bold']))
            var_strs = [f'{vid} ({raa} -> {vaa})' for (vid, raa, vaa) in filtered]
            print('  Variantes:', ', '.join(var_strs))
    # Frequência de aminoácidos variantes por posição
    print(colored('\nFrequência de aminoácidos variantes por posição:', 'blue', attrs=['bold', 'underline']))
    for i in sorted(aa_freq_by_pos.keys()):
        aa_list = aa_freq_by_pos[i]
        if len(aa_list) > 0:
            pos = i+1
            total = len(aa_list)
            freq = Counter(aa_list)
            freq_str = ', '.join([color_aa_freq(aa, 100*count/total) for aa, count in freq.most_common()])
            print(f'Posição {pos}: {freq_str}')
    # Legenda dos nomes dos aminoácidos
    print('\nLegenda das classes de aminoácidos:')
    # Dicionário de nomes completos
    aa_names = {
        'A': 'Alanina', 'V': 'Valina', 'L': 'Leucina', 'I': 'Isoleucina', 'M': 'Metionina', 'F': 'Fenilalanina', 'W': 'Triptofano', 'P': 'Prolina', 'G': 'Glicina',
        'S': 'Serina', 'T': 'Treonina', 'C': 'Cisteína', 'N': 'Asparagina', 'Q': 'Glutamina', 'Y': 'Tirosina',
        'D': 'Ácido Aspártico', 'E': 'Ácido Glutâmico',
        'K': 'Lisina', 'R': 'Arginina', 'H': 'Histidina',
        '-': 'Gap', 'X': 'Desconhecido', 'B': 'Asp ou Asn', 'Z': 'Glu ou Gln', 'J': 'Leu ou Ile', 'U': 'Selenocisteína', 'O': 'Pyrrolysina'
    }
    # Apolares
    apolares = ['A', 'V', 'L', 'I', 'M', 'F', 'W', 'P', 'G']
    print(colored('Apolares:', 'green', attrs=['bold']), end=' ')
    print(' '.join([colored(f'{aa} ({aa_names[aa]})', 'green', attrs=['bold']) for aa in apolares]))
    # Polares
    polares = ['S', 'T', 'C', 'N', 'Q', 'Y']
    print(colored('Polares:', 'blue', attrs=['bold']), end=' ')
    print(' '.join([colored(f'{aa} ({aa_names[aa]})', 'blue', attrs=['bold']) for aa in polares]))
    # Ácidos
    acidos = ['D', 'E']
    print(colored('Ácidos:', 'red', attrs=['bold']), end=' ')
    print(' '.join([colored(f'{aa} ({aa_names[aa]})', 'red', attrs=['bold']) for aa in acidos]))
    # Básicos
    basicos = ['K', 'R', 'H']
    print(colored('Básicos:', 'magenta', attrs=['bold']), end=' ')
    print(' '.join([colored(f'{aa} ({aa_names[aa]})', 'magenta', attrs=['bold']) for aa in basicos]))
    # Outros/gap
    outros = ['-', 'X', 'B', 'Z', 'J', 'U', 'O']
    print(colored('Outros/gap:', 'grey', attrs=['bold']), end=' ')
    print(' '.join([colored(f'{aa} ({aa_names[aa]})', 'grey', attrs=['bold']) for aa in outros]))

if __name__ == '__main__':
    map_polymorphisms_all(aln_file, ref_id)
