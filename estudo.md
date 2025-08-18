ANÁLISE COMPARATIVA DE POLIMORFISMOS NO GENE DRD4 EM CONDIÇÕES NEUROPSIQUIÁTRICAS
[NOME DO AUTOR]

RESUMO

Este estudo analisou polimorfismos no gene DRD4 em sequências de Homo sapiens associadas a TDAH (Transtorno de Déficit de Atenção e Hiperatividade), TEA (Transtorno do Espectro Autista) e variantes de TDAH (ADHD_Variantes), utilizando dados do NCBI. Foram identificados padrões distintos de SNPs (Polimorfismos de Nucleotídeo Único) e VNTRs (Repetições em Tandem de Número Variável), com implicações para a sinalização dopaminérgica e fenótipos comportamentais. As ADHD_Variantes, incluindo sequências LC do DDBJ, destacaram-se por alta densidade de SNPs.

Palavras-chave: DRD4, polimorfismos, TDAH, Autismo, SNPs, VNTRs.

1 INTRODUÇÃO
O gene DRD4 (Receptor de Dopamina D4) codifica um receptor dopaminérgico envolvido na regulação de funções cognitivas como atenção e comportamento impulsivo. Polimorfismos como SNPs e VNTRs no éxon 3 têm sido associados a condições neuropsiquiátricas, incluindo TDAH e TEA. Este estudo comparou esses polimorfismos em sequências do NCBI, destacando ADHD_Variantes (ex.: sequências LC812) como possíveis isoformas ou variantes populacionais.

1.1 O que são SNPs e VNTRs?
Os SNPs são variações de um único nucleotídeo que podem alterar a função ou expressão do DRD4. Os VNTRs, como a repetição de 48 pb no éxon 3 (2R a 11R), modificam a estrutura do receptor, com o alelo 7R associado ao TDAH por reduzir a eficiência dopaminérgica. No TEA, a relação é menos clara, possivelmente ligada a traços comportamentais específicos.

2 METODOLOGIA
Sequências do DRD4 foram obtidas do NCBI via Entrez, filtradas (mínimo de 100 pb, presença de "DRD4") e salvas em FASTA. As ADHD_Variantes (ex.: LC812896.1 a LC812901.1) foram selecionadas por critérios hierárquicos: (1) prefixo LC do DDBJ, (2) divergência estrutural (>2 desvios padrão do comprimento médio), e (3) alta divergência de alinhamento. A referência RefSeq NM_000797.4 (~1386 pb) foi usada para alinhamentos com o MAFFT.

O MAFFT foi configurado conforme as condições:

TDAH: --auto (algoritmo automático), 2 iterações, reordenação de sequências, favorecendo flexibilidade para VNTRs e SNPs.
TEA: G-INS-i (alinhamento global iterativo), 2 iterações, reordenação, otimizado para homologia longa e SNPs.
ADHD_Variantes: L-INS-i (alinhamento local iterativo), 3 iterações, reordenação, ajuste de direção, ideal para alta variabilidade.
SNPs (cobertura mínima de 30-40%) e VNTRs (mínimo de 20-24 pb, tolerância a gaps de 80%) foram detectados, e a densidade de SNPs foi calculada com base nos alinhamentos.

3 RESULTADOS E DISCUSSÃO
Os alinhamentos MAFFT revelaram:

TDAH: 10 SNPs (ex.: 0: G/T, 631: G/C, 632: C/G, 1496: A/C) e 1 VNTR (633-777, 145 pb), densidade de 0,00668 SNPs/pb (~1497 pb). O VNTR sugere o alelo 7R (48 pb x 3).
TEA: 10 SNPs (ex.: 71: G/T, 1191: A/T, 1345-1356 cluster), 0 VNTRs, densidade de 0,00778 SNPs/pb (~1285 pb), focada em substituições.
ADHD_Variantes: 19 SNPs (ex.: 0-17 cluster, 135: G/A), 0 VNTRs, densidade de 0,02599 SNPs/pb (~731 pb), com hotspot inicial.
3.1 Classificação das Densidades de SNPs
Comparada à média genômica (0,0033-0,01 SNPs/pb):

TDAH (0,00668 SNPs/pb): Moderada, com VNTRs complementando uma variabilidade menor em SNPs.
TEA (0,00778 SNPs/pb): Moderada, concentrada em SNPs, sem VNTRs, sugerindo papel secundário do DRD4.
ADHD_Variantes (0,02599 SNPs/pb): Muito alta, refletindo intensa variabilidade em uma região curta.
O MAFFT --auto capturou o VNTR de TDAH com precisão, enquanto L-INS-i destacou a alta densidade de SNPs em ADHD_Variantes. O G-INS-i em TEA confirmou a ausência de VNTRs.

4 CONCLUSÃO
O estudo revelou perfis distintos: TDAH com VNTRs (ex.: 7R), TEA com SNPs moderados, e ADHD_Variantes (sequências LC) com alta densidade de SNPs. Esses padrões sugerem contribuições diferenciadas do DRD4, com as variantes LC indicando subpopulações ou isoformas para estudos funcionais.