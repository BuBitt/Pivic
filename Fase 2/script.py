import subprocess
import requests
from Bio import Entrez, SeqIO, AlignIO
from subprocess import run
import logging
import sys
import os
import time
from datetime import datetime, timedelta

# Configurar logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

# Configurar email para acesso ao NCBI
Entrez.email = "seu_email@example.com"
# Adicionar API key se disponível para maiores limites de requisição
# Entrez.api_key = "sua_api_key_aqui"  # Descomente e substitua com sua API key

# Controle de taxa de requisições ao NCBI
last_request_time = datetime.now()
REQUEST_DELAY = 0.34  # ~3 requisições por segundo

def safe_entrez_request(func, **kwargs):
    """Wrapper para fazer requisições ao Entrez com controle de taxa e retries."""
    global last_request_time
    max_retries = 3
    retry_delay = 2  # segundos
    
    # Verificar se passou tempo suficiente desde a última requisição
    time_since_last = datetime.now() - last_request_time
    if time_since_last < timedelta(seconds=REQUEST_DELAY):
        sleep_time = REQUEST_DELAY - time_since_last.total_seconds()
        if sleep_time > 0:
            time.sleep(sleep_time)
    
    # Tentar a requisição com retries
    for attempt in range(max_retries):
        try:
            result = func(**kwargs)
            last_request_time = datetime.now()  # Atualizar timestamp
            return result
        except Exception as e:
            if attempt < max_retries - 1:
                logging.warning(f"Falha na requisição ao NCBI: {e}. Tentando novamente em {retry_delay}s...")
                time.sleep(retry_delay)
                retry_delay *= 2  # Backoff exponencial
            else:
                logging.error(f"Falha ao acessar NCBI após {max_retries} tentativas: {e}")
                raise

# Passo 1: Obter a sequência de referência do DRD4 do NCBI nuccore
def fetch_drd4_reference():
    """Recupera a sequência de referência do DRD4 do NCBI nuccore."""
    output_file = "drd4_reference.fasta"
    cache_info = output_file + ".info"
    
    # Verificar se o arquivo existe e não está vazio
    if os.path.exists(output_file) and os.path.getsize(output_file) > 0:
        # Verificar idade do cache (opcional)
        if os.path.exists(cache_info):
            with open(cache_info, 'r') as f:
                cache_date = f.read().strip()
            try:
                cache_timestamp = datetime.fromisoformat(cache_date)
                if (datetime.now() - cache_timestamp).days < 30:  # Cache válido por 30 dias
                    logging.info(f"Usando sequência de referência em cache de {cache_date}")
                    return output_file
                else:
                    logging.info("Cache de referência expirado. Baixando novamente.")
            except ValueError:
                logging.warning("Informação de cache inválida. Baixando novamente.")
        else:
            logging.info(f"O arquivo de referência {output_file} já existe. Pulando o download.")
            return output_file

    logging.info("Iniciando busca da sequência de referência do DRD4 no NCBI nuccore.")
    try:
        # Buscar especificamente a sequência de referência do NCBI
        search_term = "DRD4[Gene] AND RefSeq[Filter] AND Homo sapiens[Organism]"
        with safe_entrez_request(Entrez.esearch, db="nuccore", term=search_term, retmax=1) as handle:
            record = Entrez.read(handle)
        
        if not record["IdList"]:
            # Tentar uma busca menos específica se a primeira falhar
            logging.warning("Nenhuma referência RefSeq encontrada. Tentando busca alternativa.")
            search_term = "DRD4[Gene] AND Homo sapiens[Organism] AND reference"
            with safe_entrez_request(Entrez.esearch, db="nuccore", term=search_term, retmax=1) as handle:
                record = Entrez.read(handle)
        
        if not record["IdList"]:
            logging.error("Nenhuma sequência de referência encontrada.")
            raise RuntimeError("Não foi possível encontrar a sequência de referência do DRD4.")
        
        ref_id = record["IdList"][0]
        logging.info(f"Sequência de referência encontrada com ID: {ref_id}")
        
        # Baixar a sequência de referência
        with safe_entrez_request(Entrez.efetch, db="nuccore", id=ref_id, rettype="fasta", retmode="text") as handle:
            seq_record = SeqIO.read(handle, "fasta")
        
        # Salvar apenas a sequência de referência
        SeqIO.write([seq_record], output_file, "fasta")
        
        # Atualizar informação de cache
        with open(cache_info, 'w') as f:
            f.write(datetime.now().isoformat())
            
        logging.info(f"Sequência de referência salva em {output_file}.")
        return output_file
    
    except Exception as e:
        logging.error(f"Erro ao baixar sequência de referência: {e}")
        if os.path.exists(output_file):
            # Se algo falhar mas já temos um arquivo anterior, use-o
            logging.info("Usando versão anterior da sequência de referência.")
            return output_file
        raise

# Passo 2: Buscar sequências de DNA do DRD4 no NCBI nuccore e incluir sequência de referência
def fetch_drd4_sequences():
    """Busca sequências do DRD4 relacionadas ao TDAH no NCBI e adiciona a sequência de referência."""
    output_file = "drd4_sequences.fasta"
    if os.path.exists(output_file):
        logging.info(f"O arquivo {output_file} já existe. Pulando o download.")
        return output_file

    # Primeiro, obter a sequência de referência
    logging.info("Obtendo sequência de referência para incluir como primeira sequência.")
    try:
        # Busca da sequência de referência do NCBI
        search_term = "DRD4[Gene] AND RefSeq[Filter] AND Homo sapiens[Organism]"
        with safe_entrez_request(Entrez.esearch, db="nuccore", term=search_term, retmax=1) as handle:
            record = Entrez.read(handle)
        
        if not record["IdList"]:
            logging.warning("Nenhuma referência RefSeq encontrada. Tentando busca alternativa.")
            search_term = "DRD4[Gene] AND Homo sapiens[Organism] AND reference"
            with safe_entrez_request(Entrez.esearch, db="nuccore", term=search_term, retmax=1) as handle:
                record = Entrez.read(handle)
        
        if not record["IdList"]:
            logging.error("Nenhuma sequência de referência encontrada.")
            raise RuntimeError("Não foi possível encontrar a sequência de referência do DRD4.")
        
        ref_id = record["IdList"][0]
        logging.info(f"Sequência de referência encontrada com ID: {ref_id}")
        
        # Baixar a sequência de referência
        with safe_entrez_request(Entrez.efetch, db="nuccore", id=ref_id, rettype="fasta", retmode="text") as handle:
            ref_seq_record = SeqIO.read(handle, "fasta")
            # Modificar o ID para identificar claramente como sequência de referência
            ref_seq_record.id = "REF_" + ref_seq_record.id
            ref_seq_record.description = "REFERENCE: " + ref_seq_record.description
    except Exception as e:
        logging.error(f"Erro ao obter sequência de referência: {e}")
        raise
    
    # Agora obter as sequências relacionadas ao TDAH
    logging.info("Iniciando busca de sequências do DRD4 relacionadas ao TDAH no NCBI.")
    try:
        with safe_entrez_request(Entrez.esearch, db="nuccore", term="DRD4[gene] AND ADHD", retmax=100) as handle:
            record = Entrez.read(handle)
        ids = record["IdList"]
        logging.info(f"{len(ids)} sequências relacionadas ao TDAH encontradas.")

        # Criar lista de sequências, começando com a referência
        sequences = [ref_seq_record]
        
        # Adicionar as demais sequências
        for id in ids:
            logging.info(f"Baixando sequência com ID {id}.")
            with safe_entrez_request(Entrez.efetch, db="nuccore", id=id, rettype="fasta", retmode="text") as handle:
                seq_record = SeqIO.read(handle, "fasta")
            sequences.append(seq_record)
            
        # Salvar todas as sequências (referência + relacionadas ao TDAH)
        SeqIO.write(sequences, output_file, "fasta")
        logging.info(f"{len(sequences)} sequências salvas em {output_file} (incluindo referência).")
        return output_file
        
    except Exception as e:
        logging.error(f"Erro ao baixar sequências: {e}")
        raise

# Passo 3: Alinhar sequências com MAFFT
def align_sequences(input_file):
    """Alinha sequências usando MAFFT no modo automático."""
    output_file = "aligned_drd4.aln"  # Alterado para extensão .aln
    
    if os.path.exists(output_file):
        logging.info(f"O arquivo de alinhamento {output_file} já existe. Pulando o alinhamento.")
        return output_file
    
    logging.info(f"Iniciando alinhamento das sequências do arquivo {input_file} com MAFFT (modo auto).")
    try:
        # Verificar se o MAFFT está instalado
        run(["mafft", "--version"], capture_output=True, check=True)
    except (FileNotFoundError, subprocess.CalledProcessError):
        logging.error("MAFFT não encontrado. Certifique-se de que o MAFFT está instalado e no PATH.")
        raise RuntimeError("MAFFT não está instalado ou não pode ser executado.")
    
    try:
        cmd = ["mafft", "--auto", "--thread", "3", "--quiet", input_file]
        logging.info(f"Executando comando: {' '.join(cmd)}")
        with open(output_file, "w") as outfile:
            run(cmd, stdout=outfile, check=True)
    except subprocess.CalledProcessError as e:
        logging.error(f"Erro ao executar MAFFT: {str(e)}")
        if os.path.exists(output_file):
            os.remove(output_file)
        raise RuntimeError(f"Falha na execução do MAFFT: {str(e)}")
    
    if not os.path.exists(output_file) or os.path.getsize(output_file) == 0:
        logging.error("O alinhamento falhou ou gerou um arquivo vazio.")
        raise RuntimeError("Falha no alinhamento - arquivo vazio ou não gerado.")
    
    logging.info(f"Alinhamento concluído. Resultado salvo em {output_file}.")
    return output_file

# Executar o workflow simplificado
if __name__ == "__main__":
    logging.info("Iniciando execução do workflow simplificado.")
    try:
        # Passo 1: Recuperar sequências de DNA (incluindo referência como primeira)
        dna_file = fetch_drd4_sequences()
        logging.info("Sequências recuperadas com sucesso.")
        
        # Passo 2: Alinhar com MAFFT
        aligned_file = align_sequences(dna_file)
        logging.info("Alinhamento concluído com sucesso.")
        
        logging.info(f"Workflow simplificado concluído com sucesso. Alinhamento disponível em {aligned_file}")
    except Exception as e:
        logging.error(f"Erro durante a execução: {e}")