# proyecto
import os
import sys
import time
import tracemalloc
import gzip
from pathlib import Path
#from Bio import SeqIO

from concurrent.futures import ProcessPoolExecutor


from src.sufix_array import SuffixArray #Suffix array class
from src.FM_index import FMIndex  #FM index class
from src.kmer_extraction import KmerExtraction as ke #KMer extraction class
from src.kmer_mapper import KmerMapper #kmer mapper class
#from simulation_scripts.test import test

GLOBAL_MAPPER = None
GLOBAL_REF = None

def init_worker(mapper_obj, ref_seq):
    #initializes each core by sharing the mapper and reference
    global GLOBAL_MAPPER, GLOBAL_REF
    GLOBAL_MAPPER = mapper_obj
    GLOBAL_REF = ref_seq

def map_read_worker(item):
    #function that executes an individual process to map a single read
    read_id = item[0]
    read_seq = item[1]
    qual_str = item[2] if len(item) > 2 else "*"

    results = GLOBAL_MAPPER.read_mapping(read_seq, GLOBAL_REF)
    return read_id, read_seq,qual_str, results

def map_reads_in_parallel(mapper, ref, reads, ref_name, sam_output_path):
    if isinstance(reads, dict):
        items_reads = [(r_id, seq, "*") for r_id, seq in reads.items()]
    elif isinstance(reads, list):
        # Si es una lista de tuplas (id, seq, qual) o (id, seq)
        items_reads = [(r[0], r[1], r[2] if len(r) > 2 else "*") for r in reads]
    else:
        raise ValueError("Formato de lecturas no soportado")
    #Determine the number of threads
    num_workers = max(1, os.cpu_count() - 2)
    print(f"Executing parallel processing with {num_workers} CPU cores...")
    start_mapping = time.perf_counter()

    #Mapear en paralelo
    with ProcessPoolExecutor(
        max_workers=num_workers,
        initializer=init_worker,
        initargs=(mapper, ref)
    ) as executor:
        #chunksize=100 sends groups of 100 reads to each thread
        all_results = list(executor.map(map_read_worker, items_reads, chunksize=100))

    
    mapped_count = 0
    ref_length = len(ref)
    #am_output_path = "data/alignment_results.sam"
    stop_mapping = time.perf_counter()
    mapping_time=stop_mapping-start_mapping

    print(f"Writing alignments to '{sam_output_path}'...")
    with open(sam_output_path, "w") as sam_file:
        # --- Encabezado SAM estándar (Header) ---
        sam_file.write("@HD\tVN:1.6\tSO:unsorted\n")
        sam_file.write(f"@SQ\tSN:{ref_name}\tLN:{ref_length}\n")

        # --- Reads Records ---
        for read_id, read_seq, qual_str, results in all_results:
            # Create the SAM line using the KmerMapper formatter method
            sam_record = mapper.format_sam_record(read_id, read_seq, qual_str, results, ref_name=ref_name)
            sam_file.write(sam_record + "\n")

            if results is not None:
                mapped_count += 1
                # Console output for each read mapping result
                print(f"Read: {read_id:<20} | Pos SAM: {results['pos_ref_start'] + 1:<6} | Penalty: {results['score']:<4} | MAPQ: {results['mapq']:<3} | Strand: {results.get('strand', '+')}")
            else:
                print(f"Read: {read_id:<20} | No valid mapping.")

    print(f"\nMapping finished: {mapped_count}/{len(items_reads)} reads aligned.")
    return mapped_count, mapping_time
        

#1.1.fasta file reading
def read_fasta(fasta_path):
    seq = ""
    ref_name=""
    fasta_path=Path(fasta_path)
    #print(fasta_path)
    #open_func = gzip.open if filepath.suffix == ".gz" else open

    if fasta_path.suffix == ".fasta" or  fasta_path.suffix == ".fna":
        with open(fasta_path, "r",encoding="utf-8" ) as archivo:
            for line in archivo:
                line = line.strip()
                if line.startswith(">"):
                    ref_name = line[1:].strip()  # Extract the reference name without '>'
                elif not line.startswith(">"):
                    seq += line.upper()
                    
    elif fasta_path.suffix == ".gz":
        with gzip.open(fasta_path, 'rt', encoding="utf-8") as archivo:
            for line in archivo:
                line = line.strip()
                if line.startswith(">"):
                    ref_name = line[1:].strip()  # Extract the reference name without '>'
                elif not line.startswith(">"):
                    seq += line.upper()
               
    else:
        print("FASTA: File type not supported")


    #seq=seq+"$"
    return seq, ref_name



#2.1.fastq file reading
def read_fastq(fastq_path):
    fastq_path=Path(fastq_path)
    reads = {}
    if (fastq_path.suffix=='fq.gz' or str(fastq_path).endswith("fq.gz")):
            with gzip.open(fastq_path, "rt",encoding="utf-8") as archivo:
                for line in archivo:
                    header = line
                    line_sec = archivo.readline().strip()
                    line = archivo.readline()
                    line = archivo.readline()
                
                #we only store the sequence of the read
                    reads[header]=line_sec.upper()
            #print(reads)
    elif  (fastq_path.suffix=='.fastq'or str(fastq_path).endswith(".fastq", ".fq")):
            with open(fastq_path, "r", encoding="utf-8") as archivo:
                for line in archivo:
                    header = line
                    if line.endswith("\n"):
                        header = line[:-1]  # Remove the newline character
                    #print('header'+header)
                    line_sec = archivo.readline().strip()
                    #print(line_sec)
                    line = archivo.readline()
                    #print(line)
                    line = archivo.readline()
                    
                    #we only store the sequence of the read
                    reads[header]=line_sec.upper()
                #print(reads)
    else:
            print("FASTQ: File type not supported")
            
    return reads



def main():
    
    args=sys.argv[1:]
    if len(args) <4:
        print("Error: there must be 5 arguments: reference path, reads file path, kmer size and output path")
        print("    Example: python main.py data/COVID.fasta data/reads.fastq 15 data/mapping_results.sam <penalty values if applied, default values are p_m=4, p_o=6, p_e=2>")
        sys.exit()

    ref_path = args[0]
    reads_path = args[1]
    kmer_size=int(args[2])
    sam_output_path=args[3]

    if len(args) < 6:
        p_m=4
        p_o=6
        p_e=2
        print(f"Using default penalty values: p_m={p_m}, p_o={p_o}, p_e={p_e}")
    else:
        p_m=int(args[4])
        p_o=int(args[5])
        p_e=int(args[6])
    


    penalties={'p_m': p_m,'p_o': p_o,'p_e': p_e}

    #Check the existence of files
    if not os.path.isfile(ref_path):
        print(f"Error: Ref file '{ref_path}' does not exist")

    if not os.path.isfile(reads_path):
        print(f"Error: reads file '{reads_path}' does not exist")

    print(f"Files loaded...")
    


    #Time and RAM measurements
    tracemalloc.start()  #RAM consumption
    start_time = time.perf_counter()  #First second
    #print(f"Start time: {start_time}")

    ref,ref_name=read_fasta(ref_path)
    reads=read_fastq(reads_path)

    print(f"Ref file '{ref_path}'")
    print(f"Reads file '{reads_path}'")

    #ref, reads= test() #use a small kmer (ex 5)



    print("\n" + "-" * 45)
    print('Total reads  '+str(len(reads)))
    print("-" * 45)

    kmer_gen = ke(kmer_size)
   
    print(f"Reference suffixes generation...")
    obj_suffixes_arrays=SuffixArray(ref) #object sa (suffixes array) created

    print(f"FM index generation...")
    obj_fm= FMIndex(obj_suffixes_arrays)

    """
        MAPPING
    """
    mapper=KmerMapper(obj_fm,kmer_gen, penalties)

    total_reads = len(reads)
    mapped_count = 0

    print("\n" + "-" * 45)
    print(f"MAPPING results...")
    print("-" * 45)

    mapped_count, mapping_time=map_reads_in_parallel(mapper, ref, reads, ref_name,sam_output_path)


    '''
    #i: read_id
    for i,read in reads.items():
        result = mapper.read_mapping(read, ref)

        if result is not None:
            print(f"Read @{i}:")
            mapped_count += 1
            print(f"Mapping in ref: {result['pos_ref_start']} ...  Penalty: {result['score']}")
            print(f"Aligned read: {result['read_aligned']}")
            print(f"Aligned reference: {result['ref_aligned']}")
            print(f"CIGAR: {result['cigar']}\n")
        else:
            print(f"Read @{i}:: No valid mapping.")
    '''
    

    #TIME AND MEMORY CALCULATION
    end_time = time.perf_counter()  #Last second
    current_mem, peak_mem = tracemalloc.get_traced_memory()  #Bytes
    tracemalloc.stop()

    total_time_sec = end_time - start_time
    peak_mem_mb = peak_mem / (1024 * 1024)  #Bytes to MB
    reads_per_second = (
        total_reads / mapping_time if mapping_time > 0 else 0
    )

    print("\n" + "-" * 45)
    print("      Time and memory consumption")
    print("-" * 45)

    print(f"Total reads: {total_reads}")
    print(f"Mapped reads: {mapped_count}")
    print(f"Total time : {total_time_sec:.4f} sec")
    print(f"Mapping time : {mapping_time:.4f} sec")
    print(f"Maximum RAM : {peak_mem_mb:.2f} MB")
    print(f"Speed: {reads_per_second:.2f} reads/sec")
    print("-" * 45)
    



if __name__ == "__main__":
    main()


#all_kmers=kmer_gen.generate_kmers_reads(reads)


#print generated k-mers
#for read_id, kmers in all_kmers.items():
#    print(f"Read {read_id}:")
#    for kmer, pos in kmers:
#        print(f"  k-mer: {kmer} | Position in read: {pos}")
#


#PRUEBAS
    
# '''
# lectura="ACTG"
# posiciones=obj_fm.buscar_read(lectura)
# print(f"Posiciones encontradas para '{lectura}': {posiciones}")
# '''


# secuencia_ref = "BANANA"
# obj_sa = ArregloSufijos(secuencia_ref)
# obj_fm= IndiceFM(obj_sa)
# #pos_f=obj_fm.operacion_LF(0)  #prueba
# #print(f"Pos en la referencia para el primer caracter de la BWT: {pos_f}")
# lectura="ANA" 
# posiciones=obj_fm.buscar_read(lectura)
# #print(f"Posiciones encontradas para '{lectura}': {posiciones}")


