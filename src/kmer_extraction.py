class KmerExtraction:
    def __init__(self, k):
        self.k = k
        #self.kmers=self.generate_kmers_reads

    def generate_kmers_per_read(self,read):
        #Extracts all the kmers k from the read sequence and returns a list of kmer sequence and start position

        kmers = []
        read_length = len(read)

        #If the read is shorter than k, no k-mers can be extracted
        if read_length < self.k:
            return kmers

        #sliding window to extract k-mers
        for i in range(read_length - self.k + 1):
            kmer = read[i : i + self.k]
            kmers.append((kmer, i))

        return kmers

    # def generate_kmers_reads(self, reads_list):
    #     #Generates k-mers for a list of reads and returns a dictionary of the read IDs and their kmers
    #     kmers_by_read = {}

    #     for read_id, read in enumerate(reads_list, start=1):
    #         kmers_by_read[read_id] = self.generate_kmers(read)

    #     return kmers_by_read

    #def get_kmers(self): return self.kmers

    #def get_kmers_per_read(self, read): return self.kmers[read]
