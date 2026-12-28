import math


class KmerMapper:
    def __init__(self, fm_index, kmer_generator, penalties):
        self.fm_index = fm_index
        self.kmer_generator = kmer_generator
        self.penalties = penalties
        self.max_p=0.25
        self.min_L=700

    def get_dynamic_params(self, read_len: int, margin=None, tolerance=None):
        """
        Calculate dynamically margin and tolerance
        """
        max_P=self.max_p*read_len
        if(self.penalties['p_o']<max_P):
            max_gaps=int(1+(max_P-self.penalties['p_o'])//self.penalties['p_e'])
        else:
            max_gaps=0

        if margin is None:
            margin = max(2, max_gaps * 2)  # Allowing for gaps on both sides of the read
        if tolerance is None:
            tolerance = max(1, max_gaps)  # Allowing for gaps on both sides of the read
        return int(margin), int(tolerance)
    
    def find_seeds(self, read, ref_length, margin=None, tolerance=None):
        #The purpose of this function is to find the posible initial positions in the reference of the 
        #whole read knowing the positions of kmers in read
        candidate_starts = [] #to avoid repeated kmers for the same position
        read_len = len(read)
        margin, tolerance = self.get_dynamic_params(read_len, margin=margin, tolerance=tolerance)

        #generates the kmers of the read. Returns a list of tuples: (kmer sequence, position of that kmer in the read)
        kmers=self.kmer_generator.generate_kmers_per_read(read) 
        
        for kmer_seq, pos_in_read in kmers:
            #search k-mer in FM-Index
            ref_positions = self.fm_index.read_search(kmer_seq)

            for ref_pos in ref_positions: #for each matched kmer, looks if it can be valid
                #calculate estimated start position of the full read in reference
                read_start_pos = ref_pos - pos_in_read

                #verify that the entire read fits within reference bounds
                if read_start_pos >= -margin and (read_start_pos + read_len <= ref_length+margin):
                    pos_evaluation = max(0, read_start_pos)
                    candidate_starts.append(pos_evaluation)
        if not candidate_starts:
            return []
        candidate_starts.sort()
        clustered_starts = []
        for pos in candidate_starts:
            # If the current position is further than the tolerance from the last accepted position,
            # it is considered a different alignment region
            if clustered_starts and pos - clustered_starts[-1][0] < tolerance:
                clustered_starts[-1][1] = pos      # nuevo maximo
                clustered_starts[-1][2] += 1       # un voto mas
            else:
                clustered_starts.append([pos, pos, 1])

        return clustered_starts
    
    def align_affine_gap(self, read, ref_slice):

        #penalties
        p_m=self.penalties['p_m']
        p_o=self.penalties['p_o']
        p_e=self.penalties['p_e']
        
        #number of rows and columns of the matrix
        n = len(read) #rows
        m = len(ref_slice)
        inf = 10**9 #allows the comparison with max()
        #max_penalty=(n*self.tasa_error)*p_m + p_o #maximum penalty allowed for the alignment to be valid
        max_penalty=int((n*self.max_p))
        #M: penalty ending in match/mismatch
        M = []
        #X: penalty ending in gap in reference (insertion in read)
        X = []
        #Y: penalty ending in gap in read (deletion in read)
        Y = []

        for i in range(n + 1):
            M.append([inf] * (m + 1))
            X.append([inf] * (m + 1))
            Y.append([inf] * (m + 1))

       
        #Base case
        #M[0][0] = 0 #Initial state

        #initialize first column and row with the gap - open penalty
        for i in range(1, n + 1):
            X[i][0] = p_o + (i - 1) * p_e

        for j in range(m + 1):
            M[0][j] = 0 #this allows the alignment to start at any position in the reference without penalty
           # Y[0][j] = 0

        #fill DP matrices
        for i in range(1, n + 1): #starts with the rows
            for j in range(1, m + 1): #column by column
                if read[i - 1] == ref_slice[j - 1]: 
                    cost=0 #if both nn are the same
                else: 
                    cost=p_m #if there is a mismatch

                #Gap in reference/ insertion in read
                #chooses the minimum cost between opening a new vertical gap from M+p_o or extending an existing one X(+p_e)
                X[i][j] = min(M[i - 1][j] + p_o, X[i - 1][j] + p_e) 

                #Gap in read/ insertion in reference
                #chooses the minimum cost between opening a new horizontal gap from M+p_o or extending an existing one Y(+p_e)
                Y[i][j] = min(M[i][j - 1] + p_o, Y[i][j - 1] + p_e) 

                #Match/Mismatch
                #chooses the best previous diagonal spot and sums the cost of the actual caracter
                M[i][j] = min(M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1]) + cost 
        #return the best score at the end of the alignment (n = # of rows)
        min_p=min(min(M[n]), min(X[n]), min(Y[n])) #this allows the end of the aligment to be at any position in the reference without penalty
        #print(f"Best penalty: {min_p}")
        if min_p > max_penalty:
            return None  #No valid alignment found within the penalty threshold
        
        #it looks for the position that has that best score to do the backtracing
        for j in range (m+1):
            if M[n][j] == min_p:
                col = j
                state = "M"
                
            if X[n][j] == min_p:
                col = j
                state = "X"
                
            if Y[n][j] == min_p:
                col= j
                state = "Y"
                 

        #BACKTRACING
        ali_read = []
        ali_ref = []   
        CIGAR =[]
        i = n
        j = col
        pos_fin_ref = j

        while i > 0: #read length : it stops when it reaches the first row
            if state == "M":
                if read[i - 1] == ref_slice[j - 1]:
                    cost = 0
                    CIGAR.append("=")
                else:
                    cost =  p_m
                    CIGAR.append("X")
                    
                ali_read.append(read[i - 1])
                ali_ref.append(ref_slice[j - 1])
                

                #Verification of the previous state based on the current cell's value
                if M[i][j] - cost == M[i - 1][j - 1] :
                    state = "M"
                elif M[i][j] - cost == X[i - 1][j - 1]:
                    state = "X"
                elif M[i][j] - cost == Y[i - 1][j - 1]:
                    state = "Y"
                
                i -= 1
                j -= 1

            elif state == "X":
                #gap in reference / insertion in read
                ali_read.append(read[i - 1])
                ali_ref.append("-")
                CIGAR.append("I")
                
                #Verification of whether we are extending an existing gap or opening a new one from M
                if X[i][j] == X[i - 1][j] + p_e:
                    state = "X"
                elif X[i][j] == M[i - 1][j] + p_o:
                    state = "M"
                
                i -= 1

            elif state == "Y":
                #gap in read / deletion in reference
                ali_read.append("-")
                ali_ref.append(ref_slice[j - 1])
                CIGAR.append("D")
                #print(f"Y: i={i}, j={j}, ali_read={ali
                #Verification of whether we are extending an existing gap or opening a new one from M
                if Y[i][j] == Y[i][j - 1] + p_e:
                    state = "Y"
                elif Y[i][j] == M[i][j - 1] + p_o:
                    state = "M"
                
                j -= 1

        #Reverse the aligned sequences to get them in the correct order
        str_ali_read = "".join(reversed(ali_read))
        str_ali_ref = "".join(reversed(ali_ref))
        str_CIGAR = "".join(reversed(CIGAR))
        min_l=min(self.min_L, len(read))
        alignment_len = len(CIGAR)
        if alignment_len < min_l:
            return None
        if (min_p / alignment_len) > self.max_p:
            return None

        str_CIGAR = self.compress_cigar_loop(str_CIGAR)
        pos_inicio_ref = j



        result={
            "score": min_p,
            "read_aligned": str_ali_read,
            "ref_aligned": str_ali_ref,
            "cigar": str_CIGAR,
            "start_in_slice": pos_inicio_ref,
            "end_in_slice": pos_fin_ref,
            "mapq": 0 #it will be calculated later based on the number of valid mappings found for the read
        }

        return result

        #return best_score, col
        
        # mismatches = 0
        # for b1, b2 in zip(seq1, seq2):
        #     if b1 != b2:
        #         mismatches += 1
        # return mismatches

    def compress_cigar_loop(self,raw_cigar):
        if not raw_cigar:
            return ""

        compressed = []
        current_char = raw_cigar[0]
        count = 0

        for char in raw_cigar:
            if char == current_char:
                count += 1
            else:
                compressed.append(f"{count}{current_char}")
                current_char = char
                count = 1

        compressed.append(f"{count}{current_char}")
        return "".join(compressed)

    def valid_read_map(self, read, reference, margin=None, strand='+'):
        """
        Maps a single read against the reference sequence using k-mers.
        Returns a dictionary with the mapping results, including the start position in the reference and the alignment score.
        If no valid mapping is found within the penalty threshold, returns None.
        """
        ref_length = len(reference)
        read_length = len(read)
        margin, _ = self.get_dynamic_params(read_length, margin=margin)
                
        #find candidate positions using FM-Index lookup
        candidate_starts = self.find_seeds(read, ref_length)
        #print('candidatos'+str(candidate_starts)+'\n')

        valid_mappings = []
        for pos_min, pos_max, votes  in candidate_starts:

            slice_start = max(0, pos_min - margin)
            #print("slice_start: " + str(slice_start))
            slice_end = min(ref_length, pos_max + read_length + margin)

            ref_slice = reference[slice_start : slice_end]
            #print("ref_slice: " + ref_slice+"\n")
            #affine gap alignment penalty
            result = self.align_affine_gap(read, ref_slice)

            if result is not None:
                result["pos_ref_start"] = slice_start + result["start_in_slice"]
                result["strand"] = strand
                valid_mappings.append(result)
                

            # ref_slice = reference[start_pos : start_pos + read_length]
            # mismatches = self._count_mismatches(read, ref_slice)
            
            # if mismatches <= self.max_mismatches:
            #     valid_mappings.append((start_pos, mismatches))
        valid_mappings.sort(key=lambda x: x["score"])        
        return valid_mappings

    def read_mapping(self, read, reference):
        #Forward Strand 
        fwd_mappings = self.valid_read_map(read, reference, None, strand='+')
        #Reverse Strand
        reverse_read = self.reverse_complement(read)
        rev_mappings = self.valid_read_map(reverse_read, reference, None, strand='-')

        all_mappings = fwd_mappings + rev_mappings
        if not all_mappings:
            return None
        all_mappings.sort(key=lambda x: x["score"])
        #Uses the half of the read length as the minimum distance to consider two mappings as overlapping
        valid_mappings = self.filter_overlapping_mappings(all_mappings, min_distance=len(read) // 2)

        best_mapping = valid_mappings[0]
        best_mapping['mapq'] = self.calculate_mapq(valid_mappings)
        return best_mapping
    
    def filter_overlapping_mappings(self, valid_mappings, min_distance):
        if not valid_mappings:
            return []
        #Order the mappings by score/penalty (ascending)
        sorted_maps = sorted(valid_mappings, key=lambda x: x["score"])
        filtered_maps = []
        min_distance=max(15, min_distance)  # Minimum distance to consider two mappings as overlapping
        for mapping in sorted_maps:
            pos = mapping["pos_ref_start"]
            strand = mapping["strand"]
            is_duplicate = False

            for accepted in filtered_maps:
                #Checks if the position and the strand correspond to the same event in the alignment
                if accepted["strand"] == strand and abs(accepted["pos_ref_start"] - pos) < min_distance:
                    is_duplicate = True
                    break

            if not is_duplicate:
                filtered_maps.append(mapping)

        return filtered_maps

    def reverse_complement(self, seq):
        """Returns the sequence with the complementary reverse seq"""
        trans = str.maketrans("ATCGN", "TAGCN")
        return seq.translate(trans)[::-1]

    def calculate_mapq(self, valid_mappings):

        if not valid_mappings:
            return 0

        if len(valid_mappings) == 1:
            return 255  #Maximum MAPQ score for unique mapping

        best_score = valid_mappings[0]["score"]
        second_best_score = valid_mappings[1]["score"]

        if best_score == second_best_score:
                    return 0  # Ambiguous mapping

        delta = second_best_score - best_score

        # Calculate MAPQ using the formula: MAPQ = -10 * log10(P)
        # where P is the probability of the read being incorrectly mapped
        if second_best_score > 0:
            mapq = round(255 * (delta / second_best_score))
        else:
            mapq = 255
        return min(255, max(0, mapq))

    def format_sam_record(self, read_id, read_seq, qual_str, mapping_result, ref_name="ref"):
        """Converts the dictionary returned by KmerMapper into a standard SAM line."""
        # 1. Limpieza de encabezados e IDs (elimina espacios, descripciones y prefijos '@' / '>')
        clean_read_id = str(read_id).split()[0].lstrip("@") if read_id else "READ"
        clean_ref_name = str(ref_name).split()[0].lstrip(">") if ref_name else "*"
        qual_sam_input = qual_str if qual_str and qual_str != "" else "*"

        # 2. Caso de lectura NO MAPEADA (FLAG = 4, RNAME = *, POS = 0, CIGAR = *)
        if mapping_result is None or not mapping_result.get("mapped", True):
            flag = 4
            return (
                f"{clean_read_id}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{read_seq}\t{qual_sam_input}"
            )

        # 3. Configuración de FLAG para lectura MAPEADA
        strand = mapping_result.get("strand", "+")
        is_secondary = mapping_result.get("is_secondary", False)

        flag = 0
        if strand == "-":
            flag |= 16  # Bit 0x10 para Reverse Complement
        if is_secondary:
            flag |= 256  # Bit 0x100 para Secondary Alignment

        # 4. Conversión a sistema de coordenadas 1-based (soporta múltiples nombres de clave)
        pos_0based = mapping_result.get(
            "pos_ref_start",
            mapping_result.get("pos", mapping_result.get("start_pos", 0)),
        )
        pos_sam = pos_0based + 1

        # 5. Ajuste de SEQ y QUAL para la hebra reversa (-)
        if strand == "-":
            seq_sam = self.reverse_complement(read_seq)
            qual_sam = qual_sam_input[::-1] if qual_sam_input != "*" else "*"
        else:
            seq_sam = read_seq
            qual_sam = qual_sam_input

        # 6. Extracción de métricas de alineamiento
        cigar = mapping_result.get("cigar", "*")
        mapq = mapping_result.get("mapq", 0)
        score = mapping_result.get(
            "score", mapping_result.get("min_p", mapping_result.get("as_score", 0))
        )

        # 7. Ensamblado de campos delimitados por tabuladores (\t)
        sam_line = (
            f"{clean_read_id}\t{flag}\t{clean_ref_name}\t{pos_sam}\t{mapq}\t{cigar}\t"
            f"*\t0\t0\t{seq_sam}\t{qual_sam}\tAS:i:{score}"
        )
        return sam_line
