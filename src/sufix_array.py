class SuffixArray:
    def __init__(self, sequence):
        self.sequence = sequence + "$"
        self.suffixes = self.build_suffix_array()

    def build_suffix_array(self):
        #suffixes_list = []
        length = len(self.sequence)

        # for i in range(length):
        #     sufijos_list.append((self.sequence[i:], i))

        # sufijos_list.sort()
        positions_sufixes=sorted(range(length), key=lambda i:self.sequence[i:])
        # for sufijo,pos in sufijos_list:
        #     posiciones_sufijos.append(pos)
        
        return positions_sufixes

    def get_array(self): return self.suffixes

    def get_sequence(self): return self.sequence