#Construye el Índice FM a partir de un objeto arreglo_sufijos

class FMIndex:
    def __init__(self, object_sa):
        
        self.sequence = object_sa.get_sequence()
        self.sa = object_sa.get_array()

        self.bwt = self.create_bwt()

        self.count_table=self.table_creation()
        self.count_matrix = self.matrix_creation()

        self.positions=self.position_table()

    def create_bwt(self):
        bwt = [] #list to save the characters of the BWT
        for pos in self.sa:
            if pos == 0:
                prev_char=(self.sequence[-1])  # last character of the string
            else:
                prev_char=(self.sequence[pos - 1]) 

            bwt.append(prev_char)
        
        cadena_bwt=''.join(bwt)
        #print("BWT :", cadena_bwt)

       
        return cadena_bwt

    def matrix_creation(self):

        alphabet = sorted(set(self.bwt))  #obtiene los caracteres de la secuencia unicos (set) en orden (sort)
       # print("Alfabeto:", alphabet)
        length_bwt = len(self.bwt)
        matrix={}  #aunque no es una matriz como tal, es un diccionario que tiene como claves las bases y como valores las listas de conteos que se van acumulando. Como si fuera la matriz pero invertida

        for base in alphabet: #llena la matriz de 0s en las listas de cada base
            matrix[base]=[0]*(length_bwt+1) #+1 porque voy a empezar con conteo de 0 en cada caracter, es decir que el +1 del caracter aparecera en la siguiente casilla 

        for i in range(length_bwt): #este ciclo ira llenando los conteos por cada caracter de la bwt
            actual_base=self.bwt[i]

            for base in alphabet: #por cada base nueva, toma el conteo anterior y le agrega uno en la siguiente casilla , si no corresponde el caracter, vuelve a copiar el conteo anterior
                matrix[base][i+1]=matrix[base][i]  

            matrix[actual_base][i+1]+=1 #aumenta conteo pero en la siguiente casilla (corrimiento)

        '''
        #prueba 
        print("matriz de conteo:")
        for base, conteo in matrix.items():
            print(f"  {base}: {conteo}")
        '''
        return matrix

    def table_creation(self): #metodo que hace el conteo de cada caracter en la bwt
        alphabet = sorted(set(self.sequence))  #obtiene los caracteres de la secuencia unicos (set) en orden (sort)
        table={}

        for base in alphabet: #por cada base, inicializa el conteo en 0
            table[base]=0

        for caracter in self.bwt: #por cada caracter en la bwt, aumenta el conteo de la base correspondiente
            table[caracter]+=1

        #print("tabla de conteo:", table)
        return table
    def position_table(self): #metodo que crea una tabla con las posiciones inicales y finales de cada caracter en la bwt
        alphabet = sorted(set(self.sequence))  #obtiene los caracteres de la secuencia unicos (set) en orden (sort)
        position_table={}

        actual_position=0
        for base in alphabet:
            last_position=actual_position+self.count_table[base]-1  #pos final =pos inicial+veces-1
            position_table[base]=actual_position, last_position  #almacena la posicion inicial y final de cada base en la bwt
            actual_position+=self.count_table[base]  #busca la siguiente posicion que coincidira con la siguiente base en la bwt

        #print("tabla de posiciones iniciales:", position_table)
        return position_table

    def LF_operation(self, pos, char=None):
        #pos es la posicion en BWT donde aparece el  primer caracter de la columna.

        if char is None:
            char=self.bwt[pos]

        count= self.count_matrix[char][pos]  #toma el conteo de veces del caracter enviado en la posicion pos de la bwt.
        pos_in_column=self.positions[char][0] #busca la posicion inicial del caracter enviado

        times_prev_pos=pos_in_column+count  

        return times_prev_pos

    def read_search(self, read):
       
        last_char=read[-1]
        #print(f"ultimo caracter: {ultimo_caracter}")

        n=self.positions[last_char][0]  #busco la posicion inical del ultimo caarter del read
       
        m=self.positions[last_char][1]  #posicion final del ultimo caracter del read en la bwt

        for i in range(len(read) - 2, -1, -1):  #itera desde el penúltimo carácter (len-2) hasta el primero (-1,-1) hace la iteracion en reversa
            prev_char = read[i]

            #corresponden a las posiciones en la BWT donde se encuentra el caracter previo del read, entre las filas n y m
            #tener en cuenta que mi matriz tiene 0s al inicio para cada caracter, lo cual corre los indices 
            n_new = self.LF_operation(n, prev_char) #n en la matriz es la posicion justo antes por el corrimiento de los 0s
            m_new = self.LF_operation(m + 1, prev_char)-1 #es m+1 por el corrimiento de los ceros y le resto 1 por lo mismo luego.

            if n_new > m_new:
                #print(f" '{caracter_previo}' no se encontro entre las filas [{n}, {m}]")
                return []
            n = n_new
            m = m_new


        #si se encuentra el read, devuelve las posiciones en la referencia
        positions_in_ref = []
        for pos in range(n, m + 1):
            pos_in_ref = self.sa[pos]
            positions_in_ref.append(pos_in_ref)
        if not positions_in_ref: print('NO POSITIONS FOUND FOR the read ')
        return positions_in_ref