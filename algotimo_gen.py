import random
import blosum
import copy
import time

blosum62 = blosum.BLOSUM(62)
NFE = 0
start_time = time.time()

def get_sequences():
    seq1 = "MGSSHHHHHHSSGLVPRGSHMASMTGGQQMGRDLYDDDDKDRWGKLVVLGAVTQGQKLVVLGAGGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGGGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQV"
    seq2 = "MKTLLVAAAVVAGGQGQAEKLVKQLEQKAKELQKQLEQKAKELQKQLEQKAKELQKQLEQKAKELQKQLEQKAGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETCLLDILDTAGQEEYSAMRDQKELQKQLGQKAKEL"
    seq3 = "MAVTQGQKLVVLGAGGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETCLLDILDTAGQEEYSAMRDQYMRTGEGFAVVAGGQGQAEKLVKQLEQKAKELQKQLEQKAKELQKQLEQKAKELQKQLEQKAKELQKQLEQKALCVFAIN"
    return [list(seq1), list(seq2), list(seq3)]

def crear_individuo():
    return get_sequences()

def crear_poblacion_inicial(n=10): 
    individuo_base = crear_individuo() #secuencias de 3
    poblacion = [ [row[:] for row in individuo_base] for _ in range(n) ]
    return poblacion
def mutar_individuo(individuo, n_gaps, p):
    """
    Mutar un solo individuo operando sobre BLOQUES de gaps.
    insertar un bloque de gaps.
    Eliminar un bloque de gaps existente.
    Mover un bloque de gaps existente.
    """
    max_block_len = n_gaps
    nuevo_individuo = []

    for secuencia in individuo:
        sec = secuencia[:]

        if random.random() < p: #Si el numero aleatorio es menor p = 0.8 muta sino no
            bloques = encontrar_bloques_gaps(sec) #detecta segmentos de gaps
            tiene_gaps = len(bloques) > 0 #si no es 0, en la secuencia hay gaps.

            operaciones = ['insert'] #Siempre puedes insertar
            if tiene_gaps: #Si hay gaps, ahora las opciones son i,d,m
                operaciones.extend(['delete', 'move'])

            op = random.choice(operaciones) 

            if op == 'insert':
                block_len = random.randint(1, max_block_len) #Inserta un bloque maximo de 3
                pos = random.randint(0, len(sec)) #posicion a insertar. Indice , longitud
                sec[pos:pos] = ['-'] * block_len #inserta en la posicion almacenada en pos

            elif op == 'delete':
                if not tiene_gaps: #en caso que de manera random se acceda a delete aunque no hay gaps, hace un insert
                    block_len = random.randint(1, max_block_len)
                    pos = random.randint(0, len(sec))
                    sec[pos:pos] = ['-'] * block_len
                else:
                    idx = random.randrange(len(bloques)) #elige un indice al azar
                    inicio, longitud = bloques[idx] #la posicion del bloque
                    del sec[inicio:inicio + longitud] #elimina el gap

            elif op == 'move':
                if not tiene_gaps: #igual, hace insert
                    block_len = random.randint(1, max_block_len)
                    pos = random.randint(0, len(sec))
                    sec[pos:pos] = ['-'] * block_len
                else:
                    idx = random.randrange(len(bloques)) #elige un bloque al azar
                    inicio, longitud = bloques[idx] #obtiene posicion

                    del sec[inicio:inicio + longitud] #lo quita de su posicion original

                    nueva_pos = random.randint(0, len(sec)) #elige otra posicion random 
                    sec[nueva_pos:nueva_pos] = ['-'] * longitud #inserta el bloque

        nuevo_individuo.append(sec)

    return nuevo_individuo

def mutar_poblacion_v2(poblacion, num_gaps=1, p=0.8): #Mutacion por bloques de gaps a cada individuo
    poblacion_mutada = []
    for individuo in poblacion:
        poblacion_mutada.append(mutar_individuo(individuo, num_gaps, p))
    return poblacion_mutada

def igualar_longitud_secuencias(individuo, gap='-'): #Las secuencias tengan la misma longitud.
    max_len = max(len(fila) for fila in individuo)
    individuo_igualado = [fila + [gap]*(max_len - len(fila)) for fila in individuo] #Le agrega un gap a la secuencia mas corta
    return individuo_igualado

def evaluar_individuo_blosum62(individuo): #individuo = 3 aminoacidos
    global NFE #Number od Function Evaluations
    NFE += 1 #calcular cuantas veces haz analizado
    score = 0
    n_seqs = len(individuo) #=3
    seq_len = len(individuo[0]) #longitud de la secuencia
    for col in range(seq_len): #Recorre columna por columna
        for i in range(n_seqs): #Recorre las parejas
            for j in range(i+1, n_seqs):
                a = individuo[i][col]
                b = individuo[j][col]
                if a == '-' or b == '-':
                    score -= 4 #si hay un gap quita 4
                else:
                    score += blosum62[a][b] #mismos aminoacidos = 4. Diferentes 0. Con gaps -4
                    
    return score

def eliminar_peores(poblacion, scores, porcentaje=0.5): #Ordena los scores y conserva las mejores
    idx_ordenados = sorted(range(len(scores)), key=lambda i: scores[i], reverse=True) #ordena los indices por el mejor score
    n_seleccionados = int(len(poblacion) * porcentaje) #numero de indices mejores que conservaras. Te quedaras con la mitad por porcentaje = 50%
    
    ind_seleccionados = [poblacion[i] for i in idx_ordenados[:n_seleccionados]] #indice con los mejores
    scores_seleccionados = [scores[i] for i in idx_ordenados[:n_seleccionados]] #scores mejores
    
    return ind_seleccionados, scores_seleccionados

def cruzar_individuos_doble_punto(ind1, ind2):
    hijo1 = []
    hijo2 = []
    for seq1, seq2 in zip(ind1, ind2):
        aa_indices = [i for i, a in enumerate(seq1) if a != '-'] #regresa los indice donde NO hay gaps
        if len(aa_indices) < 6: #si hay menos de 6 no cruza
            hijo1.append(seq1[:])
            hijo2.append(seq2[:])
            continue

        # Asegurar que el segmento tenga al menos 5 aminoácidos
        intentos = 0
        while True:
            p1, p2 = sorted(random.sample(aa_indices, 2)) #De manera random selecciona dos puntos de corte de los indices
            if p2 - p1 >= 5 or intentos > 10: #longitud minima de 5 buscando un maximo de 10 intentos
                break
            intentos += 1

        def cruza(seqA, seqB): #secuencias con gaps
            aaA = [a for a in seqA if a != '-'] #secuencias ingresadas sin gaps
            aaB = [a for a in seqB if a != '-']
            nueva = aaA[:p1] + aaB[p1:p2] + aaA[p2:] # [A hasta p1 + B entre p1 y p2 + A desde p2 hasta adelante]
            resultado = []
            idx = 0
            for a in seqA: #Construye la secuencia alineada
                if a == '-': #si ya hay un gap, lo vonserva
                    resultado.append('-')
                else:
                    resultado.append(nueva[idx]) #Reemplaza por el nuevo
                    idx += 1
            return resultado

        nueva_seq1 = cruza(seq1, seq2) #Nuevas secuencias
        nueva_seq2 = cruza(seq2, seq1)

        hijo1.append(nueva_seq1)
        hijo2.append(nueva_seq2)

    hijo1 = mutar_individuo(hijo1, 1, 0.8) #Mutacion a los hijos
    hijo2 = mutar_individuo(hijo2, 1, 0.8)
    return hijo1, hijo2

def cruzar_poblacion_doble_punto(poblacion):
    """
    Selecciona parejas aleatorias y realiza cruza de doble punto de corte ignorando gaps.
    Duplica el tamaño de la población.
    """
    nueva_poblacion = []
    n = len(poblacion) # numero de la poblacion en total
    indices = list(range(n)) #indice de la poblacion
    random.shuffle(indices) #para que la asignacion sea aleatoria
    parejas = [(indices[i], indices[i+1]) for i in range(0, n-1, 2)] #parejas de 2
    if n % 2 == 1: #la poblacion es impar en total
        parejas.append((indices[-1], indices[0])) #emparejas el ultimo(quedaria suelto en otro caso) y lo emparejas con el primero. Una pareja extra
    for idx1, idx2 in parejas: #recorre las pareja y regresa a los padres
        padre1 = poblacion[idx1]
        padre2 = poblacion[idx2]
        hijo1, hijo2 = cruzar_individuos_doble_punto(padre1, padre2) #cruza padres e hijos

        nueva_poblacion.append(copy.deepcopy(padre1)) #poblacion con los cruces
        nueva_poblacion.append(copy.deepcopy(padre2))
        nueva_poblacion.append(hijo1)
        nueva_poblacion.append(hijo2)
    # Recortar si se excede el doble
    return nueva_poblacion[:2*n]

def validar_poblacion_sin_gaps(poblacion, originales):
    """
    Valida que, al eliminar los gaps de cada secuencia de cada individuo,
    las secuencias resultantes sean idénticas a las originales.
    Devuelve True si todas coinciden, False si alguna no.
    """
    for individuo in poblacion:
        for seq, seq_orig in zip(individuo, originales):
            seq_sin_gaps = [a for a in seq if a != '-']
            seq_orig_sin_gaps = [a for a in seq_orig if a != '-']
            if seq_sin_gaps != seq_orig_sin_gaps:
                return False
    return True

def encontrar_bloques_gaps(secuencia):
    """
    Devuelve una lista de bloques de gaps en la secuencia.
    Cada bloque es una tupla (inicio, longitud).
    """
    bloques = []
    i = 0
    n = len(secuencia)
    while i < n:
        if secuencia[i] == '-':
            inicio = i
            while i < n and secuencia[i] == '-':
                i += 1
            longitud = i - inicio
            bloques.append((inicio, longitud))
        else:
            i += 1
    return bloques

def obtener_best(scores, poblacion):
    idx_mejor = scores.index(max(scores)) #score mas alto
    fitness_best = scores[idx_mejor] #indice del mejor score
    best = copy.deepcopy(poblacion[idx_mejor])
    return best, fitness_best

def aplicar_elitismo(poblacion, scores, elite, elite_score): #elimina al peor
    """
    Asegura que el individuo 'elite' (mejor global) esté presente en la población.
    Si no está, reemplaza al peor individuo por el elite.
    """
    for ind in poblacion: #comprueba que el mejor este en la poblacion
        if ind == elite:
            return poblacion, scores

    idx_peor = scores.index(min(scores)) #indice del peor score
    poblacion[idx_peor] = copy.deepcopy(elite)#reemplaza el peor con el mejor
    scores[idx_peor] = elite_score
    return poblacion, scores


def imprimir_individuo(individuo):
    """
    Imprime un individuo (alineamiento) como secuencias de texto.
    """
    for i, sec in enumerate(individuo, start=1):
        print(f"Seq{i}: {''.join(sec)}")

if __name__ == "__main__":
    veryBest = None #almacena el mejor individuo
    fitnessVeryBest = None #el mejor score del anterior
    poblacion = crear_poblacion_inicial(10)
    poblacion = mutar_poblacion_v2(poblacion, num_gaps=1) #inserta, borra, o mueve gaps
    poblacion = [igualar_longitud_secuencias(ind) for ind in poblacion] #misma longitud de las poblaciones
    scores = [evaluar_individuo_blosum62(ind) for ind in poblacion] #scores
    poblacion, scores = eliminar_peores(poblacion, scores)
    
    num_generaciones = 100 #cuantas veces se repitira

    for gen in range(num_generaciones):
        poblacion = cruzar_poblacion_doble_punto(poblacion) #padres + hijos
        poblacion = [igualar_longitud_secuencias(ind) for ind in poblacion]
        scores = [evaluar_individuo_blosum62(ind) for ind in poblacion]
        poblacion, scores = eliminar_peores(poblacion, scores)

        best, fitness_best = obtener_best(scores, poblacion)

        if veryBest is None or fitness_best > fitnessVeryBest: #actualizar el best
            veryBest = copy.deepcopy(best)
            fitnessVeryBest = fitness_best

        poblacion, scores = aplicar_elitismo(poblacion, scores, veryBest, fitnessVeryBest) #asegura que el best este sino lo aplica

        if gen % 10 == 0:
            print(f"Gen {gen} - mejor fitness: {fitnessVeryBest}")

            end_time = time.time()
    transcurrido = end_time - start_time

    print("\n=== RESULTADOS FINALES ===")
    print("Mejor fitness:", fitnessVeryBest)
    print("NFE:", NFE)
    print("Tiempo total (s):", transcurrido)

    print("\nMejor alineamiento:")
    imprimir_individuo(veryBest)

    print("\nValidación de integridad:", validar_poblacion_sin_gaps(poblacion, get_sequences()))