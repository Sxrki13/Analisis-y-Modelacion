import random
import blosum
import copy
import time
import matplotlib.pyplot as plt

blosum62 = blosum.BLOSUM(62)
NFE = 0
start_time = time.time()

#──────────────────────────────────────────────────────────────────────────────────────────
#          Inicio
#──────────────────────────────────────────────────────────────────────────────────────────

def get_sequences():
    seq1 = "MGSSHHHHHHSSGLVPRGSHMASMTGGQQMGRDLYDDDDKDRWGKLVVLGAVTQGQKLVVLGAGGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGGGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQV"
    seq2 = "MKTLLVAAAVVAGGQGQAEKLVKQLEQKAKELQKQLEQKAKELQKQLEQKAKELQKQLEQKAKELQKQLEQKAGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETCLLDILDTAGQEEYSAMRDQKELQKQLGQKAKEL"
    seq3 = "MAVTQGQKLVVLGAGGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETCLLDILDTAGQEEYSAMRDQYMRTGEGFAVVAGGQGQAEKLVKQLEQKAKELQKQLEQKAKELQKQLEQKAKELQKQLEQKAKELQKQLEQKALCVFAIN"
    return [list(seq1), list(seq2), list(seq3)]

def crear_individuo():
    return get_sequences()

def crear_poblacion_inicial(n=10):
    individuo_base = crear_individuo()
    poblacion = [ [row[:] for row in individuo_base] for _ in range(n) ]
    return poblacion

#──────────────────────────────────────────────────────────────────────────────────────────
#          Algoritmo original
#──────────────────────────────────────────────────────────────────────────────────────────

def mutar_poblacion_v2(poblacion, num_gaps=1):
    poblacion_mutada = []
    for individuo in poblacion:
        nuevo_individuo = []
        for fila in individuo:
            fila_mutada = fila[:]
            posiciones = set()
            for _ in range(num_gaps):
                pos = random.randint(0, len(fila_mutada))
                while pos in posiciones:
                    pos = random.randint(0, len(fila_mutada))
                posiciones.add(pos)
                fila_mutada.insert(pos, '-')
            nuevo_individuo.append(fila_mutada)
        poblacion_mutada.append(nuevo_individuo)
    return poblacion_mutada

def igualar_longitud_secuencias(individuo, gap='-'):
    max_len = max(len(fila) for fila in individuo)
    individuo_igualado = [fila + [gap]*(max_len - len(fila)) for fila in individuo]
    return individuo_igualado

def evaluar_individuo_blosum62(individuo):
    global NFE
    NFE += 1
    score = 0
    n_seqs = len(individuo)
    seq_len = len(individuo[0])
    for col in range(seq_len):
        for i in range(n_seqs):
            for j in range(i+1, n_seqs):
                a = individuo[i][col]
                b = individuo[j][col]
                if a == '-' or b == '-':
                    score -= 4
                else:
                    score += blosum62[a][b]       
    return score

def eliminar_peores(poblacion, scores, porcentaje=0.5):
    idx_ordenados = sorted(range(len(scores)), key=lambda i: scores[i], reverse=True)
    n_seleccionados = int(len(poblacion) * porcentaje)
    ind_seleccionados = [poblacion[i] for i in idx_ordenados[:n_seleccionados]]
    scores_seleccionados = [scores[i] for i in idx_ordenados[:n_seleccionados]]
    return ind_seleccionados, scores_seleccionados

def cruzar_individuos_doble_punto(ind1, ind2):
    hijo1 = []
    hijo2 = []
    for seq1, seq2 in zip(ind1, ind2):
        aa_indices = [i for i, a in enumerate(seq1) if a != '-']
        if len(aa_indices) < 6:
            hijo1.append(seq1[:])
            hijo2.append(seq2[:])
            continue
        intentos = 0
        while True:
            p1, p2 = sorted(random.sample(aa_indices, 2))
            if p2 - p1 >= 5 or intentos > 10:
                break
            intentos += 1

        def cruza(seqA, seqB):
            aaA = [a for a in seqA if a != '-']
            aaB = [a for a in seqB if a != '-']
            nueva = aaA[:p1] + aaB[p1:p2] + aaA[p2:]
            resultado = []
            idx = 0
            for a in seqA:
                if a == '-':
                    resultado.append('-')
                else:
                    resultado.append(nueva[idx])
                    idx += 1
            return resultado
        nueva_seq1 = cruza(seq1, seq2)
        nueva_seq2 = cruza(seq2, seq1)
        hijo1.append(nueva_seq1)
        hijo2.append(nueva_seq2)
    hijo1 = mutar_individuo(hijo1, 1, 0.8)
    hijo2 = mutar_individuo(hijo2, 1, 0.8)
    return hijo1, hijo2


def mutar_individuo(individuo, n_gaps, p):
    nuevo_individuo = []
    for secuencia in individuo:
        sec = secuencia[:]
        if random.random() < p:
            posiciones = set()
            for _ in range(n_gaps):
                pos = random.randint(0, len(sec))
                while pos in posiciones:
                    pos = random.randint(0, len(sec))
                posiciones.add(pos)
                sec.insert(pos, '-')
        nuevo_individuo.append(sec)
    return nuevo_individuo

def cruzar_poblacion_doble_punto(poblacion):
    nueva_poblacion = []
    n = len(poblacion)
    indices = list(range(n))
    random.shuffle(indices)
    parejas = [(indices[i], indices[i+1]) for i in range(0, n-1, 2)]
    if n % 2 == 1:
        parejas.append((indices[-1], indices[0]))
    for idx1, idx2 in parejas:
        padre1 = poblacion[idx1]
        padre2 = poblacion[idx2]
        hijo1, hijo2 = cruzar_individuos_doble_punto(padre1, padre2)
        nueva_poblacion.append(copy.deepcopy(padre1))
        nueva_poblacion.append(copy.deepcopy(padre2))
        nueva_poblacion.append(hijo1)
        nueva_poblacion.append(hijo2)
    return nueva_poblacion[:2*n]

def validar_poblacion_sin_gaps(poblacion, originales):
    for individuo in poblacion:
        for seq, seq_orig in zip(individuo, originales):
            seq_sin_gaps = [a for a in seq if a != '-']
            seq_orig_sin_gaps = [a for a in seq_orig if a != '-']
            if seq_sin_gaps != seq_orig_sin_gaps:
                return False
    return True

def obtener_best(scores, poblacion):
    idx_mejor = scores.index(max(scores))
    fitness_best = scores[idx_mejor]
    best = copy.deepcopy(poblacion[idx_mejor])
    return best, fitness_best

#──────────────────────────────────────────────────────────────────────────────────────────
#          Algoritmo Mejorado
#──────────────────────────────────────────────────────────────────────────────────────────

def eliminar_gaps_redundantes(individuo):
    if not individuo or not individuo[0]:
        return individuo
    
    min_cols = min(len(seq) for seq in individuo)
    cols_validas = set (col for col in range(min_cols) if any(individuo[seq][col] != '-' for seq in range(len(individuo))))

    individuo_limpio = [[c for i, c in enumerate(seq) if i < min_cols and i in cols_validas or i >= min_cols] for seq in individuo]

    return individuo_limpio

def mutar_individuo_mejorado(individuo, p_insertar=0.3, p_eliminar=0.5, p_limpiar=0.2, n_gaps=1):
    nuevo_individuo =[]    

    for secuencia in individuo:
        sec = secuencia[:]

        if random.random() < p_insertar:
            posiciones = set()
            for _ in range(n_gaps):
                pos = random.randint(0, len(sec))
                while pos in posiciones:
                    pos = random.randint(0, len(sec))
                posiciones.add(pos)
                sec.insert(pos, '-')

        if random.random() < p_eliminar:
            gap_posicion = [i for i, a in enumerate(sec) if a == '-']
            if gap_posicion:
                for _ in range(min(n_gaps, len(gap_posicion))):
                    gap_posicion = [i for i, a in enumerate(sec) if a == '-']
                    if gap_posicion:
                        pos = random.choice(gap_posicion)
                        sec.pop(pos)

        nuevo_individuo.append(sec)

        if random.random() < p_limpiar:
            nuevo_individuo = eliminar_gaps_redundantes(nuevo_individuo)

    return nuevo_individuo
    
def mutar_poblacion_mejorado(poblacion, p_insertar=0.3, p_eliminar=0.5, p_limpiar=0.2, n_gaps=1):
    return[mutar_individuo_mejorado(ind, p_insertar, p_eliminar, p_limpiar, n_gaps) for ind in poblacion]
            
def cruzar_individuos_cuatro_puntos(ind1, ind2):
    hijo1 = []
    hijo2 = []
    for seq1, seq2 in zip(ind1, ind2):
        aa_indices = [i for i, a in enumerate(seq1) if a != '-']
        if len(aa_indices) < 10:
            hijo1.append(seq1[:])
            hijo2.append(seq2[:])
            continue

        intentos = 0
        while True:
            puntos = sorted(random.sample(range(len(aa_indices)), 4))
            p1, p2, p3, p4 = puntos
            segmentos = (
                p2 - p1 >= 2 and
                p2 - p3 >= 2 and
                p3 - p4 >= 2
            )
            if segmentos or intentos > 20:
                break
            intentos += 1

        def construir_Aminoacidos(seqA, seqB):
            aaA = [a for a in seqA if a != '-']
            aaB = [a for a in seqB if a != '-']
            nueva = (
                aaA[:p1] +
                aaB[p1:p2] + 
                aaA[p2:p3] +
                aaB[p3:p4] +
                aaA[p4:]
            ) 
            return nueva

        def reinsertar_gaps(seqPadre, nueva_aa):
            resultado = []
            idx = 0
            for a in seqPadre:
                if a == '-':
                    resultado.append('-')
                else:
                    resultado.append(nueva_aa[idx])
                    idx += 1
            return resultado

        nueva_aa1 = construir_Aminoacidos(seq1, seq2)
        nueva_aa2 = construir_Aminoacidos(seq2, seq1)
        hijo1.append(reinsertar_gaps(seq1, nueva_aa1))
        hijo2.append(reinsertar_gaps(seq2, nueva_aa2))
    hijo1 = mutar_individuo_mejorado(hijo1)
    hijo2 = mutar_individuo_mejorado(hijo2)
    
    return hijo1, hijo2

def seleccion(poblacion, scores, k=3):
    candidatos = random.sample(range(len(poblacion)), min(k, len(poblacion)))
    ganador = max(candidatos, key=lambda i: scores[i])
    return ganador

def seleccionar_parejas(poblacion, scores, n_elite=2, k=3):
    n = len(poblacion)
    idx = sorted(range(n), key= lambda i: scores[i], reverse=False)
    elite_idx = idx[:n_elite]
    no_elite = [i for i in range(n) if i not in elite_idx]
    padres = []
    n_torneo = n - n_elite
    for _ in range(n_torneo):
        ganador = seleccion(no_elite if len(no_elite) >= k else list(range(n)),
                                   scores, k)
        padres.append(ganador)

    todos_padres = elite_idx + padres
    if len(todos_padres) % 2 == 1:
        todos_padres.append(todos_padres[0])

    random.shuffle(todos_padres)
    parejas = [(todos_padres[i], todos_padres[i+1]) for i in range(0, len(todos_padres) - 1 , 2)]
    return parejas

def cruzar_poblacion_cuatro_puntos(poblacion, scores, n_elite=2, k=3):
    nueva_poblacion = []
    n = len(poblacion)

    parejas = seleccionar_parejas(poblacion, scores, n_elite, k)

    for idx1, idx2 in parejas:
        padre1 = poblacion[idx1]
        padre2 = poblacion[idx2]
        hijo1, hijo2 = cruzar_individuos_cuatro_puntos(padre1, padre2)

        nueva_poblacion.append(copy.deepcopy(padre1))
        nueva_poblacion.append(copy.deepcopy(padre2))
        nueva_poblacion.append(hijo1)
        nueva_poblacion.append(hijo2)

    return nueva_poblacion[:2*n]

def distancia_entre_individuos(ind1, ind2):
    total, diferencia = 0, 0
    for seq1, seq2 in zip(ind1, ind2):
        longitud = min(len(seq1), len(seq2))
        for k in range(longitud):
            total +=1
            if seq1[k] != seq2[k]:
                diferencia +=1
        diferencia += abs(len(seq1) - len(seq2))
        total += abs(len(seq1) - len(seq2))
    return diferencia / total if total > 0 else 0.0

def longitud_penalizada(individuo):
    return max(len(seq) for seq in individuo)

def score_combinado(idx, poblacion, scores, w_fitness=0.6, w_diversidad=0.3, w_longitud=0.1):
    n = len(poblacion)
    min_f, max_f = min(scores), max(scores)
    rango_f = max_f - min_f if max_f != min_f else 1
    fitness_norm = [(s - min_f) / rango_f for s in scores]

    distancia = []
    for i in range(n):
        dist_media = sum(distancia_entre_individuos(poblacion[i], poblacion[j])
        for j in range(n) if j != i) / (n - 1) if n > 1 else 0.0
        distancia.append(dist_media)

    min_d, max_d = min(distancia), max(distancia)
    rango_d = max_d - min_d if max_d != min_d else 1
    dis_norm = [(d - min_d) / rango_d for d  in distancia]

    longitud = [longitud_penalizada(ind) for ind in poblacion]
    min_l, max_l = min(longitud), max(longitud)
    rango_l = max_l - min_l if max_l != min_l else 1
    lon_norm = [(l - min_l) / rango_l for l  in longitud]

    sc = (w_fitness * fitness_norm[idx] + w_diversidad * dis_norm[idx] - w_longitud * lon_norm[idx])
    return sc

def eliminar_peores_mejorado(poblacion, scores, porcentaje, w_fitness=0.6, w_diversidad=0.3, w_longitud=0.1):
    n = len(poblacion)
    scores_combinados = [score_combinado(i, poblacion, scores, w_fitness, w_diversidad, w_longitud) for i in range(n)]
    
    idx_ordenados = sorted(range(len(scores)), key=lambda i: scores[i], reverse=True)
    n_seleccionados = max(2, int(n * porcentaje))
    
    ind_seleccionados = [poblacion[i] for i in idx_ordenados[:n_seleccionados]]
    scores_seleccionados = [scores[i] for i in idx_ordenados[:n_seleccionados]]
    
    return ind_seleccionados, scores_seleccionados

#──────────────────────────────────────────────────────────────────────────────────────────
#          Comparacion
#──────────────────────────────────────────────────────────────────────────────────────────

def Algoritmo_Original():
    veryBest = None
    fitnessVeryBest = None
    poblacion = crear_poblacion_inicial(15)
    poblacion = mutar_poblacion_v2(poblacion, num_gaps=1)
    poblacion = [igualar_longitud_secuencias(ind) for ind in poblacion]
    scores = [evaluar_individuo_blosum62(ind) for ind in poblacion]
    poblacion, scores = eliminar_peores(poblacion, scores)
    resultados = []
    for generaciones in range(50):
        poblacion = cruzar_poblacion_doble_punto(poblacion)
        poblacion = [igualar_longitud_secuencias(ind) for ind in poblacion]
        scores = [evaluar_individuo_blosum62(ind) for ind in poblacion]
        poblacion, scores = eliminar_peores(poblacion, scores)
        best, fitness_best = obtener_best(scores, poblacion)
        if veryBest is None or fitness_best>fitnessVeryBest:
            veryBest = best
            fitnessVeryBest = fitness_best
        resultados.append(fitnessVeryBest)
        end_time = time.time()
        transcurrido = end_time - start_time
    print("─────────── Resultados de algoritmo original ───────────")
    print(f"[Gen {generaciones}] Fitness: {fitnessVeryBest}, NFE: {NFE}, time: {transcurrido:.2f}")
    print("validacion de integridad: ",validar_poblacion_sin_gaps(poblacion, get_sequences()))
    return resultados

def Algoritmo_Mejorado():
    W_FITNESS = 0.6
    W_DIVERSIDAD = 0.3
    W_LONGITUD = 0.1
    N_ELITE = 2
    K_TORNEO = 3
    P_INSERTAR = 0.3
    P_ELIMINAR = 0.5
    P_LIMPIAR = 0.2
    veryBest = None
    fitnessVeryBest = None
    resultados = []
    poblacion = crear_poblacion_inicial(15)
    poblacion = mutar_poblacion_mejorado(poblacion, P_INSERTAR, P_ELIMINAR, P_LIMPIAR)
    poblacion = [igualar_longitud_secuencias(ind) for ind in poblacion]
    scores = [evaluar_individuo_blosum62(ind) for ind in poblacion]
    poblacion, scores = eliminar_peores_mejorado(poblacion, scores, 0.5, W_FITNESS, W_DIVERSIDAD, W_LONGITUD)
    for generaciones in range(50):
        poblacion = cruzar_poblacion_cuatro_puntos(poblacion, scores, N_ELITE, K_TORNEO)
        poblacion = mutar_poblacion_mejorado(poblacion, P_INSERTAR, P_ELIMINAR, P_LIMPIAR)
        poblacion = [igualar_longitud_secuencias(ind) for ind in poblacion]
        scores = [evaluar_individuo_blosum62(ind) for ind in poblacion]
        poblacion, scores = eliminar_peores_mejorado(poblacion, scores, 0.5, W_FITNESS, W_FITNESS, W_LONGITUD)
        best, fitness_best = obtener_best(scores, poblacion)
        if veryBest is None or fitness_best>fitnessVeryBest:
            veryBest = best
            fitnessVeryBest = fitness_best
        transcurrido = time.time() - start_time
        resultados.append(fitnessVeryBest)
    print("─────────── Resultados de algoritmo mejorado ───────────")
    print(f"[Gen {generaciones}] Fitness: {fitnessVeryBest}, NFE: {NFE}, time: {transcurrido:.2f}")
    print("validacion de integridad: ",validar_poblacion_sin_gaps(poblacion, get_sequences()))
    return resultados

plt.plot(Algoritmo_Original(), label="Algoritmo original", color="Blue")
NFE = 0 #Regresar NFE a 0
plt.plot( Algoritmo_Mejorado(), label="Algoritmo mejorado", color="Purple")
plt.xlabel("Generacion")
plt.ylabel("Best Fitness")
plt.legend()
plt.grid() 
plt.show()