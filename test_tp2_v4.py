# -*- coding: utf-8 -*-
"""
Script de pruebas test_tp2_v4.py
Verifica la implementación de la clase CampoDeGalois, Ejercicio 5, Ejercicio 6 y Ejercicio 7 (Caracterización).
"""

import itertools
from fec_algebra import CampoDeGalois, GFPoly

def probar_campo_galois_gf2():
    print("\n Probando Tp2 (Clase de Galois(2) y polinomio primitivo x + 1)")
    
    orden_m = 1
    polinomio_primitivo = 1

    # creo la clase con los parametros dados
    campo = CampoDeGalois(orden_m=orden_m, polinomio_primitivo=polinomio_primitivo)
    print(f"Campo de Galois creado correctamente: GF(2^{campo.orden_m})")
    print(f"Cantidad de elementos del campo: {campo.cantidad_elementos}")

    term = [f"x^{campo.orden_m}" if campo.orden_m > 1 else "x"]
    term += [("x" if i == 1 else "1") for i in range(campo.orden_m - 1, -1, -1) if (campo.polinomio_primitivo & (1 << i))]
    print(f"Polinomio primitivo (implícito): {' + '.join(term)}\n")
    
    # Prueba de Suma 
    print("Probando Suma (Compuerta XOR en GF(2)):")
    assert campo.suma(0, 0) == 0
    assert campo.suma(0, 1) == 1
    assert campo.suma(1, 0) == 1
    assert campo.suma(1, 1) == 0
    print("   0 + 0 = 0")
    print("   0 + 1 = 1")
    print("   1 + 0 = 1")
    print("   1 + 1 = 0")
    print("   -> OK\n")
    
    # Prueba de Producto 
    print("Probando Producto (Compuerta AND en GF(2)):")
    assert campo.producto(0, 0) == 0
    assert campo.producto(0, 1) == 0
    assert campo.producto(1, 0) == 0
    assert campo.producto(1, 1) == 1
    print("   0 * 0 = 0")
    print("   0 * 1 = 0")
    print("   1 * 0 = 0")
    print("   1 * 1 = 1")
    print("   -> OK\n")
    
    # Prueba de Inverso Multiplicativo y División
    print("Probando Inverso Multiplicativo y División:")
    inverso_1 = campo.inverso_multiplicativo(1)
    print(f"   Inverso de 1 = {inverso_1} (Esperado: 1)")


def prueba_ejercicio_5():
    print("\n Probando Ejercicio 5 ")
    campo = CampoDeGalois(orden_m=1, polinomio_primitivo=1)

    # armo B segun los valores hex de la guia
    b_hex = [
        0x98F, 0x4E7, 0x357, 0xBE2, 0xDD1, 0x7CC,
        0x53D, 0x2BE, 0x87B, 0xE74, 0xF1A, 0xEA9
    ]
    # paso fila por fila de la matriz B a binario 
    matriz_B = []
    for val_hex in b_hex:
        fila = []
        for columna in range(12):
            mascara = 1 << (11 - columna)
            bit = 1 if (val_hex & mascara) else 0
            fila.append(bit)
        matriz_B.append(fila)

    # armamos la identidad I12
    matriz_I12 = []
    for i in range(12):
        fila_I = []
        for j in range(12):
            val = 1 if i == j else 0
            fila_I.append(val)
        matriz_I12.append(fila_I)

    # concateno I y B para armar G = [I12 | B]
    matriz_G = []
    for i in range(12):
        fila_G = matriz_I12[i] + matriz_B[i]
        matriz_G.append(fila_G)

    # genero H = [B | I12]
    matriz_H = []
    for i in range(12):
        fila_H = matriz_B[i] + matriz_I12[i]
        matriz_H.append(fila_H)

    # transpongo la matriz H a 24x12 para poder hacer G * H^T = 0
    matriz_HT = []
    for j in range(24):
        columna_HT = []
        for i in range(12):
            columna_HT.append(matriz_H[i][j])
        matriz_HT.append(columna_HT)

    # chequeo que B^2 = I12
    b_cuadrado = campo.producto_matriz_matriz(matriz_B, matriz_B)
    assert b_cuadrado == matriz_I12
    print("   B^2 = I_12 -> OK")

    # chequeo que G * H^T = 0
    g_ht = campo.producto_matriz_matriz(matriz_G, matriz_HT)
    matriz_cero = [[0] * 12 for i in range(12)]
    assert g_ht == matriz_cero
    print("   G * H^T = 0 -> OK")

    # recorro las 4096 palabras posibles y cuento los pesos
    distribucion_pesos = {}
    for m in range(4096):
        mensaje_vector = []
        for i in range(12):
            mascara = 1 << (11 - i)
            bit = 1 if (m & mascara) else 0
            mensaje_vector.append(bit)
            
        palabra_codigo = campo.producto_vector_matriz(mensaje_vector, matriz_G)
        peso = campo.peso_hamming(palabra_codigo)
        distribucion_pesos[peso] = distribucion_pesos.get(peso, 0) + 1

    print("\n   distribucion de pesos obtenida por fuerza bruta:")
    for peso in sorted(distribucion_pesos.keys()):
        print(f"     peso {peso:2d}: {distribucion_pesos[peso]} palabras")

    esperado = {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}
    assert distribucion_pesos == esperado
    print("   -> la distribucion coincide con el ejercicio 2 OK\n")


def codificador_golay(mensaje_vec, matriz_G, campo):
    # multiplico el mensaje de 12 bits por G (12x24) para sacar la palabra de 24 bits
    palabra_codigo = campo.producto_vector_matriz(mensaje_vec, matriz_G)
    return palabra_codigo


def decodificador_golay(recibido_vec, matriz_B, campo):
    # separo los 12 bits de mensaje y los 12 bits de paridad
    r_msg = recibido_vec[:12]
    r_par = recibido_vec[12:]

    # calculo el sindrome primario s = r_msg * B + r_par
    r_msg_b = campo.producto_vector_matriz(r_msg, matriz_B)
    sindrome_s = []
    for i in range(12):
        bit_s = campo.suma(r_msg_b[i], r_par[i])
        sindrome_s.append(bit_s)

    peso_s = campo.peso_hamming(sindrome_s)

    # caso 1: los errores estan solo en la paridad (peso de s <= 3)
    if peso_s <= 3:
        patron_error = [0] * 12 + sindrome_s
        palabra_corregida = []
        for i in range(24):
            palabra_corregida.append(campo.suma(recibido_vec[i], patron_error[i]))
        mensaje_corregido = palabra_corregida[:12]
        return mensaje_corregido, patron_error, True, False

    # caso 2: 1 error en mensaje y hasta 2 en paridad (pruebo s + b_i)
    for i in range(12):
        fila_bi = matriz_B[i]
        s_mas_bi = []
        for j in range(12):
            s_mas_bi.append(campo.suma(sindrome_s[j], fila_bi[j]))
        if campo.peso_hamming(s_mas_bi) <= 2:
            u_i = [0] * 12
            u_i[i] = 1
            patron_error = u_i + s_mas_bi
            palabra_corregida = []
            for k in range(24):
                palabra_corregida.append(campo.suma(recibido_vec[k], patron_error[k]))
            mensaje_corregido = palabra_corregida[:12]
            return mensaje_corregido, patron_error, True, False

    # caso 3: los errores estan solo en el mensaje (calculo q = s * B)
    sindrome_q = campo.producto_vector_matriz(sindrome_s, matriz_B)
    peso_q = campo.peso_hamming(sindrome_q)

    if peso_q <= 3:
        patron_error = sindrome_q + [0] * 12
        palabra_corregida = []
        for k in range(24):
            palabra_corregida.append(campo.suma(recibido_vec[k], patron_error[k]))
        mensaje_corregido = palabra_corregida[:12]
        return mensaje_corregido, patron_error, True, False

    # caso 4: hasta 2 errores en mensaje y 1 en paridad (pruebo q + b_i)
    for i in range(12):
        fila_bi = matriz_B[i]
        q_mas_bi = []
        for j in range(12):
            q_mas_bi.append(campo.suma(sindrome_q[j], fila_bi[j]))
        if campo.peso_hamming(q_mas_bi) <= 2:
            u_i = [0] * 12
            u_i[i] = 1
            patron_error = q_mas_bi + u_i
            palabra_corregida = []
            for k in range(24):
                palabra_corregida.append(campo.suma(recibido_vec[k], patron_error[k]))
            mensaje_corregido = palabra_corregida[:12]
            return mensaje_corregido, patron_error, True, False

    # caso 5: no corregible (mas de 3 errores)
    mensaje_sin_corregir = recibido_vec[:12]
    patron_error_nulo = [0] * 24
    return mensaje_sin_corregir, patron_error_nulo, False, True


def prueba_ejercicio_6():
    print("\n Probando Ejercicio 6 (Codificador y Decodificador de Golay)")
    campo = CampoDeGalois(orden_m=1, polinomio_primitivo=1)

    b_hex = [
        0x98F, 0x4E7, 0x357, 0xBE2, 0xDD1, 0x7CC,
        0x53D, 0x2BE, 0x87B, 0xE74, 0xF1A, 0xEA9
    ]
    matriz_B = []
    for val_hex in b_hex:
        fila = []
        for columna in range(12):
            mascara = 1 << (11 - columna)
            bit = 1 if (val_hex & mascara) else 0
            fila.append(bit)
        matriz_B.append(fila)

    matriz_I12 = []
    for i in range(12):
        fila_I = []
        for j in range(12):
            val = 1 if i == j else 0
            fila_I.append(val)
        matriz_I12.append(fila_I)

    matriz_G = []
    for i in range(12):
        fila_G = matriz_I12[i] + matriz_B[i]
        matriz_G.append(fila_G)

    msg_orig = []
    for i in range(12):
        mascara = 1 << (11 - i)
        bit = 1 if (0xA5C & mascara) else 0
        msg_orig.append(bit)

    cw = codificador_golay(msg_orig, matriz_G, campo)

    cw_c1 = list(cw)
    cw_c1[15] ^= 1
    cw_c1[20] ^= 1
    msg_rec, err, corr, uncorr = decodificador_golay(cw_c1, matriz_B, campo)
    assert msg_rec == msg_orig and corr and not uncorr
    print("   caso 1 (errores en paridad) -> OK")

    cw_c2 = list(cw)
    cw_c2[2] ^= 1
    cw_c2[18] ^= 1
    msg_rec, err, corr, uncorr = decodificador_golay(cw_c2, matriz_B, campo)
    assert msg_rec == msg_orig and corr and not uncorr
    print("   caso 2 (1 error en mensaje, 1 en paridad) -> OK")

    cw_c3 = list(cw)
    cw_c3[0] ^= 1
    cw_c3[5] ^= 1
    msg_rec, err, corr, uncorr = decodificador_golay(cw_c3, matriz_B, campo)
    assert msg_rec == msg_orig and corr and not uncorr
    print("   caso 3 (errores en mensaje) -> OK")

    cw_c4 = list(cw)
    cw_c4[1] ^= 1
    cw_c4[4] ^= 1
    cw_c4[14] ^= 1
    msg_rec, err, corr, uncorr = decodificador_golay(cw_c4, matriz_B, campo)
    assert msg_rec == msg_orig and corr and not uncorr
    print("   caso 4 (2 errores en mensaje, 1 en paridad) -> OK")

    cw_c5 = list(cw)
    cw_c5[0] ^= 1
    cw_c5[1] ^= 1
    cw_c5[2] ^= 1
    cw_c5[3] ^= 1
    msg_rec, err, corr, uncorr = decodificador_golay(cw_c5, matriz_B, campo)
    assert not corr and uncorr
    print("   caso 5 (4 errores -> no corregible) -> OK\n")


def generar_vectores_prueba_rtl(matriz_G, matriz_B, campo):
    # genera archivo de vectores de prueba para verificar RTL en parte C
    mensajes_test = [0xA5C, 0x123, 0xFFF, 0x000, 0x7E5]
    vectores_salida = []

    for m_val in mensajes_test:
        msg_vec = []
        for i in range(12):
            mascara = 1 << (11 - i)
            bit = 1 if (m_val & mascara) else 0
            msg_vec.append(bit)

        cw = codificador_golay(msg_vec, matriz_G, campo)

        # rama caso 1
        cw_c1 = list(cw)
        cw_c1[14] ^= 1
        cw_c1[22] ^= 1
        m1, e1, c1, u1 = decodificador_golay(cw_c1, matriz_B, campo)
        vectores_salida.append((cw_c1, m1, e1, c1, u1, 1))

        # rama caso 2
        cw_c2 = list(cw)
        cw_c2[3] ^= 1
        cw_c2[19] ^= 1
        m2, e2, c2, u2 = decodificador_golay(cw_c2, matriz_B, campo)
        vectores_salida.append((cw_c2, m2, e2, c2, u2, 2))

        # rama caso 3
        cw_c3 = list(cw)
        cw_c3[1] ^= 1
        cw_c3[7] ^= 1
        m3, e3, c3, u3 = decodificador_golay(cw_c3, matriz_B, campo)
        vectores_salida.append((cw_c3, m3, e3, c3, u3, 3))

        # rama caso 4
        cw_c4 = list(cw)
        cw_c4[2] ^= 1
        cw_c4[6] ^= 1
        cw_c4[15] ^= 1
        m4, e4, c4, u4 = decodificador_golay(cw_c4, matriz_B, campo)
        vectores_salida.append((cw_c4, m4, e4, c4, u4, 4))

        # rama caso 5
        cw_c5 = list(cw)
        cw_c5[0] ^= 1
        cw_c5[1] ^= 1
        cw_c5[2] ^= 1
        cw_c5[3] ^= 1
        m5, e5, c5, u5 = decodificador_golay(cw_c5, matriz_B, campo)
        vectores_salida.append((cw_c5, m5, e5, c5, u5, 5))

    nombre_archivo = "vectores_prueba_rtl.txt"
    with open(nombre_archivo, "w") as f:
        
        f.write("# formato: palabra_recibida_24b_hex mensaje_12b_hex patron_error_corregido_24b_hex corregido no_corregible caso\n")
        for rx, msg, err, corr, uncorr, caso in vectores_salida:
            rx_hex = 0
            for b in rx:
                rx_hex = (rx_hex << 1) | b

            msg_hex = 0
            for b in msg:
                msg_hex = (msg_hex << 1) | b

            err_hex = 0
            for b in err:
                err_hex = (err_hex << 1) | b

            linea = f"{rx_hex:06X} {msg_hex:03X} {err_hex:06X} {int(corr)} {int(uncorr)} {caso}\n"
            f.write(linea)

    print(f"   -> generado el archivo '{nombre_archivo}' con {len(vectores_salida)} vectores para RTL OK\n")


def prueba_ejercicio_7():
    print("\n Probando Ejercicio 7 (Caracterizacion del Decodificador)")
    campo = CampoDeGalois(orden_m=1, polinomio_primitivo=1)

    b_hex = [
        0x98F, 0x4E7, 0x357, 0xBE2, 0xDD1, 0x7CC,
        0x53D, 0x2BE, 0x87B, 0xE74, 0xF1A, 0xEA9
    ]
    matriz_B = []
    for val_hex in b_hex:
        fila = []
        for columna in range(12):
            mascara = 1 << (11 - columna)
            bit = 1 if (val_hex & mascara) else 0
            fila.append(bit)
        matriz_B.append(fila)

    matriz_I12 = []
    for i in range(12):
        fila_I = []
        for j in range(12):
            val = 1 if i == j else 0
            fila_I.append(val)
        matriz_I12.append(fila_I)

    matriz_G = []
    for i in range(12):
        fila_G = matriz_I12[i] + matriz_B[i]
        matriz_G.append(fila_G)

    # palabra de referencia (mensaje cero)
    msg_ref = [0] * 12
    cw_ref = codificador_golay(msg_ref, matriz_G, campo)

    total_patrones = {}
    corregidos_exactos = {}
    otra_palabra = {}
    detectados_no_corregibles = {}

    print("   recorriendo la totalidad de patrones de error para pesos 0 a 4...")

    for peso in range(5):
        total_patrones[peso] = 0
        corregidos_exactos[peso] = 0
        otra_palabra[peso] = 0
        detectados_no_corregibles[peso] = 0

        # generamos todas las combinaciones posibles de 'peso' unos en 24 posiciones
        for pos_unos in itertools.combinations(range(24), peso):
            total_patrones[peso] += 1

            patron_e = [0] * 24
            for pos in pos_unos:
                patron_e[pos] = 1

            recibido = []
            for k in range(24):
                recibido.append(campo.suma(cw_ref[k], patron_e[k]))

            msg_rec, err_est, corregido, no_corregible = decodificador_golay(recibido, matriz_B, campo)

            if no_corregible:
                detectados_no_corregibles[peso] += 1
            elif msg_rec == msg_ref:
                corregidos_exactos[peso] += 1
            else:
                otra_palabra[peso] += 1

    print("\n   tabla de caracterizacion obtenida:")
    print("   Peso de e:     0      1      2      3       4")
    print(f"   Patrones:   {total_patrones[0]:5d}  {total_patrones[1]:5d}  {total_patrones[2]:5d}  {total_patrones[3]:5d}  {total_patrones[4]:6d}")
    print(f"   Corregidos: {corregidos_exactos[0]:5d}  {corregidos_exactos[1]:5d}  {corregidos_exactos[2]:5d}  {corregidos_exactos[3]:5d}  {corregidos_exactos[4]:6d}")
    print(f"   Detectados: {detectados_no_corregibles[0]:5d}  {detectados_no_corregibles[1]:5d}  {detectados_no_corregibles[2]:5d}  {detectados_no_corregibles[3]:5d}  {detectados_no_corregibles[4]:6d}")

    assert total_patrones == {0: 1, 1: 24, 2: 276, 3: 2024, 4: 10626}
    assert corregidos_exactos == {0: 1, 1: 24, 2: 276, 3: 2024, 4: 0}
    assert detectados_no_corregibles == {0: 0, 1: 0, 2: 0, 3: 0, 4: 10626}
    print("   -> la caracterizacion coincide 100% con la tabla del ejercicio 7a OK\n")

    # parte b: generar archivo de vectores de prueba para RTL
    generar_vectores_prueba_rtl(matriz_G, matriz_B, campo)


if __name__ == "__main__":
    probar_campo_galois_gf2()
    prueba_ejercicio_5()
    prueba_ejercicio_6()
    prueba_ejercicio_7()
    print("Return 1 ")
