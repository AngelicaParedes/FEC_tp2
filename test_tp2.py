# -*- coding: utf-8 -*-
"""
Script de pruebas test_tp2.py
Verifica la implementación de la clase CampoDeGalois y GFPoly en GF(2) (m=1, P=1).
"""

from fec_algebra import CampoDeGalois, GFPoly

def probar_campo_galois_gf2():
    print("\n Probando Tp2 (Clase de Galois(2) y polinomio primitivo x + 1)")
    
    

    orden_m = 1
    polinomio_primitivo = 1
    #creo la clase con los parametros dados
    campo = CampoDeGalois(orden_m=orden_m, polinomio_primitivo=polinomio_primitivo)
    print(f"Campo de Galois creado correctamente: GF(2^{campo.orden_m})")
    print(f"Cantidad de elementos del campo: {campo.cantidad_elementos}")
    #print(f"Polinomio primitivo (implícito): {bin(campo.polinomio_primitivo)} ({campo.polinomio_primitivo})\n")
    # Nuevo bloque prueba
    term = [f"x^{campo.orden_m}" if campo.orden_m > 1 else "x"]
    term += [("x" if i == 1 else "1") for i in range(campo.orden_m - 1, -1, -1) if (campo.polinomio_primitivo & (1 << i))]
    print(f"Polinomio primitivo (implícito): {' + '.join(term)}\n")
    
    #  Prueba de Suma 
    print("Probando Suma (Compuerta XOR en GF(2)):")
   #assert para cortar el flujo si falla o no da 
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



     ##Documentacion para el inverso multiplicato##   
   #Ajuste para TP2 (m=1): La fórmula general de Fermat para el inverso eleva el elemento a la potencia (2^m - 2). 
   #Para GF(2) (m=1), esto da como exponente 0, lo cual matemáticamente da 1.
    #Aunque funciona para el elemento 1 de casualidad, carece de sentido computacional iterar potencias. 
    #Se asume directamente que en GF(2) el 1 es su propio inverso.


if __name__ == "__main__":
    probar_campo_galois_gf2()
    print("Return 1 ")
