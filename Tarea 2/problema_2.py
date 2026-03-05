import math

def funcion(x):             #funcion que vamos a encontrar la raiz
    
    return math.pow(x, 3) + x - 6


a = 1.55            #Limite inferior
b = 1.75            #Limite superior
n = 15              #numero máximo de interaciones
Tol = 0.00001        #Tolerancia

fa = funcion(a)  

i = 1

while i <= n:
    p = a + (b - a) / 2  #enconramos el punto medio y evaluamos f en p
    fp = funcion(p)

    #si es 0 ya encontramos la raiz 
    #o si ya alcanzamos la tolerancia nos damos por servidos
    if fp == 0 or (b - a) / 2 < Tol:    
        print(f"La raíz se alcanzó en {i} iteraciones, y es: {p}")
        break

    i += 1

    if fa * fp > 0:      #comparación para saber si estamos arriba o abajo de la raiz
        a = p
    else:
        b = p

if i == n + 1:
    print(f"El método falló después de {n} iteraciones, se llegó a la raiz: {p}")

