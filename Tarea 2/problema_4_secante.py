import math

def funcion(x):             #funcion que vamos a encontrar la raiz
    
    return (1000000*math.exp(x) + (435000/x)*(math.exp(x) - 1)) - 1564000

p_0 = 0.01            #Limite inferior
p_1 = 0.1            #Limite superior
n = 100              #numero máximo de interaciones
tol = 0.0001        #Tolerancia

i = 2

q_0 = funcion(p_0)
q_1 = funcion(p_1)

while(i <= n):

    p = p_1 - q_1*(p_1 - p_0)/(q_1 - q_0)

    if abs(p - p_1) < tol:
        print(f"La raíz se alcanzó en {i} iteraciones, y es: {p}")
        break

    i += 1
    p_0 = p_1
    q_0 = q_1
    p_1 = p
    q_1 = funcion(p)


if i == n + 1:
    print(f"El método falló después de {n} iteraciones, se llegó a la raiz: {p}")