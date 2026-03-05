import math

def funcion(x):             #funcion que vamos a encontrar la raiz
    
    return (1000000*math.exp(x) + (435000/x)*(math.exp(x) - 1)) - 1564000

def derivada(x):

    return 1000000*math.exp(x) + 435000*((x - 1)*math.exp(x) + 1)/pow(x, 2)


#punto inicial y número máximo de iteraciones
p_0 = 0.2
i = 1
n = 100
tol = 0.0001

while( i <= n):

    p = p_0 - funcion(p_0)/derivada(p_0)

    if abs(p - p_0) < tol:
        print(f"La raíz se alcanzó en {i} iteraciones, y es: {p}")
        break

    i += 1
    p_0 = p

if i == n + 1:
    print(f"El método falló después de {n} iteraciones, se llegó a la raiz: {p}")