import math
from prettytable import PrettyTable

#definimos las funciones, donde funcion es la original 
# y funcion_a, funcion_b, etc son las funciones de los incisos
def funcion(x):
    return math.pow(x, 4) + 3*math.pow(x, 2) - 2

def funcion_a(x):
    return math.sqrt((2 - math.pow(x, 4)) / 3)

def funcion_b(x):
    return math.sqrt(math.sqrt(2 - 3*math.pow(x, 2)))

def funcion_c(x):
    return (2 - math.pow(x, 4)) / (3 * x)


def cube(x):
    if x >= 0:
        return x**(1/3)
    elif x < 0:
        return -(abs(x)**(1/3))

def funcion_d(x):
    return cube((2 - 3*math.pow(x, 2)) / x)
    #return math.pow( (2 - 3*math.pow(x, 2)) / x, 1/3)

#creación de la tabla
table = PrettyTable()

#punto inicial y número máximo de iteraciones
p_0 = 1
i = 1
n = 20
tol = 0.0001
index = []

p_a = [0]*20
p_b = [0]*20
p_c = [0]*20
p_d = [0]*20

#agregamos los índices a la tabla
for k in range(1, n+1):
    index.append(k)

table.add_column("i", index)

#punto fijo para función a
while((i <= n)):

    p = funcion_a(p_0)
    p_a[i - 1] = p

    if abs(p - p_0) < tol:
        break

    i += 1
    p_0 = p

table.add_column("función a)", p_a)


#punto fijo para función b, tiene discontinuidad y no llega a 1
'''  
p_0 = 1
i = 1
print('hola')
while((i <= n)):

    p = funcion_b(p_0)
    p_b[i - 1] = p

    if abs(p - p_0) < tol:
        break

    i += 1
    p_0 = p

table.add_column("función b)", p_b)
'''

#punto fijo para función c
p_0 = 1
i = 1
while((i <= 9)):

    p = funcion_c(p_0)
    p_c[i - 1] = p

    if abs(p - p_0) < tol:
        break

    i += 1
    p_0 = p

table.add_column("función c)", p_c)

#punto fijo para función d
p_0 = 1
i = 1
while((i <= n)):

    p = funcion_d(p_0)
    p_d[i - 1] = p

    if abs(p - p_0) < tol:
        break

    i += 1
    p_0 = p

table.add_column("función d)", p_d)

#escribir tabla
with open('tabla_problema3.tx', 'w') as w:
    w.write(str(table))

