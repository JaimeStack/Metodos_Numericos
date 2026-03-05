import matplotlib.pyplot as plt
import numpy as np


def f(t):
    return np.sqrt(1 + t**2)

x = np.arange(0, 2, 0.01)
y = f(x)


# Lee el archivo de texto
with open('OUT/Problema2_euler.txt', 'r') as file:
    # Lee las dimensiones de la matriz
    n, _ = map(int, file.readline().split())

    # Lee los datos de la matriz
    data_e = [list(map(float, line.split())) for line in file]

# Extrae las columnas de la matriz
x_e = [row[0] for row in data_e]
y_e = [row[1] for row in data_e]

# Lee el archivo de texto
with open('OUT/Problema2_Heun.txt', 'r') as file:
    # Lee las dimensiones de la matriz
    n, _ = map(int, file.readline().split())

    # Lee los datos de la matriz
    data_h = [list(map(float, line.split())) for line in file]

# Extrae las columnas de la matriz
x_h = [row[0] for row in data_h]
y_h = [row[1] for row in data_h]


# Lee el archivo de texto
with open('OUT/Problema2_RK4.txt', 'r') as file:
    # Lee las dimensiones de la matriz
    n, _ = map(int, file.readline().split())

    # Lee los datos de la matriz
    data_R = [list(map(float, line.split())) for line in file]

# Extrae las columnas de la matriz
x_R = [row[0] for row in data_R]
y_R = [row[1] for row in data_R]


# Lee el archivo de texto
with open('OUT/Problema2_Taylor.txt', 'r') as file:
    # Lee las dimensiones de la matriz
    n, _ = map(int, file.readline().split())

    # Lee los datos de la matriz
    data_T = [list(map(float, line.split())) for line in file]

# Extrae las columnas de la matriz
x_T = [row[0] for row in data_T]
y_T = [row[1] for row in data_T]


plt.figure(1)
plt.plot(x, y, color = 'r', label = "función original")
plt.plot(x_e, y_e, color='b', label='Euler h = 0.2')
plt.plot(x_h, y_h, color='c', label='Heun h = 0.2')
plt.plot(x_R, y_R, color='g', label='RK4 h = 0.2')
plt.plot(x_T, y_T, color='m', label='Taylor h = 0.2')
plt.xlabel('x')
plt.ylabel('y')
plt.title('Gráfico de las aproximaciones')
plt.legend()
plt.savefig("OUT/graficas/Problema2.png")
