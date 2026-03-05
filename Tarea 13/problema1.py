import matplotlib.pyplot as plt
import numpy as np


x = np.arange(0, 4, 0.01)
y = np.exp(x)


# Lee el archivo de texto
with open('OUT/Problema1_euler.txt', 'r') as file:
    # Lee las dimensiones de la matriz
    n, _ = map(int, file.readline().split())

    # Lee los datos de la matriz
    data_e = [list(map(float, line.split())) for line in file]

# Extrae las columnas de la matriz
x_e = [row[0] for row in data_e]
y_e = [row[1] for row in data_e]

# Lee el archivo de texto
with open('OUT/Problema1_Heun.txt', 'r') as file:
    # Lee las dimensiones de la matriz
    n, _ = map(int, file.readline().split())

    # Lee los datos de la matriz
    data_h = [list(map(float, line.split())) for line in file]

# Extrae las columnas de la matriz
x_h = [row[0] for row in data_h]
y_h = [row[1] for row in data_h]


# Lee el archivo de texto
with open('OUT/Problema1_RK4.txt', 'r') as file:
    # Lee las dimensiones de la matriz
    n, _ = map(int, file.readline().split())

    # Lee los datos de la matriz
    data_R = [list(map(float, line.split())) for line in file]

# Extrae las columnas de la matriz
x_R = [row[0] for row in data_R]
y_R = [row[1] for row in data_R]


# Lee el archivo de texto
with open('OUT/Problema1_Taylor.txt', 'r') as file:
    # Lee las dimensiones de la matriz
    n, _ = map(int, file.readline().split())

    # Lee los datos de la matriz
    data_T = [list(map(float, line.split())) for line in file]

# Extrae las columnas de la matriz
x_T = [row[0] for row in data_T]
y_T = [row[1] for row in data_T]


plt.figure(1)
plt.plot(x, y, color = 'r', label = "e^x")
plt.plot(x_e, y_e, color='b', label='Euler h = 0.05')
plt.plot(x_h, y_h, color='c', label='Heun h = 0.05')
plt.plot(x_R, y_R, color='g', label='RK4 h = 0.05')
plt.plot(x_T, y_T, color='m', label='Taylor h = 0.05')
plt.xlabel('x')
plt.ylabel('y')
plt.title('Gráfico de las aproximaciones')
plt.legend()
plt.savefig("OUT/graficas/Problema1.png")


plt.figure(2)
plt.plot(x, y, color = 'r', label = "e^x")
plt.plot(x_e, y_e, color='b', label='Euler h = 0.05')
plt.xlabel('x')
plt.ylabel('y')
plt.title('Real vs Euler')
plt.legend()
plt.savefig("OUT/graficas/Problema1_euler.png")

plt.figure(3)
plt.plot(x, y, color = 'r', label = "e^x")
plt.plot(x_h, y_h, color='c', label='Heun h = 0.05')
plt.xlabel('x')
plt.ylabel('y')
plt.title('Real vs Heun')
plt.legend()
plt.savefig("OUT/graficas/Problema1_heun.png")

plt.figure(4)
plt.plot(x, y, color = 'r', label = "e^x")
plt.plot(x_R, y_R, color='g', label='RK4 h = 0.05')
plt.xlabel('x')
plt.ylabel('y')
plt.title('Real vs RK4')
plt.legend()
plt.savefig("OUT/graficas/Problema1_RK4.png")


plt.figure(5)
plt.plot(x, y, color = 'r', label = "e^x")
plt.plot(x_T, y_T, color='m', label='Taylor h = 0.05')
plt.xlabel('x')
plt.ylabel('y')
plt.title('Real vs Taylor')
plt.legend()
plt.savefig("OUT/graficas/Problema1_Taylor.png")