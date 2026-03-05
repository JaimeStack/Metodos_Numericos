import matplotlib.pyplot as plt
import numpy as np


# Función para leer datos de un archivo
def leer_datos(nombre_archivo):
    with open(nombre_archivo, 'r') as archivo:
        # Leer las dimensiones de los vectores
        dimensiones = archivo.readline().split()
        filas = int(dimensiones[0])
        columnas = int(dimensiones[1])
        
        # Leer los datos del vector
        datos = [float(archivo.readline().strip()) for _ in range(filas)]
    
    return datos

conejos = leer_datos('IN/problema3a_conejos.txt')
linces = leer_datos('IN/problema3a_linces.txt')
tiempo = leer_datos('IN/problema3a_t.txt')


# Lee el archivo de texto
with open('OUT/Problema3b_euler.txt', 'r') as file:
    # Lee las dimensiones de la matriz
    n, _ = map(int, file.readline().split())

    # Lee los datos de la matriz
    data_e = [list(map(float, line.split())) for line in file]

# Extrae las columnas de la matriz
t_e = [row[0] for row in data_e]
x_e = [row[1] for row in data_e]
y_e = [row[2] for row in data_e]

# Lee el archivo de texto
with open('OUT/Problema3b_Heun.txt', 'r') as file:
    # Lee las dimensiones de la matriz
    n, _ = map(int, file.readline().split())

    # Lee los datos de la matriz
    data_h = [list(map(float, line.split())) for line in file]

# Extrae las columnas de la matriz
t_h = [row[0] for row in data_h]
x_h = [row[1] for row in data_h]
y_h = [row[2] for row in data_h]



# Lee el archivo de texto
with open('OUT/Problema3b_RK4.txt', 'r') as file:
    # Lee las dimensiones de la matriz
    n, _ = map(int, file.readline().split())

    # Lee los datos de la matriz
    data_R = [list(map(float, line.split())) for line in file]

# Extrae las columnas de la matriz
t_R = [row[0] for row in data_R]
x_R = [row[1] for row in data_R]
y_R = [row[2] for row in data_R]


# Lee el archivo de texto
with open('OUT/Problema3b_Taylor.txt', 'r') as file:
    # Lee las dimensiones de la matriz
    n, _ = map(int, file.readline().split())

    # Lee los datos de la matriz
    data_T = [list(map(float, line.split())) for line in file]

# Extrae las columnas de la matriz
t_T = [row[0] for row in data_T]
x_T = [row[1] for row in data_T]
y_T = [row[2] for row in data_T]

plt.figure(1)
plt.scatter(tiempo, conejos, color = 'r', label = 'Datos Conejos')
plt.scatter(tiempo, linces, color='b', label='Datos Linces')
plt.xlabel('tiempo (años)')
plt.ylabel('población')
plt.title('Puntos reales')
plt.legend()
plt.savefig("OUT/graficas/Problema3a.png")


plt.figure(2)
plt.plot(t_e, x_e, color = 'r', label = "Ajuste Conejos")
plt.plot(t_e, y_e, color='b', label='Ajuste Linces')
plt.scatter(tiempo, conejos, color = 'r', label = 'Datos Conejos')
plt.scatter(tiempo, linces, color='b', label='Datos Linces')
plt.xlabel('tiempo (años)')
plt.ylabel('población')
plt.title('Solución con Euler')
plt.legend()
plt.savefig("OUT/graficas/Problema3b_euler.png")

plt.figure(3)
plt.plot(t_h, x_h, color = 'r', label = "Ajuste Conejos")
plt.plot(t_h, y_h, color='b', label='Ajuste Linces')
plt.scatter(tiempo, conejos, color = 'r', label = 'Datos Conejos')
plt.scatter(tiempo, linces, color='b', label='Datos Linces')
plt.xlabel('tiempo (años)')
plt.ylabel('población')
plt.title('Solución con Heun')
plt.legend()
plt.savefig("OUT/graficas/Problema3b_Heun.png")

plt.figure(4)
plt.plot(t_T, x_T, color = 'r', label = "Ajuste Conejos")
plt.plot(t_T, y_T, color='b', label='Ajuste Linces')
plt.scatter(tiempo, conejos, color = 'r', label = 'Datos Conejos')
plt.scatter(tiempo, linces, color='b', label='Datos Linces')
plt.xlabel('tiempo (años)')
plt.ylabel('población')
plt.title('Solución con Taylor')
plt.legend()
plt.savefig("OUT/graficas/Problema3b_Taylor.png")


plt.figure(5)
plt.plot(t_R, x_R, color = 'r', label = "Ajuste Conejos")
plt.plot(t_R, y_R, color='b', label='Ajuste Linces')
plt.scatter(tiempo, conejos, color = 'r', label = 'Datos Conejos')
plt.scatter(tiempo, linces, color='b', label='Datos Linces')
plt.xlabel('tiempo (años)')
plt.ylabel('población')
plt.title('Solución con RK4')
plt.legend()
plt.savefig("OUT/graficas/Problema3b_RK4.png")

'''Problema 3c'''
plt.figure(6)
plt.plot(x_e, y_e, color = 'r')
plt.scatter(conejos, linces, color = 'b')
plt.xlabel('Población conejos')
plt.ylabel('Población linces')
plt.title('Solución con Euler')
plt.savefig("OUT/graficas/Problema3c_euler.png")

plt.figure(7)
plt.plot(x_h, y_h, color = 'r')
plt.scatter(conejos, linces, color = 'b')
plt.xlabel('Población conejos')
plt.ylabel('Población linces')
plt.title('Solución con Heun')
plt.savefig("OUT/graficas/Problema3c_Heun.png")

plt.figure(8)
plt.plot(x_T, y_T, color = 'r')
plt.scatter(conejos, linces, color = 'b')
plt.xlabel('Población conejos')
plt.ylabel('Población linces')
plt.title('Solución con Taylor')
plt.savefig("OUT/graficas/Problema3c_Taylor.png")


plt.figure(9)
plt.plot(x_R, y_R, color = 'r')
plt.scatter(conejos, linces, color = 'b')
plt.xlabel('Población conejos')
plt.ylabel('Población linces')
plt.title('Solución con RK4')
plt.savefig("OUT/graficas/Problema3c_RK4.png")