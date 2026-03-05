import math
import matplotlib.pyplot as plt

#definimos las funciones, donde funcion es la original 
#y funcion_a, funcion_b, etc son las funciones de los incisos
def funcion(x):
    return math.pow(x, 4) + 3*math.pow(x, 2) - 2

def funcion_a(x):
    return math.sqrt((2 - math.pow(x, 4)) / 3)

def funcion_b(x):
    return pow(2 - 3*pow(x, 2), 0.25)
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


x = -0.80

x_arreglo = []
f_original = []
f_a = []
f_b = []

f_c_1 = []
f_d_1 = []
f_c_2 = []
f_d_2 = []

#ciclo para calcular las gráficas de las funciones
while(x <= 0.8):
    x_arreglo.append(x)
    f_original.append(funcion(x))
    f_a.append(x - funcion_a(x))
    f_b.append(x - funcion_b(x))
    x += 0.01

#graficación de las funciones a y b
plt.figure(1)
plt.plot(x_arreglo, f_original, label = 'función original', color = 'b')
plt.plot(x_arreglo, f_a, label = 'función a)', color = 'r')
plt.plot(x_arreglo, f_b, label = 'función b)', color = 'g')
plt.axhline(0, color='black', linewidth=0.5)
plt.axvline(0, color='black', linewidth=0.5)
plt.xlabel('Eje X')
plt.ylabel('Eje Y')
plt.legend()
plt.savefig('Problema2_graficas_a_b')


#como las funciones c y d tienen divergencias en 0, 
# vamos a saltarnos ese punto y hacer dos ciclos para graficar
x = -0.8
x_arreglo_1 = []
x_arreglo_2 = []

while( x <= -0.5 ):
    f_c_1.append(x - funcion_c(x))
    f_d_1.append(x - funcion_d(x))    
    x_arreglo_1.append(x)
    x += 0.01

x = 0.2
while( x <= 0.8):
    f_c_2.append(x - funcion_c(x))
    f_d_2.append(x - funcion_d(x))
    x_arreglo_2.append(x)
    x += 0.01


#graficación de las funciones c y d
plt.figure(2)
plt.plot(x_arreglo, f_original, label = 'función original', color = 'b')
plt.plot(x_arreglo_1, f_c_1, label = 'función c)', color = 'r')
plt.plot(x_arreglo_2, f_c_2, color = 'r')
plt.plot(x_arreglo_1, f_d_1, label = 'función d)', color = 'g')
plt.plot(x_arreglo_2, f_d_2, color = 'g')
plt.axhline(0, color='black', linewidth=0.5)
plt.axvline(0, color='black', linewidth=0.5)
plt.xlabel('Eje X')
plt.ylabel('Eje Y')
plt.legend()
plt.savefig('Problema2_graficas_c_d')
