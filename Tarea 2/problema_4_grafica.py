import math
import matplotlib.pyplot as plt

def funcion(x):             #funcion que vamos a encontrar la raiz
    
    return (1000000*math.exp(x) + (435000/x)*(math.exp(x) - 1)) - 1564000


x_arreglo = []
f_arreglo = []

x = 0.1

while(x <= 0.102):

    f_arreglo.append(funcion(x))
    x_arreglo.append(x)

    x += 0.0001

plt.title("f(x) = P(x) - x")
plt.plot(x_arreglo, f_arreglo)
plt.axhline(0, color='black', linewidth=0.5)
plt.axvline(0, color='black', linewidth=0.5)
plt.xlim(0.1,0.102)
plt.ylim(-0.1, 0.1)
plt.savefig('Problema_4_grafica')

