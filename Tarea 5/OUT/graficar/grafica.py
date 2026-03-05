import matplotlib.pyplot as plt

# Listas para almacenar los datos
x = []
y = []

# Leer datos desde el archivo
with open('data.txt', 'r') as file:
    for line in file:
        n, valor = map(float, line.split())
        x.append(n)
        y.append(valor)

# Graficar los puntos
plt.scatter(x, y)

# Configurar el título y las etiquetas de los ejes
plt.title('Gráfico de Puntos')
plt.xlabel('Valor de n')
plt.ylabel('phi')

# Guardar la gráfica como una imagen (por ejemplo, en formato PNG)
plt.savefig('grafica.png')



