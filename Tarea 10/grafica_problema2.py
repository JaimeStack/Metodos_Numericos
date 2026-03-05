import matplotlib.pyplot as plt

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

# Leer datos de los archivos
datos_archivo1 = leer_datos('IN/problema2_z.txt')
datos_archivo2 = leer_datos('OUT/Natural_spline_n=20')

# Graficar los datos
# plt.figure(figsize=(8, 6))
plt.plot(datos_archivo1, datos_archivo2, linestyle='-', color='b')
plt.xlabel('x')
plt.ylabel('f(x)')
plt.title('Pato con Spline Cúbico Natural')
plt.grid(True)
plt.xlim(0, 14)
plt.ylim(0, 3)
plt.gca().set_aspect('equal')

plt.savefig("Problema2.png")
