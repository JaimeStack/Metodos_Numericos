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
datos_archivo1_0 = leer_datos('IN/problema3_curve1_z.txt')
datos_archivo1_1 = leer_datos('OUT/Clamped_spline_problema3_curve1_z.txt')

datos_archivo2_0 = leer_datos('IN/problema3_curve2_z.txt')
datos_archivo2_1 = leer_datos('OUT/Clamped_spline_problema3_curve2_z.txt')

datos_archivo3_0 = leer_datos('IN/problema3_curve3_z.txt')
datos_archivo3_1 = leer_datos('OUT/Clamped_spline_problema3_curve3_z.txt')

# Graficar los datos
# plt.figure(figsize=(8, 6))
plt.plot(datos_archivo1_0, datos_archivo1_1, linestyle='-', color='b')
plt.plot(datos_archivo2_0, datos_archivo2_1, linestyle='-', color='b')
plt.plot(datos_archivo3_0, datos_archivo3_1, linestyle='-', color='b')


plt.xlabel('x')
plt.ylabel('f(x)')
plt.title('Snoopy con Clamped Cubic Spline')
plt.grid(True)
# plt.xlim(0, 14)
# plt.ylim(0, 3)
plt.gca().set_aspect('equal')

plt.savefig("Problema3.png")