import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

def read_matrix_from_file(file_path):
    with open(file_path, 'r') as file:
        # Read the dimensions of the matrix
        n, m = map(int, file.readline().split())

        # Read the matrix elements
        matrix_data = []
        for line in file:
            row = list(map(float, line.split()))
            matrix_data.append(row)

    # Convert the matrix data to a NumPy array
    matrix_array = np.array(matrix_data)

    return matrix_array


resultados = read_matrix_from_file('OUT/problema2.txt') 

x_values = np.linspace(0, 1, num=resultados.shape[0])  # Replace with your x values
t_values = np.arange(0, resultados.shape[1])  # Replace with your t values
X, T = np.meshgrid(x_values, t_values)

# Create a 3D plot
fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

# Plot the surface
ax.plot_surface(X, T, resultados.T, cmap='viridis')

# Customize the plot
ax.set_xlabel('X')
ax.set_ylabel('Time (t)')
ax.set_zlabel('u(x, t)')
ax.set_title('3D Plot of u(x, t)')


plt.savefig('problema2.png')