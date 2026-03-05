import numpy as np
from scipy.linalg import solve

def clamped_cubic_spline(x, y, yp1, ypn):
    n = len(x)
    h = np.diff(x)
    alpha = np.zeros(n)
    l = np.zeros(n)
    u = np.zeros(n)
    z = np.zeros(n)
    c = np.zeros(n)
    b = np.zeros(n)
    d = np.zeros(n)
    
    alpha[0] = 3 * (y[1] - y[0]) / h[0] - 3 * yp1
    alpha[n - 1] = 3 * ypn - 3 * (y[n - 1] - y[n - 2]) / h[n - 2]
    
    l[0] = 2 * h[0]
    u[0] = 0.5
    z[0] = alpha[0] / l[0]

    for i in range(1, n - 1):
        alpha[i] = 3 * (y[i + 1] - y[i]) / h[i] - 3 * (y[i] - y[i - 1]) / h[i - 1]
    
    for i in range(1, n - 1):
        l[i] = 2 * (x[i + 1] - x[i - 1]) - h[i - 1] * u[i - 1]
        u[i] = h[i] / l[i]
        z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i]
    
    l[n - 1] = h[n - 2] * (2 - u[n - 2])
    z[n - 1] = (alpha[n - 1] - h[n - 2] * z[n - 2]) / l[n - 1]
    c[n - 1] = z[n - 1]
    
    for j in range(n - 2, -1, -1):
        c[j] = z[j] - u[j] * c[j + 1]
        b[j] = (y[j + 1] - y[j]) / h[j] - h[j] * (c[j + 1] + 2 * c[j]) / 3
        d[j] = (c[j + 1] - c[j]) / (3 * h[j])
    
    a = y[:-1]
    b = b[:-1]
    c = c[:-1]
    d = d[:-1]
    
    return a, b, c, d

# Ejemplo de uso
x = np.array([1, 2, 3])
y = np.array([2, 3, 5])
yp1 = 2  # Derivada primera en el primer punto
ypn = 1  # Derivada primera en el último punto

a, b, c, d = clamped_cubic_spline(x, y, yp1, ypn)

# Los coeficientes del spline para cada intervalo son a[i], b[i], c[i], d[i]
print("Coeficientes del spline:")
for i in range(len(a)):
    print(f"Intervalo {i + 1}: a={a[i]}, b={b[i]}, c={c[i]}, d={d[i]}")
