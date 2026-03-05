import matplotlib.pyplot as plt

x = [0.001, 0.005, 0.0075, 0.010, 0.0125, 0.015, 0.0175, 0.019, 0.022]
y = [0.7252, 0.62625, 0.598054, 0.57969, 0.561617, 0.53438, 0.485709, 0.43906, 0.28125]

plt.figure(figsize=(8, 6))
plt.plot(x, y, marker='o', color='b', linestyle='-', linewidth=2, markersize=8)

plt.xlabel('I')
plt.ylabel('V')
plt.title('Gráfica de los voltajes I vs V')

plt.grid(True)

plt.savefig('problema6.png')

plt.show()
