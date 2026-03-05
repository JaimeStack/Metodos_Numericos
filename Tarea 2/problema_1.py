import math
from prettytable import PrettyTable

e = math.e
table = PrettyTable()
table.field_names = ["10^", "Error absoluto", "Error relativo"]


for i in range(21):

    n = math.pow(10, i)
    eapprox = math.pow(1 + 1/n, n)

    errorabsoluto = abs(e - eapprox)

    errorrelativo = errorabsoluto/e

    table.add_row([i, errorabsoluto, errorrelativo])


with open('Problema1.txt', 'w') as w:
    w.write(str(table))



