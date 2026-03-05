# Métodos Numéricos

La mayoría de métodos y programas presentados en este repo están programados en C. La mayoría de códigos presentados están ampliamente documentados al punto de tener comentarios completamente innecesarios y que molestan la vista. Aún así ojalá sirvan para iluminar un poco el camino que muchas veces es oscuro en el mundo de las matemáticas y la programación. Si los comentarios que me parecen invasivos sirven para resolver alguna duda causada por ignorancia o descuido de alguna persona en una situación similar a la que estuve cuando estudié y programé estos algoritmos me hará muy feliz. 

La calificación la pongo como un indicador de confianza en el código, si es baja entonces intenta revisar más cuidadosamente el algoritmo. Intenté poner los comentarios más importantes de los revisores hacia mi código, si no puse algún comentario fue seguramente porque no afectaba al código o por algún descuido.

Las descripciones en este documento de las tareas son cortos y pretendo que sirvan más como palabras clave para que este repositorio sea más fácil de navegar y encontrar. Para una descripción más a fondo de lo que hacen los códigos por favor revisen los PDF adjuntos en las carpetas. 

---

# Índice de contenidos

---

## Tarea 2
**Tema:** Métodos iterativos para ecuaciones no lineales  
**Calificación:** 10/10

---

## Tarea 3
**Tema:** Sistema de ecuaciones  
**Calificación:** 10/10  
**Descripción:**
Se resuelven sistemas de ecuaciones de la forma: 

- Lx = b, donde L es una matriz triangular inferior 
- Ux = b, donde U es una matriz triangular superior
- Ax = b, por el método de eliminación Gaussiana utilizando el algoritmo de construcción de la matriz triangular superior del proceso de eliminación
- Ax = b, con pivoteo parcial con 4 puntos

---

## Tarea 4
**Tema:** Factorización LU y Método de Cholesky  
**Calificación:** 9.8/10  
**Descripción:**
Se programan los métodos:

- Factorización LU - Doolittle
- Factorización LU - Crout
- Cholesky LDL^t

---

## Tarea 5
**Tema:** Ecuación de Calor por Diferencias finitas  
**Calificación:** 10/10  
**Descripción:**
Se resuelve la ecuación de calor por el método de diferencias finitas utilizando el método de factorización de Cholesky LDL^t 

---

## Tarea 6
**Tema:** Método de Jacobi y Método de Gauss - Seidel  
**Calificación:** 8.8/10  
**Comentarios:**  
estás checando cuando es menor a epsilon estás calculado sin el valor absoluto, eso puede causar problemas cuando alguien es la diagonal principal es negativo, por tanto, puede causar errores, por eso te bajé el adicional.

---

## Tarea 7
**Tema:** Método Potencia y Potencia Inversa  
**Calificación:** 9.3/10  
**Comentarios:**  
los potencia pero tienen detalles que te generan inestabilidad lo que afecta cuando son casos en que tienes multiplicidad de valores propios y dimensiones altas, en el pseudocódigo te explico. Se recomiendan dos criterios de paro por eps y máximo de iteraciones, y los vectores iniciales aleatorios para cada nueva busqueda.
**Correcciones:**  
Se corrigieron los ejercicios y se insertaron en la carpeta de Corregidos

---

## Tarea 8
**Tema:** Método de Raleigh, QR y Subespacio  
**Calificación:** 9.8/10  
**Comentarios:**  
en if(denom2 <= 2.22044604925031308085e-16) se tiene que checar con valor absoluto para evitar casos que fallan por ser negativos y no necesariamente cercanos a 0
**Descripción:**
Se programan los métodos de Iteración en subespacio, Raleigh, QR, Método de Gradiente Conjugado y el Precondicionador de Jacobi. El método de Iteración en subpesacio puede tomar diferentes formas, programé un caso de la familia de métodos

---

## Tarea 9
**Tema:** Métodos de interpolación  
**Calificación:** 10/10  
**Descripción:**
Se programan los métodos de Taylor, Lagrange, Neville, interpolación progresiva por diferencias divididas de Newton

---

## Tarea 10
**Tema:** Métodos de interpolación  
**Calificación:** 9.8/10  
**Descripción:**
Se programan los métodos de Hermite con diferencias divididas, Interpolación cúbica natural, Interpolación cúbica fijo o sujeto

---

## Tarea 11
**Tema:** Mínimos cuadrados y métodos de integración  
**Calificación:** 10/10  
**Descripción:**
Se programan los métodos de mínimos cuadrados para interpolación numérica para un polinomio, una función trigonométrica y una función de base radial. Se programan los métodos de Newton-Cotes abierto (n = 0, 1, 2 y 3) y Newton-Cotes cerrados (n = 0, 1, 2, 3 y 4) y cuadratura gaussiana (n = 0, 1, 2, 3, 4 y 5)

---

## Tarea 12
**Tema:** Diferenciación y minimización de funciones  
**Calificación:** 10/10  
**Descripción:**
Se programan los métodos de diferenciación de derivación hacia adelante, atrás y centrada con 3 y 5 puntos para primera y segunda derivada. También se programó funciones para obtener la matriz Jacobiana y Hessiana de un sistema de ecuaciones no lineales. Se programan los métodos de iteración de punto fijo para un sistema de ecuaciones no lineales general, el método de Newton para sistema de ecuaciones no lineales general, el método de Broyden para sistema de ecuaciones no lineales y el método de gradiente conjugado de Fletcher-Reeves. 

---

## Tarea 13
**Tema:** Métodos clásicos de solución de EDO's  
**Calificación:** 10/10  
**Descripción:**
Se programan el método de Euler, el método de Heun, el método de Taylor de 2do orden, el método de Runge-Kutta de 4to orden (RK4).

---

## Tarea 14
**Tema:** Ecuaciones diferenciales parciales
**Calificación:** 9.3/10
**Comentarios:**  
Falta definir algunas condiciones de frontera para la gráfica de 3.1. Hay algunos warning dado que se usa fabs con double. Algunos métodos se definen como void pero se declaran como apuntadores. 
**Descripción:**
Se prgrama el $\theta$-método y elemento finito.