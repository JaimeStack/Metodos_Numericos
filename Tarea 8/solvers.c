#include "solvers.h"
#include<math.h>


// Función para devolver el vector solución de una matriz triangular inferior:
double *SolMatrizL(double** A, double *b, int N) {
    // Crear el arreglo x donde guardaremos la solución
    double* x = (double*)malloc(N * sizeof(double));

    // Sustitución hacia adelante para resolver Ly = b
    x[0] = b[0];
    for (int i = 1; i < N; i++) {
        double suma = 0;
        for (int j = 0; j < i; j++) {
            suma += A[i][j] * x[j];
        }
        x[i] = b[i] - suma;
    }

    return x;
}

// Función para devolver el vector solución de una matriz triangular superior:
double *SolMatrizU(double** A, double *b, int N) {
    // Crear el arreglo x donde guardaremos la solución
    double* x = (double*)malloc(N * sizeof(double));

    // Sustitución hacia atrás para resolver Ux = y, donde y es el resultado de SolMatrizL
    x[N - 1] = b[N - 1] / A[N - 1][N - 1];
    for (int i = N - 2; i >= 0; i--) {
        double suma = 0;
        for (int j = N - 1; j > i; j--) {
            suma += A[i][j] * x[j];
        }
        x[i] = (b[i] - suma) / A[i][i];
    }

    return x;
}

//factorización LU in place
void FactorizacionLU(double **A, int N) {
    for (int k = 0; k < N; k++) {
        for (int j = k; j < N; j++) {
            double suma = 0.0;
            for (int p = 0; p < k; p++) {
                suma += A[k][p] * A[p][j];
            }
            A[k][j] -= suma;
        }
        for (int i = k + 1; i < N; i++) {
            double suma = 0.0;
            for (int p = 0; p < k; p++) {
                suma += A[i][p] * A[p][k];
            }
            A[i][k] = (A[i][k] - suma) / A[k][k];
        }
    }
}

//función que resuelve el sistema de ecuaciones LU, dada A ya factorizada
double *SolLU(double **A, double *b, int N) {

    // Resolver Ly = b (donde y se almacena en la matriz b)
    double *y = SolMatrizL(A, b, N);

    // Resolver Ux = y (donde x es la solución final)
    double *x = SolMatrizU(A, y, N);

    free(y);
    return x;
}

/*
recuerda que pare resolver un sistema de ecuaciones LU se debe hacer: 
// Realizar la factorización LU en la misma matriz A
    FactorizacionLU(A, N);

    // Resolver Ly = b (donde y se almacena en la matriz b)
    double *y = SolMatrizL(A, b, N);

    // Resolver Ux = y (donde x es la solución final)
    double *x = SolMatrizU(A, y, N);
*/

// método para resolver ecuaciones lineales, es un método iterativo
double *Gauss_Seidel(double **matriz, double *b, int n)
{

    // declaro mis variables que utilizaré en el programa
    double toler = 1e-6;
    double *x_viejo = (double *)calloc(n, sizeof(double));
    double *x_nuevo = (double *)calloc(n, sizeof(double));
    int contador = 0;
    int iter_max = 10000;
    double valor = 1000000000;
    double suma;

    // asgino el valor inicial a mi vecto v_0
    for (int i = 0; i < n; i++)
    {

        x_viejo[i] = b[i] / matriz[i][i];
    }

    // ahora sí comenzamos el método iterativo
    while ((valor > toler) && (contador <= iter_max))
    {

        contador++;
        valor = 0;

        for (int i = 0; i < n; i++)
        {

            suma = 0;

            for (int j = 0; j < n; j++)
            {

                if (j < i)
                {

                    suma += matriz[i][j] * x_nuevo[j];
                }
                else if (j != i)
                {
                    suma += matriz[i][j] * x_viejo[j];
                }

            }

            if (matriz[i][i] <= 2.22044604925031308085e-12) {
                perror("Error: División por cero en gauss seidel");
                exit(1);
            }

            x_nuevo[i] = (b[i] - suma) / matriz[i][i];

            valor += fabs(x_viejo[i] - x_nuevo[i]);
        }


        for (int i = 0; i < n; i++)
        {
            x_viejo[i] = x_nuevo[i];
        }
    }
    
    if ((contador >= iter_max + 1) && (valor > toler))
    {
        printf("El método Gauss Seidel falló después de %d iteraciones.\n", contador);
    }

    free(x_viejo);

    return x_nuevo;
}

