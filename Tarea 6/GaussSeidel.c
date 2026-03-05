#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "linalg.h"

const double epsilon = 2.22044604925031308085e-16;

// método para resolver ecuaciones lineales, es un método iterativo
double *Gauss_Seidel(double **matriz, double *b, int n)
{

    // declaro mis variables que utilizaré en el programa
    double toler = 0.0000000001;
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

            if (matriz[i][i] <= epsilon) {
                perror("Error: División por cero");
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
        printf("El método falló después de %d iteraciones.\n", contador);
    }

    free(x_viejo);

    return x_nuevo;
}

int main(int arc, char *argv[])
{

    if (arc != 3)
    {
        printf("Debes ingresar una matriz y un vector\n");
        return 1;
    }

    int renglones, columnas;
    int renglones_vec, columnas_vec;

    double **matriz = readMatrix((char *)argv[1], &renglones, &columnas);
    double *b = readVector((char *)argv[2], &renglones_vec, &columnas_vec);

    double *x = Gauss_Seidel(matriz, b, renglones);

    // crear archivo de salida
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Gauss_Seidel_%s", argv[1]+3);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL) {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        return 1;
    }

    fprintf(archivo, "El vector solución es: \n");
    for(int i = 0; i < renglones_vec; i++){
        fprintf(archivo, "| %lf |\n", x[i]);
    }

    fprintf(archivo, "Ax - b = \n");

    double suma = 0;

    for (int i = 0; i < renglones; i++)
    {

        suma = 0;
        for (int j = 0; j < columnas; j++)
        {

            suma += matriz[i][j] * x[j];
        }

        suma -= b[i];
        fprintf(archivo, "| %lf |\n", suma);
    }

    fclose(archivo);

    freeMatrix(matriz, renglones, columnas);
    free(b);
    free(x);

    return 0;
}