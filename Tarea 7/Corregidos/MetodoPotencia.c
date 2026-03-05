/*
Fecha: Septiembre 2023
Alumno: Jaime Alejandro Stack Sánchez
Materia: Métodos Numéricos
Descripción del programa: recibe una matriz y un número entero por bandera, se calculan los m eigevalores más grandes y eigenvectores de la matriz y
el programa devuelve un archivo de texto con la información
jaime.stack@cimat.mx
*/
#include <stdio.h>
#include <stdlib.h>
#include "linalg.h"
#include <math.h>

// método para calcular los m eigenvalores más grandes
double *MetodoPotencia(double **matriz, double *v0, int dim, int m)
{
    if (m > dim)
    {
        printf("No se pueden calcular %d eigenvalores para una matriz de dimensión %d\n", m, dim);
        exit(1);
    }

    double *v1;
    double tol = 1e-10;
    double lambda_viejo = 0.0;
    double lambda;
    double denom;
    double num;
    // donde guardo los eigenvalores y los eigenvectores
    double *eigens = (double *)malloc(m * sizeof(double));
    double **eigenvec = createMatrix0s(m, dim);
    int k = 0;
    double *factor = (double *)calloc(m, sizeof(double));

    while (k < m)
    {
        v0 = randvec(dim);
        while (1)
        {
            if (k > 0)
            {
                for (int i = 0; i < k; i++)
                {
                    factor[i] = multiplyVV(v0, eigenvec[i], dim);
                }

                for (int i = 0; i < k; i++)
                {
                    for (int j = 0; j < dim; j++)
                    {
                        v0[j] -= (factor[i] * eigenvec[i][j]);
                    }
                }
            }

            normalizeVector(v0, dim);
            v1 = multiplyMV(matriz, dim, dim, v0);
            num = multiplyVV(v1, v1, dim);
            denom = multiplyVV(v1, v0, dim);

            if (denom <= 2.22044604925031308085e-16)
            {
                printf("Error división entre 0\n");
                exit(1);
            }

            lambda = num / denom;

            if (fabs(lambda - lambda_viejo) < tol)
            {

                eigens[k] = lambda;
                normalizeVector(v1, dim);
                for (int i = 0; i < dim; i++)
                {
                    eigenvec[k][i] = v1[i];
                }
                free(v1); // lo libero porque si no hay fugas de memoria
                k++;
                break;
            }
            else
            {
                for (int i = 0; i < dim; i++)
                {
                    v0[i] = v1[i];
                }
                free(v1); // libero para evitar fugas de memoria
                lambda_viejo = lambda;
            }
        }
        free(v0);
    }

    // aquí inicia lo que no es parte del método, esto solamente es para escribir la matriz y el vector en un archivo
    // no lo hago en una función porque siempre terminamos imrpimiendo diferentes cosas
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Potencia_n=%d", m);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL)
    {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        exit(1);
    }
    fprintf(archivo, "Eigenvalores\n [\n");
    for (int i = 0; i < m; i++)
    {
        fprintf(archivo, "%lf\n", eigens[i]);
    }
    fprintf(archivo, "]\n");

    fprintf(archivo, "Eigenvectores: \n [\n");
    for (int i = 0; i < m; i++)
    {
        fprintf(archivo, "[");
        for (int j = 0; j < dim; j++)
        {
            fprintf(archivo, "%lf ", eigenvec[i][j]);
        }
        fprintf(archivo, "]\n");
    }
    fprintf(archivo, "]\n");
    fclose(archivo);

    // termino de imprimir

    // liberar memoria inutil
    freeMatrix(eigenvec, m, dim);
    free(factor);

    printf("Procedimiento exitoso =), archivo de salida creado en %s\n", nombreArchivo);
    return eigens;
}

int main(int argc, char *argv[])
{

    if (argc != 3)
    {
        printf("Favor de ingresar la matriz como bandera y el número de eigenvalores a calcular\n");
        return 1;
    }

    int renglones, columnas;
    double **matriz = readMatrix((char *)argv[1], &renglones, &columnas);
    // double *v0 = (double *)calloc(renglones, sizeof(double));
    double *v0;

    // // inicializo el vector que se utilizará para la primera iteración
    // for (int i = 0; i < renglones; i++)
    // {
    //     v0[i] = 1;
    // }

    int m;
    // leo por bandera el número de eigenvalores
    m = atoi(argv[2]);
    double *lambda = MetodoPotencia(matriz, v0, renglones, m);

    freeMatrix(matriz, renglones, columnas);
    // free(v0);
    free(lambda);
    return 0;
}
