#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "linalg.h"
#include "solvers.h"

// función para calcular un eigenvector y un eigenvalor
// matriz cuadrada de dimxdim, se pide una aproximación del eigenvector como entrada
void Rayleight(double **matriz, int dim, double *v0, double *eigen)
{

    double tol = 1e-6;
    int condicion = 0;
    int itermax = 10000;
    double suma = 0;
    double *v1;
    double **B = createMatrix0s(dim, dim);
    //copiamos la matriz en B para después solamente modificar la diagonal
    copyMatrix(matriz, dim, dim, B);

    for (int iter = 0; iter < itermax; iter++)
    {
        // calculamos la matriz B para resolver el sistema de ecuaciones
        for (int i = 0; i < dim; i++)
        {
            B[i][i] = matriz[i][i] - *eigen;
        }

        //Usamos LU para resolver el sistema de ecuaciones
        FactorizacionLU(B, dim);
        v1 = SolLU(B, v0, dim);

        // usamos Gauss Seidel para resolver el sistema de ecuaciones
        // v1 = Gauss_Seidel(B, v0, dim);

        normalizeVector(v1, dim);
        suma = 0;
        for (int i = 0; i < dim; i++)
        {
            suma += fabs((v1[i] - v0[i]));
        }

        if (fabs(suma) < tol)
        {
            printf("Se llegó a la convergencia en %d iteraciones :)\n", iter);
            copyVector(v1, v0, dim);
            free(v1);
            *eigen = multiplyVMV(v0, matriz, v0, dim);
            condicion = 1;
            break;
        }
        // copiamos v1 en v0
        copyVector(v1, v0, dim);
        free(v1);
        // calculamos el nuevo eigenvalor
        // como v1 fue normalizado y v0 = v1, no necesitamos dividir entre la normal del vector (pues es 1)
        *eigen = multiplyVMV(v0, matriz, v0, dim);
        //como LU factoriza en la misma matriz, copiamos de nuevo matriz en B
        copyMatrix(matriz, dim, dim, B);
    }

    if (condicion == 0)
    {
        printf("El método de Rayleight falló después de %d iteraciones :(\n", itermax);
    }
    freeMatrix(B, dim, dim);
}

int main(int argc, char *argv[])
{

    if (argc != 2)
    {
        printf("Favor de ingresar la matriz como bandera\n");
        return 1;
    }
    int rows;
    int cols;

    double **matriz = readMatrix((char *)argv[1], &rows, &cols);
    double *v0 = (double *)calloc(rows, sizeof(double));
    double eigen = 0;

    for (int i = 0; i < rows; i++)
    {
        v0[i] = 1;
    }
    normalizeVector(v0, rows);

    Rayleight(matriz, rows, v0, &eigen);

    printf("eigenvalor: %lf\n", eigen);
    printVector(v0, rows);


    // Escribamos en el documento
    {
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Rayleighn=%d", rows);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL)
    {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        exit(1);
    }
    fprintf(archivo, "Eigenvalor\n");
    fprintf(archivo, "%lf\n", eigen);

    fprintf(archivo, "\n");

    fprintf(archivo, "Eigenvector:\n");
    for(int i = 0; i < rows; i++){
        fprintf(archivo, "%lf\n", v0[i]);
    }
    fclose(archivo);
    }
    // termino de escribir en el documento





    freeMatrix(matriz, rows, cols);
    free(v0);

    return 0;
}