#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "linalg.h"
#include "solvers.h"
#include <time.h>

// método que modifica el método de la potencia, llamándo solamente un ciclo por cada eigenvalor, esto nos da
// una aproximación mala de los eigenvectores. De momento los eigenvalores los ignoramos
// se modifica directamente eigenvec
// eigenvec contiene los eigenvectores de manera renglón, es de m renglones y dim columnas
// esta modificación no revisa convergencia, solamente aplica una vez el algoritmo por eigenvector
void MetodoPotenciaIterSub(double **matriz, int dim, int m, double **eigenvec)
{
    if (m > dim)
    {
        printf("No se pueden calcular %d eigenvalores para una matriz de dimensión %d\n", m, dim);
        exit(1);
    }

    double *v0;
    double *v1;

    int k = 0;
    double *factor = (double *)calloc(m, sizeof(double));

    while (k < m)
    {
        v0 = eigenvec[k];
        // Ortogonalizar eigenvectores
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

        normalizeVector(v0, dim);
        v1 = multiplyMV(matriz, dim, dim, v0);
 
        normalizeVector(v1, dim);
        for (int i = 0; i < dim; i++)
        {
            eigenvec[k][i] = v1[i];
        }
        free(v1); // lo libero porque si no hay fugas de memoria
        k++;
    }

    // liberar memoria inutil
    free(factor);
}

// Modificación al método de jacobi para el método de iteraciones en subespacio, este método ahora recibe también una matriz para guardar los
// eigenvectores, pues serán necesarios para actualizar los antetiores
// la dimensión será m y eigenvecs será de mxm, eigenvecs debe estar inicializado en 0
// y es necesario decir que el Eigenvecs de esta función NO DEBE ser el mismo que usamos en MetodoPotenciaIterSub
// Este método modifica la matriz que se le mete
void **EigenJacobiIterSub(double **matriz, int dim, double **Eigenvecs)
{

    double tol = 1e-6;
    int index1 = 0, index2 = 0;
    double theta;
    double numerador;
    double denominador;
    int contador = 0;
    int itermax = 10000;
    double *bki = (double *)malloc(dim * sizeof(double));
    double *bkj = (double *)malloc(dim * sizeof(double));

    // matriz que tendrá los eigenvectores
    // double **Eigenvecs = createMatrix0s(dim, dim);
    for (int i = 0; i < dim; i++)
    {

        for (int j = 0; j < dim; j++)
        {
            if (i == j)
            {
                Eigenvecs[i][j] = 1;
            }
            else
            {
                Eigenvecs[i][j] = 0;
            }
        }
    }

    while (contador < itermax)
    {

        // calculo el valor máximo fuera de la diagonal y asigno sus índices a index1 e index2
        maxMatrix(matriz, dim, dim, &index1, &index2);

        if (fabs(matriz[index1][index2]) < tol)
        {
            // ya se alcanzó la convergencia con la tolerancia deseada
            break;
        }

        numerador = 2 * matriz[index1][index2];
        denominador = matriz[index1][index1] - matriz[index2][index2];

        theta = 0.5 * atan2(numerador, denominador);

        // actualizamos la matriz A haciendo la rotación
        for (int k = 0; k < dim; k++)
        {

            // como se utilizan los valores en ambas no se puede poner directamente en la matriz
            bki[k] = matriz[k][index1] * cos(theta) + matriz[k][index2] * sin(theta);
            bkj[k] = -1 * matriz[k][index1] * sin(theta) + matriz[k][index2] * cos(theta);

            // ahora sí podemos asignar a la matriz
            matriz[k][index1] = bki[k];
            matriz[k][index2] = bkj[k];

            // como se utilizan los valores en ambas no se puede poner directamente en la matriz
            bki[k] = Eigenvecs[k][index1] * cos(theta) + Eigenvecs[k][index2] * sin(theta);
            bkj[k] = -1 * Eigenvecs[k][index1] * sin(theta) + Eigenvecs[k][index2] * cos(theta);

            // ahora sí podemos asignar a la Eigenvecs
            Eigenvecs[k][index1] = bki[k];
            Eigenvecs[k][index2] = bkj[k];
        }

        // actualizamos la matriz B haciendo la rotación Tt
        for (int k = 0; k < dim; k++)
        {

            // como se utilizan los valores en ambas no se puede poner directamente en la matriz
            bki[k] = matriz[index1][k] * cos(theta) + matriz[index2][k] * sin(theta);
            bkj[k] = -1 * matriz[index1][k] * sin(theta) + matriz[index2][k] * cos(theta);

            // ahora sí podemos asignar a la matriz
            matriz[index1][k] = bki[k];
            matriz[index2][k] = bkj[k];
        }

        contador++;
        index1 = 0;
        index2 = 0;
    }

    // liberamos memoria que ya no nos es util
    free(bki);
    free(bkj);
    // freeMatrix(Eigenvecs, dim, dim);
    // regresamos la matriz con los eigenvalores en la diagonal
    // return matriz;
}

// método para encontrar m eigenvalores y eigenvectores que convina el método de la potencia y de jacobi
double *IteracionSubespacio(double **matriz, int dim, int m, double **eigenvecT)
{

    double tol = 1e-6;
    double **Q = createMatrix0s(m, m);
    double **B = createMatrix0s(m, m);
    double *Bviejo = (double *)calloc(dim, sizeof(double));
    double suma = 0;
    double **newEigen;
    int itermax = 1000 * m * m * m;
    int index1, index2;
    int iter = 0;
    double **eigenvec = createMatrix(dim, m);
    // inicialicemos eigenvec (se supone eigenvec como matriz de 0s)
    for (int i = 0; i < m; i++)
    {
        eigenvecT[i][i] = 1.0;
    }

    // ciclo para encontrar los eigenvalores
    while (iter < itermax)
    {

        // iniciamos llamando a la potencia y nos encuentra los nuevos eigenvec
        // estos eigenvec son realmente una matriz transpuesta
        MetodoPotenciaIterSub(matriz, dim, m, eigenvecT);

        // Transponemos para tener eigenvec en columnas
        transposeMatrix(eigenvecT, eigenvec, m, dim);

        // Creo la matriz B multiplicando eigenT matriz eigen, B es mxm y es el subespacio
        multiplyMMMinMatrix(eigenvecT, m, dim, matriz, dim, dim, eigenvec, dim, m, B);

        // Llamo a jacobi para encontrar la Q y los eigenvalores
        EigenJacobiIterSub(B, m, Q);

        // vamos a calcular la diferencia entre los eigenvalores
        suma = 0;
        for (int i = 0; i < m; i++)
        {
            suma += fabs(B[i][i] - Bviejo[i]);
        }
        // si la diferencia es menor a la tolerancia ya ganamos
        if (suma <= tol)
            break;

        // Si no entonces tenemos que actualizar nuestro eigenvec
        for (int i = 0; i < m; i++)
        {
            Bviejo[i] = B[i][i];
        }
        //Actualizamos los nuevos eigenvectores
        newEigen = multiplyMM(eigenvec, dim, m, Q, m, m);
        //los copiamos a eigenvec
        copyMatrix(newEigen, dim, m, eigenvec);
        freeMatrix(newEigen, dim, m);
        // Trasponemos la matriz para poder usar el método de la potencia, la guardamos en eigenvecT
        transposeMatrix(eigenvec, eigenvecT, dim, m);
        iter++;
    }

    printf("Ńúmero de iteraciones: %d, de un máximo de: %d\n", iter, itermax);
    //Liberamos la memoria inutil
    freeMatrix(eigenvec, dim, m);
    freeMatrix(Q, m, m);
    freeMatrix(B, m, m);
    return Bviejo;
}

int main(int argc, char *argv[])
{

    if (argc != 3)
    {
        printf("Favor de ingresar la matriz como bandera y el número de eigenvalores a calcular\n");
        return 1;
    }
    int rows;
    int cols; 

    double **matrix = readMatrix((char *)argv[1], &rows, &cols);
    int m = atoi(argv[2]);
    double **eigenvecT = createMatrix0s(m, rows);

    clock_t t;
    t = clock();
    double *B = IteracionSubespacio(matrix, rows, m, eigenvecT);
    t = clock() - t;
    double time_taken = ((double)t) / CLOCKS_PER_SEC;
    printf("El método de iretación en subespacio tomó %f segundos en ejecutarse \n", time_taken);
    // Escribamos en el documento
    {
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/IterSubespacio_Eigen=%d", rows);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL)
    {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        exit(1);
    }
    fprintf(archivo, "El método de iretación en subespacio tomó %f segundos en ejecutarse \n", time_taken);
    fprintf(archivo, "Eigenvalores\n");
    for (int i = 0; i < m; i++)
    {
        fprintf(archivo, "%lf\n", B[i]);
    }
    fprintf(archivo, "\n");

    fprintf(archivo, "Eigenvectores como vectores renglón:\n");
    for (int i = 0; i < m; i++)
    {
        fprintf(archivo, "[");
        for (int j = 0; j < rows; j++)
        {
            fprintf(archivo, "%lf ", eigenvecT[i][j]);
        }
        fprintf(archivo, "]\n");
    }
    fclose(archivo);
    }
    // termino de escribir en el documento

    // libero memoria
    freeMatrix(matrix, rows, cols);
    freeMatrix(eigenvecT, m, rows);
    free(B);
    return 0;
}