#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "linalg.h"
#include "solvers.h"

//calcula la factorización QR para una matriz cuadrada
//Si la matriz es singular de todos modos calcula alguna matriz Q, pero esto es incorrecto
void QRFact(double **matriz, int dim, double **Q, double **R)
{
    double *producto_punto = (double*)calloc(dim - 1, sizeof(double)); 
    //copiamos y transponemos A en Q, obtenemos QT
    transposeMatrix(matriz, Q, dim, dim);
    normalizeVector(Q[0], dim);

    for(int vec = 1; vec < dim; vec++){
        //calculo la proyección de los vectores
        for(int j = 0; j < vec; j++){
            producto_punto[j] = multiplyVV(Q[j], Q[vec], dim);
        }
        //Quito la contribución de los vectores anteriores
        for(int j = 0; j < vec; j++){
            for(int i = 0; i < dim; i++){
                Q[vec][i] -= (producto_punto[j] * Q[j][i]);
            }
        }
        //Normalizamos
        normalizeVector(Q[vec], dim);
    }
    free(producto_punto);

    //La matriz R se calcula haciendo QT A = R
    multiplyMMInMatrix(Q, dim, dim, matriz, dim, dim, R);
    // Transponemos QT
    transposeInPlace(Q, dim);
}

int main(int argc, char* argv[]) {

    if (argc != 3)
    {
        printf("Favor de ingresar la matriz y vector como bandera\n");
        return 1;
    }
    int rows; 
    int cols; 
    int vrows; 
    int vcols; 

    double **matrix = readMatrix((char *)argv[1], &rows, &cols);
    double *b = readVector((char *)argv[2], &vrows, &vcols);
    double **Q = createMatrix(rows, cols);
    double **QT = createMatrix(rows, cols);
    double **R = createMatrix(rows, cols);
    
    // Crear una nueva matriz para almacenar la transposición
    QRFact(matrix, rows, Q, R);

    // Imprimir la matriz original y la transpuesta
    printf("Matriz Original:\n");
    printMatrix(matrix, rows, cols);

    printf("\nMatriz Q:\n");
    printMatrix(Q, cols, rows);
    printf("\nMatriz R:\n");
    printMatrix(R, cols, rows);

    transposeMatrix(Q, QT, rows, cols);
    //creo el sistema R x = QT b y lo resuelvo 
    double *bQ = multiplyMV(QT, rows, cols, b);
    double *x = SolLU(R, bQ, rows);
    double *r = multiplyMV(matrix, rows, cols, x); 

    // Escribamos en el documento
    {
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/QR_n=%d", rows);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL)
    {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        exit(1);
    }
    fprintf(archivo, "Matriz Q\n");
    for(int i = 0; i < rows; i++){
        for(int j = 0; j < cols; j++){
            fprintf(archivo, "%lf ", Q[i][j]);
        }
        fprintf(archivo, "\n");
    }

    fprintf(archivo, "Matriz R\n");
    for(int i = 0; i < rows; i++){
        for(int j = 0; j < cols; j++){
            fprintf(archivo, "%lf ", R[i][j]);
        }
        fprintf(archivo, "\n");
    }

    fprintf(archivo, "Vector solución\n");
    for(int i = 0; i < rows; i++){
        fprintf(archivo, "%lf\n", x[i]);
    }

    fprintf(archivo, "Ax - b\n");
    for(int i = 0; i < rows; i++){
        fprintf(archivo, "%lf\n", r[i] - b[i]);
    }
    fclose(archivo);
    }
    // termino de escribir en el documento



    freeMatrix(matrix, rows, cols);
    freeMatrix(Q, rows, cols);
    freeMatrix(R, rows, cols);
    free(x);
    free(b);
    free(bQ);
    freeMatrix(QT, rows, cols);
    free(r);
    
    return 0;
}
