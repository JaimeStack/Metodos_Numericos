#include <stdio.h>
#include <stdlib.h>

void transposeInPlace(double **matrix, int n, int m);

int main() {
    int n = 3; // Número de filas
    int m = 4; // Número de columnas
    double **matrix = (double **)malloc(n * sizeof(double *));
    
    // Crear una matriz 3x4 (ejemplo)
    for (int i = 0; i < n; i++) {
        matrix[i] = (double *)malloc(m * sizeof(double));
        for (int j = 0; j < m; j++) {
            matrix[i][j] = i * m + j + 1;
        }
    }

    // Imprimir la matriz original
    printf("Matriz Original:\n");
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < m; j++) {
            printf("%.2f\t", matrix[i][j]);
        }
        printf("\n");
    }

    // Transponer la matriz in place
    transposeInPlace(matrix, n, m);

    // Imprimir la matriz transpuesta (en la misma variable matrix)
    printf("\nMatriz Transpuesta:\n");
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            printf("%.2f\t", matrix[i][j]);
        }
        printf("\n");
    }

    // Liberar la memoria
    for (int i = 0; i < n; i++) {
        free(matrix[i]);
    }
    free(matrix);

    return 0;
}

void transposeInPlace(double **matrix, int n, int m) {
    // Intercambiar las filas y columnas solo si la matriz no es cuadrada
    if (n != m) {
        int newSize = m * n;
        double **tempMatrix = (double **)malloc(newSize * sizeof(double *));
        
        // Copiar datos de la matriz original a tempMatrix
        for (int i = 0; i < newSize; i++) {
            tempMatrix[i] = (double *)malloc(sizeof(double));
            tempMatrix[i][0] = matrix[i / m][i % m];
        }

        // Liberar memoria de la matriz original
        for (int i = 0; i < n; i++) {
            free(matrix[i]);
        }
        free(matrix);

        // Asignar memoria para la matriz transpuesta
        matrix = (double **)malloc(newSize * sizeof(double *));
        for (int i = 0; i < newSize; i++) {
            matrix[i] = (double *)malloc(sizeof(double));
            matrix[i / n][i % n] = tempMatrix[i][0];
        }

        // Liberar memoria de tempMatrix
        for (int i = 0; i < newSize; i++) {
            free(tempMatrix[i]);
        }
        free(tempMatrix);
    }
}
