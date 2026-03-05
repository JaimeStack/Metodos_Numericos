#include "linalg.h"
#include<math.h>
#include <time.h>
const double epsilon = 2.22044604925031308085e-16;
//crea una matriz de nxm
double **createMatrix(int n, int m)
{
  double **matrix = (double **)malloc(n * sizeof(double *));
  if (matrix == NULL)
  {
    printf("F");
    exit(1);
  }
  for (int i = 0; i < n; i++)
  {
    matrix[i] = (double *)malloc(m * sizeof(double));
  }
  return matrix;
}

//crea una matriz de nxm llena de 0's
double **createMatrix0s(int n, int m)
{
  double **matrix = (double **)malloc(n * sizeof(double *));
  if (matrix == NULL)
  {
    printf("F");
    exit(1);
  }
  for (int i = 0; i < n; i++)
  {
    matrix[i] = (double *)calloc(m, sizeof(double));
  }
  return matrix;
}

//lee una matriz de un archivo de texto 
double **readMatrix(char *filename, int *n, int *m)
{
  FILE *fp;
  fp = fopen(filename, "r");
  if (fp == NULL)
  {
    printf("Error opening file\n");
    exit(1);
  }
  fscanf(fp, "%d %d", n, m);
  double **matrix = createMatrix(*n, *m);
  for (int i = 0; i < *n; i++)
  {
    for (int j = 0; j < *m; j++)
    {
      fscanf(fp, "%lf", &matrix[i][j]);
    }
  }
  fclose(fp);
  return matrix;
}

double *readVector(char *filename, int *n, int *m)
{
  FILE *fp;
  fp = fopen(filename, "r");
  if (fp == NULL)
  {
    printf("Error opening file\n");
    exit(1);
  }
  fscanf(fp, "%d %d", n, m);
  double *vector = (double*)malloc(n[0] * sizeof(double));
  for (int i = 0; i < *n; i++)
  {

    fscanf(fp, "%lf", &vector[i]);
  }
  fclose(fp);
  return vector;
}

//imprime una matriz de nxm
void printMatrix(double **matrix, int n, int m)
{
  printf("[\n");
  for (int i = 0; i < n; i++)
  {
    printf("   [");
    for (int j = 0; j < m; j++)
    {
      printf("%lf", matrix[i][j]);
      if (j < m - 1)
      {
        printf(",\t");
      }
    }
    printf("]\n");
  }
  printf("]\n\n");
}

//imprime un vector
void printVector(double *vector, int n){

  printf("[\n");

  for(int i = 0; i < n; i++){

    printf("%lf\n", vector[i]);
  }

  printf("]\n");
}

//escribe una matriz en el archivo que se le pase
void writeMatrix(char *filename, double **matrix, int n, int m)
{
  FILE *fp;
  fp = fopen(filename, "w");
  if (fp == NULL)
  {
    printf("Error opening file\n");
    exit(1);
  }
  fprintf(fp, "%d %d\n", n, m);
  for (int i = 0; i < n; i++)
  {
    for (int j = 0; j < m - 1; j++)
    {
      fprintf(fp, "%lf ", matrix[i][j]);
    }
    fprintf(fp, "%lf\n", matrix[i][m - 1]);
  }
  fclose(fp);
}

//libera la memoria de una matriz
void freeMatrix(double **matrix, int n, int m)
{
  for (int i = 0; i < n; i++)
  {
    free(matrix[i]);
  }
  free(matrix);
}

//multiplica una matriz por un factor
double **multiplyFM(double **matrix, int n, int m, double factor)
{
  double **result = createMatrix(n, m);
  for (int i = 0; i < n; i++)
  {
    for (int j = 0; j < m; j++)
    {
      result[i][j] = matrix[i][j] * factor;
    }
  }
  return result;
}

//multiplicar matriz por vector
//hay que tener cuidado con las fugas de memoria, porque se asigna nueva memoria para el resultado
double *multiplyMV(double **matrix, int n, int m, double *vector){

  double suma = 0;
  double *result = (double*)calloc(n, sizeof(double));
  for(int i = 0; i < n; i++){
    suma = 0;
    for(int j = 0; j < m; j++){

      suma += (matrix[i][j] * vector[j]);
    }
    result[i] = suma;
  }
  return result;
}

//Normalizar un vector
void normalizeVector(double *vector, double n){

  double suma = 0;
  for(int i = 0; i < n; i++){
    suma += (vector[i] * vector[i]);
  }
  suma = sqrt(suma);
  if(fabs(suma) <= epsilon){
    printf("Error, división entre 0 al normalizar vector\n");
    exit(1);
  }
  for(int i = 0; i < n; i++){
    vector[i] = vector[i] / suma;
  }
}

//Multiplicar vector por vector
double multiplyVV(double *vec1, double *vec2, int n){

  double valor = 0;
  for(int i = 0; i < n; i++){
    valor += (vec1[i] * vec2[i]);
  }
  return valor;
}

//multiplica vector por factor
double *multiplyFV(double *v, int n, double factor){

  for(int i = 0; i < n; i++){
    v[i] = v[i]*factor;
  }
  return v;
}

//encuentra el valor máximo de una matriz sin tomar en cuenta la diagonal
void maxMatrix(double **matriz, int n, int m, int *index1, int *index2) {
    double max = -INFINITY; // Inicializamos max con un valor muy pequeño
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < m; j++) {
            if (i != j && (fabs(matriz[i][j]) > max)) {
                max = fabs(matriz[i][j]);
                *index1 = i; // Actualizamos index1 con la fila del máximo
                *index2 = j; // Actualizamos index2 con la columna del máximo
            }
        }
    }
}

//multiplica matriz por matriz y guardas en la misma matriz
//solamente funciona para matrices cuadradas de la misma dimensión
void multiplyMMinplace(double **A, double **B, int n) {
    double **result = createMatrix(n, n);

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            result[i][j] = 0.0; // Inicializar el elemento resultante a 0
            for (int k = 0; k < n; k++) {
                result[i][j] += A[i][k] * B[k][j]; // Realizar la multiplicación y la suma
            }
        }
    }
    // Copiar el resultado de vuelta a la matriz A
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            A[i][j] = result[i][j];
        }
    }
    freeMatrix(result, n, n);
}

//función para encontrar la norma de un vector
double vectorNomr(double *x, int n){
  double norm = 0;
  for(int i = 0; i < n; i++){
    norm += x[i] * x[i];
  }
  norm = sqrt(norm);
  return norm;
}

//Transpone una matriz input a una output
void transposeMatrix(double **inputMatrix, double **outputMatrix, int rows, int cols) {
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            outputMatrix[j][i] = inputMatrix[i][j];
        }
    }
}

void transposeInPlace(double **matrix, int n) {
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            double temp = matrix[i][j];
            matrix[i][j] = matrix[j][i];
            matrix[j][i] = temp;
        }
    }
}

// Mutliplica dos matrices y devuelve el resultado
double **multiplyMM(double **matrix1, int n1, int m1, double **matrix2, int n2, int m2) {
    if (m1 != n2) {
        printf("No se pueden multiplicar las matrices: dimensiones incompatibles.\n");
        exit(EXIT_FAILURE);
    }

    double **result = createMatrix(n1, m2);

    for (int i = 0; i < n1; i++) {
        for (int j = 0; j < m2; j++) {
            result[i][j] = 0;
            for (int k = 0; k < m1; k++) {
                result[i][j] += matrix1[i][k] * matrix2[k][j];
            }
        }
    }

    return result;
}

//Función para multiplicar 2 matrices y guardar el resultado en otra matriz de argumento
//Se asume que result tiene las dimensiones correctas
void multiplyMMInMatrix(double **matrix1, int n1, int m1, double **matrix2, int n2, int m2, double **result) {
    if (m1 != n2) {
        printf("No se pueden multiplicar las matrices: dimensiones incompatibles.\n");
        exit(EXIT_FAILURE);
    }

    for (int i = 0; i < n1; i++) {
        for (int j = 0; j < m2; j++) {
            result[i][j] = 0;
            for (int k = 0; k < m1; k++) {
                result[i][j] += matrix1[i][k] * matrix2[k][j];
            }
        }
    }
}

//generar un vector aleatorio con valores de 0 o 1
double *randvec(int n) {
    double *vector = (double *)malloc(n * sizeof(double));
    if (vector == NULL) {
        printf("Error: No se pudo asignar memoria para el vector.\n");
        exit(EXIT_FAILURE);
    }

    // Inicializar el generador de números aleatorios
    srand(time(NULL));

    // Llenar el vector con valores aleatorios entre 0 y 1
    for (int i = 0; i < n; i++) {
        vector[i] = (double)rand() / RAND_MAX;
    }

    return vector;
}

//función para mutliplicar 3 matrices
double **multiplyMMM(double **phiT, int n1, int m1, double **A, int n2, int m2, double **phi, int n3, int m3) {
    if (m1 != n2 || m2 != n3) {
        printf("No se pueden multiplicar las matrices: dimensiones incompatibles.\n");
        exit(EXIT_FAILURE);
    }

    double **result1 = createMatrix(n1, m2);
    double **result = createMatrix(n1, m3);

    // Multiplicar phiT por A
    for (int i = 0; i < n1; i++) {
        for (int j = 0; j < m2; j++) {
            result1[i][j] = 0;
            for (int k = 0; k < m1; k++) {
                result1[i][j] += phiT[i][k] * A[k][j];
            }
        }
    }

    // Multiplicar el resultado anterior por phi
    for (int i = 0; i < n1; i++) {
        for (int j = 0; j < m3; j++) {
            result[i][j] = 0;
            for (int k = 0; k < m2; k++) {
                result[i][j] += result1[i][k] * phi[k][j];
            }
        }
    }

    // Liberar la memoria de la matriz intermedia
    freeMatrix(result1, n1, m1);
    return result;
}

//función para multiplicar 3 matrices y guardarlas en otra matriz
void multiplyMMMinMatrix(double **phiT, int n1, int m1, double **A, int n2, int m2, double **phi, int n3, int m3, double **resultado) {
    if (m1 != n2 || m2 != n3) {
        printf("No se pueden multiplicar las matrices: dimensiones incompatibles.\n");
        exit(EXIT_FAILURE);
    }

    // Multiplicar phiT por A y almacenar el resultado en resultado1
    double **resultado1 = createMatrix(n1, m2);

    for (int i = 0; i < n1; i++) {
        for (int j = 0; j < m2; j++) {
            resultado1[i][j] = 0;
            for (int k = 0; k < m1; k++) {
                resultado1[i][j] += phiT[i][k] * A[k][j];
            }
        }
    }

    // Multiplicar resultado1 por phi y almacenar el resultado en resultado
    for (int i = 0; i < n1; i++) {
        for (int j = 0; j < m3; j++) {
            resultado[i][j] = 0;
            for (int k = 0; k < m2; k++) {
                resultado[i][j] += resultado1[i][k] * phi[k][j];
            }
        }
    }

    // Liberar memoria de la matriz intermedia
    freeMatrix(resultado1, n1, m2);
}

//copia a la matriz A en la matriz B
void copyMatrix(double **A, int n, int m, double **B) {
    // Verificar si las dimensiones de A y B son compatibles
    if (n != 0 && m != 0) {
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < m; j++) {
                B[i][j] = A[i][j];
            }
        }
    } else {
        printf("Error: Las dimensiones de las matrices no son compatibles para la copia.\n");
        exit(EXIT_FAILURE);
    }
}

//copia el vector v1 a v2
void copyVector(double *v1, double *v2, int dim) {
    for (int i = 0; i < dim; i++) {
        v2[i] = v1[i];
    }
}

//Multiplica v1^T matriz v2 y devuelve el resultado, matriz cuadrada y vectores de dimensión dim
double multiplyVMV(double *v1, double **matriz, double *v2, int dim) {
    double *temp_vec = (double *)malloc(dim * sizeof(double));
    double resultado = 0;

    // Multiplicar la matriz por v2 y almacenar el resultado en temp_vec
    for (int i = 0; i < dim; i++) {
        temp_vec[i] = 0;
        for (int j = 0; j < dim; j++) {
            temp_vec[i] += matriz[i][j] * v2[j];
        }
    }

    // Multiplicar v1^T por temp_vec y obtener el resultado
    for (int i = 0; i < dim; i++) {
        resultado += v1[i] * temp_vec[i];
    }

    // Liberar memoria
    free(temp_vec);

    return resultado;
}

//Calcula la norma del supremo la diferencia entre dos vectores
double norm_sup(double *x, double *y, int dim) {
    double max_difference = fabs(x[0] - y[0]);

    for (int i = 1; i < dim; i++) {
        double difference = fabs(x[i] - y[i]);
        if (difference > max_difference) {
            max_difference = difference;
        }
    }

    return max_difference;
}

//calcula la norma de un vector
double vector_norm(double *x, int dim) {
    double norm = 0;

    for (int i = 0; i < dim; i++) {
        norm += x[i] * x[i];
    }

    return sqrt(norm);
}


// Función para intercambiar dos filas en una matriz
void swapRows(double **matrix, int row1, int row2, int n) {
    for (int i = 0; i < n; i++) {
        double temp = matrix[row1][i];
        matrix[row1][i] = matrix[row2][i];
        matrix[row2][i] = temp;
    }
}

// Función para invertir una matriz
void invertMatrixInPlace(double **matrix, int n) {
    // Crear una matriz aumentada [matrix | I]
    double **augmentedMatrix = (double **)malloc(n * sizeof(double *));
    for (int i = 0; i < n; i++) {
        augmentedMatrix[i] = (double *)malloc(2 * n * sizeof(double));
        for (int j = 0; j < n; j++) {
            augmentedMatrix[i][j] = matrix[i][j];
            augmentedMatrix[i][j + n] = (i == j) ? 1.0 : 0.0;
        }
    }

    // Eliminación hacia adelante
    for (int i = 0; i < n; i++) {
        // Pivoteo parcial para evitar divisiones por cero
        int maxRow = i;
        for (int k = i + 1; k < n; k++) {
            if (abs(augmentedMatrix[k][i]) > abs(augmentedMatrix[maxRow][i])) {
                maxRow = k;
            }
        }
        if (augmentedMatrix[maxRow][i] == 0.0) {
            // La matriz no es invertible
            printf("La matriz no es invertible\n");
            exit(0);
        }
        swapRows(augmentedMatrix, i, maxRow, 2 * n);

        // Hacer que el elemento diagonal sea igual a 1
        double pivot = augmentedMatrix[i][i];
        for (int j = i; j < 2 * n; j++) {
            augmentedMatrix[i][j] /= pivot;
        }

        // Hacer ceros en las otras filas
        for (int k = 0; k < n; k++) {
            if (k != i) {
                double factor = augmentedMatrix[k][i];
                for (int j = i; j < 2 * n; j++) {
                    augmentedMatrix[k][j] -= factor * augmentedMatrix[i][j];
                }
            }
        }
    }

    // Copiar la parte derecha de la matriz aumentada (la inversa) a la matriz original
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            matrix[i][j] = augmentedMatrix[i][j + n];
        }
    }

    // Liberar memoria
    for (int i = 0; i < n; i++) {
        free(augmentedMatrix[i]);
    }
    free(augmentedMatrix);

}


/*  
funciones void que ya tenía o que no voy a usar tanto
*/
//Multiplica vector por matriz y guarda en v2
void void_multiplyVM(double **matrix, int n, int m, double *v, double *v2) {
    // Multiplicar el vector por la matriz y guardar el resultado en v2
    for (int i = 0; i < n; i++) {
        v2[i] = 0.0;
        for (int j = 0; j < m; j++) {
            v2[i] += v[j] * matrix[j][i];
        }
    }
}

//Multiplica matriz por vector y guarda en v2
void void_multiplyMV(double **matrix, int n, int m, double *vector, double *v2) {
    for (int i = 0; i < n; i++) {
        double suma = 0.0;
        for (int j = 0; j < m; j++) {
            suma += matrix[i][j] * vector[j];
        }
        v2[i] = suma;
    }
}

//Multiplica V por VT y da una matriz
void void_multiplyVVT(double *v1, double *v2, int n, double **matrix) {
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            matrix[i][j] = v1[i] * v2[j];
        }
    }
}


/*Aquí son funciones para matrices como estructura*/
// ================================================== //

//crea estructura de matriz nxm
Matrix createMatrixStruct(int n, int m)
{
  Matrix *X = (Matrix *)malloc(sizeof(Matrix));
  X->matrix = createMatrix(n, m);
  X->n = n;
  X->m = m;
  return *X;
}

//multiplica una matris por un factor y lo guarda en una estructura 
void multiplyFMStruct(double **matrix, int n, int m, double factor, Matrix *X)
{
  X->n = n;
  X->m = m;
  X->matrix = multiplyFM(matrix, n, m, factor);
}

//escribe una estructura de matriz a un archivo 
void writeMatrixStruct(char *filename, Matrix *matrix)
{
  writeMatrix(filename, matrix->matrix, matrix->n, matrix->m);
}