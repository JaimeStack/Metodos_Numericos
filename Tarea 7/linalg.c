#include "linalg.h"
#include<math.h>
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
double *normalizeVector(double *vector, double n){

  double suma = 0;
  for(int i = 0; i < n; i++){
    suma += (vector[i] * vector[i]);
  }
  suma = sqrt(suma);
  if(suma <= epsilon){
    printf("Error, división entre 0\n");
    exit(1);
  }
  for(int i = 0; i < n; i++){
    vector[i] = vector[i] / suma;
  }
  return vector;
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