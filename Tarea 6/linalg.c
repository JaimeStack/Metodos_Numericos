#include "linalg.h"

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