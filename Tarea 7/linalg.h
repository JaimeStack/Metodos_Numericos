#if !defined(LINALG_H)
#define LINALG_H

#include <stdlib.h>
#include <stdio.h>
#include <math.h>

double **createMatrix(int n, int m);
double **createMatrix0s(int n, int m);
double **readMatrix(char *filename, int *n, int *m);
double *readVector(char *filename, int *n, int *m);
double **multiplyFM(double **matrix, int n, int m, double factor);


void printMatrix(double **matrix, int n, int m);
void printVector(double *vector, int n);
void writeMatrix(char *filename, double **matrix, int n, int m);
void freeMatrix(double **matrix, int n, int m);

double *multiplyMV(double **matrix, int n, int m, double *vector);
double *normalizeVector(double *vector, double n);
double multiplyVV(double *vec1, double *vec2, int n);
double *multiplyFV(double *v, int n, double factor);
void maxMatrix(double **matriz, int n, int m, int *index1, int *index2);
void multiplyMMinplace(double **A, double **B, int n);


// double **transpose(double **matrix, int n, int m);
// double **multiplyMM(double **matrix1, int n1, int m1, double **matrix2, int n2, int m2);
// double **inverse(double **matrix, int n, int m);
// double **sumMatrix(double **matrix1, int n1, int m1, double **matrix2, int n2, int m2);















// ================================================== //

// Define struct for matrix
typedef struct
{
  double **matrix;
  int n;
  int m;
} Matrix;

Matrix createMatrixStruct(int n, int m);
void multiplyFMStruct(double **matrix, int n, int m, double factor, Matrix *X);
void writeMatrixStruct(char *filename, Matrix *matrix);
#endif // LINALG_H
