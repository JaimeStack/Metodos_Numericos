#if !defined(LINALG_H)
#define LINALG_H

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>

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
void normalizeVector(double *vector, double n);
double multiplyVV(double *vec1, double *vec2, int n);
double *multiplyFV(double *v, int n, double factor);
void maxMatrix(double **matriz, int n, int m, int *index1, int *index2);
void multiplyMMinplace(double **A, double **B, int n);
double vectorNomr(double *x, int n);
void transposeMatrix(double **inputMatrix, double **outputMatrix, int rows, int cols);
void transposeInPlace(double **matrix, int n);
void multiplyMMInMatrix(double **matrix1, int n1, int m1, double **matrix2, int n2, int m2, double **result);
double *randvec(int n);
double **multiplyMMM(double **phiT, int n1, int m1, double **A, int n2, int m2, double **phi, int n3, int m3);
void copyMatrix(double **A, int n, int m, double **B);
void copyVector(double *v1, double *v2, int dim);
double multiplyVMV(double *v1, double **matriz, double *v2, int dim);
void multiplyMMMinMatrix(double **phiT, int n1, int m1, double **A, int n2, int m2, double **phi, int n3, int m3, double **resultado);
double norm_sup(double *x, double *y, int dim);
double vector_norm(double *x, int dim);
void swapRows(double **matrix, int row1, int row2, int n);
void invertMatrixInPlace(double **matrix, int n);

void void_multiplyVM(double **matrix, int n, int m, double *v, double *v2);
void void_multiplyMV(double **matrix, int n, int m, double *vector, double *v2);
void void_multiplyVVT(double *v1, double *v2, int n, double **matrix);


// double **transpose(double **matrix, int n, int m);
double **multiplyMM(double **matrix1, int n1, int m1, double **matrix2, int n2, int m2);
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
