#if !defined(SOLVERS_H)
#define SOLVERS_H

#include <stdlib.h>
#include <stdio.h>
#include <math.h>



double *SolMatrizL(double** A, double *b, int N);
double *SolMatrizU(double** A, double *b, int N);
void FactorizacionLU(double **A, int N);
double *SolLU(double **A, double *b, int N);

double *Gauss_Seidel(double **matriz, double *b, int n);


#endif // SOLVERS_H