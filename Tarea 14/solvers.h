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

void QRFact(double **matriz, int dim, double **Q, double **R);

void punto_fijo_nolin(double (*function_array[])(double*), int num_var, double *x0, double *x);
void Newton_nolin(double (*function_array[])(double*), int num_var, double *x0, double *x);
void Broyden(double (*function_array[])(double*), int num_var, double *x0, double *x);
void Grad_Conj_nolin(double (*function)(double*), int num_var, double *x0, double *x);

double **euler_df(double(function)(double*), double *x0, double h, double a, double b);
double **Heun_df(double(function)(double*), double *x0, double h, double a, double b);
double **Taylor2_df(double(function)(double*), double *x0, double h, double a, double b);
double **RK4_df(double(function)(double*), double *x0, double h, double a, double b);

double **euler_df_vec(double(*function_array[])(double*), double *x0, double h, double a, double b, int num_var);
double **RK4_df_vec(double(*function_array[])(double*), double *x0, double h, double a, double b, int num_var);
double **Heun_df_vec(double(*function_array[])(double*), double *x0, double h, double a, double b, int num_var);
double **Taylor2_df_vec(double(*function_array[])(double*), double *x0, double h, double a, double b, int num_var);

#endif // SOLVERS_H