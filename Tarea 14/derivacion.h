#if !defined(DERIVACION_H)
#define DERIVACION_H
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "linalg.h"

//derivada hacia adelante pide apuntador a función, x0 y h
double dev_forward(double (*function)(double), double x0, double h);

//derivada hacia atrás pide apuntador a función, x0 y h
double dev_backwards(double (*function)(double), double x0, double h);

//derivada centrada pide apuntador a función, x0 y h
double dev_centered(double (*function)(double), double x0, double h);

//derivada three point end point pide apuntador a función, x0 y h
double dev_three_end(double (*function)(double), double x0, double h);

//derivada three point mid point es la misma que la centrada xd no la programaŕe 

//derivada five point mid point pide pide apuntador a función, x0 y h
double dev_five_mid(double (*function)(double), double x0, double h);

//derivada five point end point pide pide apuntador a función, x0 y h
double dev_five_end(double (*function)(double), double x0, double h);

//segunda derivada mid point formula pide pide pide apuntador a función, x0 y h
double dev2_mid(double (*function)(double), double x0, double h);

//llama a todos los métodos de derivación y los imprime en consola
void Deriva_Esto(double (*function)(double), double x0, double h);

//llama a todos los métodos de derivación y los imprime en archivo 
void Deriva_Esto_to_file(double (*function)(double), double x0, double h, FILE *archivo);


//Múltiples variables

//derivada forward para función multivariable, pide puntero a función que recibe puntero, x0 arreglo de puntos x_i0 y número de variables
double *mult_var_dev_forward(double (*function)(double*), double* x0, double h, int num_var);

//derivada backwards para función multivariable, pide puntero a función que recibe puntero, x0 arreglo de puntos x_i0 y número de variables
double *mult_var_dev_backwards(double (*function)(double*), double* x0, double h, int num_var);

//derivada centered para función multivariable, pide puntero a función que recibe puntero, x0 arreglo de puntos x_i0 y número de variables
double *mult_var_dev_centered(double (*function)(double*), double* x0, double h, int num_var);


// función para calcular derivadas cruzadas como xy. Pide puntero a función, x0, h (para primera variable), k (para segunda variable)
// número de variables, y qué variables quieres sacar la derivada
// asume simetría de las derivadas, osea dev(x1x2) = dev(x2x1)
double mult_var_crossed_dev_centered(double (*function)(double*), double* x0, double h, double k,int var1, int var2);

// función para calcular derivadas cruzadas (forward) como xy. Pide puntero a función, x0, h (para primera variable), k (para segunda variable)
// número de variables, y qué variables quieres sacar la derivada
double mult_var_crossed_dev_forward(double (*function)(double*), double* x0, double h, double k, int var1, int var2);

// función para calcular derivadas cruzadas (backward) como xy. Pide puntero a función, x0, h (para primera variable), k (para segunda variable)
// número de variables, y qué variables quieres sacar la derivada
double mult_var_crossed_dev_backwards(double (*function)(double*), double* x0, double h, double k, int var1, int var2);

//segunda derivada (centrada) para función multivariable, pide puntero a función que recibe puntero, x0 arreglo de puntos x_i0 y número de variables
double *mult_var_dev2_mid(double (*function)(double*), double* x0, double h, int num_var);

//función para calcular el jacobiano, pide arreglo de punteros a funciones, número de funciones, número de variables de las funciones
//vector de evaluación y h
double **Jacobiano(double (*function_array[])(double*), int num_fun, int num_var, double* x0, double h);

//función para calcular el hessiano de una función, pide puntero a función, número de variables, x0 y h
double **Hessiano(double (*function)(double*), int num_var, double* x0, double h);

//derivada centered para función multivariable, pide puntero a función que recibe puntero, x0 arreglo de puntos x_i0
//número de variables y variable que quieres derivar
double mult_var_dev_centered_index(double (*function)(double*), double* x0, double h, int i);

//void//
//derivada centered (void) para función multivariable, pide puntero a función que recibe puntero, x0 arreglo de puntos x_i0 y número de variables
void *void_mult_var_dev_centered(double (*function)(double*), double* x0, double h, int num_var, double *derivada);

//función (void) para calcular el jacobiano, pide arreglo de punteros a funciones, número de funciones, número de variables de las funciones
//vector de evaluación y h
void **void_Jacobiano(double (*function_array[])(double*), int num_fun, int num_var, double* x0, double h, double **jacobiano);


void **void_Hessiano(double (*function)(double*), int num_var, double* x0, double h, double **hess);

#endif // DERIVACION_H
