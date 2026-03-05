#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "linalg.h"


//derivada hacia adelante pide apuntador a función, x0 y h
double dev_forward(double (*function)(double), double x0, double h){
    return (function(x0 + h) - function(x0)) / h;
}

//derivada hacia atrás pide apuntador a función, x0 y h
double dev_backwards(double (*function)(double), double x0, double h){
    return (function(x0) - function(x0 - h)) / h;
}

//derivada centrada pide apuntador a función, x0 y h
double dev_centered(double (*function)(double), double x0, double h){
    return (function(x0 + h) - function(x0 - h)) / (2*h);
}

//derivada three point end point pide apuntador a función, x0 y h
double dev_three_end(double (*function)(double), double x0, double h){
    return (1/(2*h)) * (-3*function(x0) + 4*function(x0 + h) - function(x0 + 2*h));
}

//derivada three point mid point es la misma que la centrada xd no la programaŕe 

//derivada five point mid point pide pide apuntador a función, x0 y h
double dev_five_mid(double (*function)(double), double x0, double h){
    return (1/(12*h)) * (function(x0 - 2*h) - 8*function(x0 - h) + 8*function(x0 + h) - function(x0 + 2*h));
}

//derivada five point end point pide pide apuntador a función, x0 y h
double dev_five_end(double (*function)(double), double x0, double h){
    return (1/(12*h)) * (-25*function(x0) + 48*function(x0 + h) - 36*function(x0 + 2*h) + 16*function(x0 + 3*h) - 3*function(x0 + 4*h));
}

//segunda derivada mid point formula pide pide pide apuntador a función, x0 y h
double dev2_mid(double (*function)(double), double x0, double h){
    return (1/pow(h, 2)) * (function(x0 - h) - 2*function(x0) + function(x0 + h));
}

//llama a todos los métodos de derivación y los imprime en consola
void Deriva_Esto(double (*function)(double), double x0, double h){
    printf("Las derivadas de su función en x0 = %lf, con h = %lf son:\n", x0, h);
    printf("Primeras derivadas: \n");
    printf("Hacia adelante: %lf\n", dev_forward(function, x0, h));
    printf("Hacia atrás: %lf\n", dev_backwards(function, x0, h));
    printf("Hacia centrada (three point mid point): %lf\n", dev_centered(function, x0, h));
    printf("Hacia three point end point: %lf\n", dev_three_end(function, x0, h));
    printf("Hacia five point mid point: %lf\n", dev_five_mid(function, x0, h));
    printf("Hacia five point end point: %lf\n", dev_five_end(function, x0, h));
    printf("La segunda derivada es: %lf\n", dev2_mid(function, x0, h));
}

//llama a todos los métodos de derivación y los imprime en archivo 
void Deriva_Esto_to_file(double (*function)(double), double x0, double h, FILE *archivo){
    fprintf(archivo, "Las derivadas de su función en x0 = %lf, con h = %lf son:\n", x0, h);
    fprintf(archivo, "Primeras derivadas: \n");
    fprintf(archivo, "Hacia adelante: %lf\n", dev_forward(function, x0, h));
    fprintf(archivo, "Hacia atrás: %lf\n", dev_backwards(function, x0, h));
    fprintf(archivo, "Hacia centrada (three point mid point): %lf\n", dev_centered(function, x0, h));
    fprintf(archivo, "Hacia three point end point: %lf\n", dev_three_end(function, x0, h));
    fprintf(archivo, "Hacia five point mid point: %lf\n", dev_five_mid(function, x0, h));
    fprintf(archivo, "Hacia five point end point: %lf\n", dev_five_end(function, x0, h));
    fprintf(archivo, "La segunda derivada es: %lf\n", dev2_mid(function, x0, h));
}




/*
/////////////////////////////////////////////////////////////////////////////
/////////////////////////Para múltiples variables/////////////////////////// 
///////////////////////////////////////////////////////////////////////////
*/
//derivada forward para función multivariable, pide puntero a función que recibe puntero, x0 arreglo de puntos x_i0 y número de variables
double *mult_var_dev_forward(double (*function)(double*), double* x0, double h, int num_var){
    double *derivada = (double*)calloc(num_var, sizeof(double));
    double original;

    for(int i = 0; i < num_var; i++){
        derivada[i] -= function(x0);
        original = x0[i];
        x0[i] += h;
        derivada[i] += function(x0);
        derivada[i] /= h;
        x0[i] = original;
    }

    return derivada;
}

//derivada backwards para función multivariable, pide puntero a función que recibe puntero, x0 arreglo de puntos x_i0 y número de variables
double *mult_var_dev_backwards(double (*function)(double*), double* x0, double h, int num_var){
    double *derivada = (double*)calloc(num_var, sizeof(double));
    double original;

    for(int i = 0; i < num_var; i++){
        derivada[i] += function(x0);
        original = x0[i];
        x0[i] -= h;
        derivada[i] -= function(x0);
        derivada[i] /= h;
        x0[i] = original;
    }

    return derivada;
}

//derivada centered para función multivariable, pide puntero a función que recibe puntero, x0 arreglo de puntos x_i0 y número de variables
double *mult_var_dev_centered(double (*function)(double*), double* x0, double h, int num_var){
    double *derivada = (double*)calloc(num_var, sizeof(double));
    double original;

    for(int i = 0; i < num_var; i++){
        original = x0[i];
        x0[i] -= h;
        derivada[i] -= function(x0);
        x0[i] = original;
        x0[i] += h;
        derivada[i] += function(x0);
        derivada[i] /= 2*h;
        x0[i] = original;

    }

    return derivada;
}

// función para calcular derivadas cruzadas (centradas) como xy. Pide puntero a función, x0, h (para primera variable), k (para segunda variable)
// número de variables, y qué variables quieres sacar la derivada
// asume simetría de las derivadas, osea dev(x1x2) = dev(x2x1)
double mult_var_crossed_dev_centered(double (*function)(double*), double* x0, double h, double k, int var1, int var2){

    double original_1 = x0[var1];
    double original_2 = x0[var2];
    double result = 0;

    x0[var1] += h;
    x0[var2] += k;

    result += function(x0);

    x0[var1] = original_1 - h;
    x0[var2] = original_2 - k;

    result += function(x0);

    x0[var1] = original_1 + h;
    result -= function(x0);
    
    x0[var1] = original_1 - h;
    x0[var2] = original_2 + k;
    result -= function(x0);

    result /= (4*h*k);

    x0[var1] = original_1;
    x0[var2] = original_2;


    return result;
}

// función para calcular derivadas cruzadas (forward) como xy. Pide puntero a función, x0, h (para primera variable), k (para segunda variable)
// número de variables, y qué variables quieres sacar la derivada
double mult_var_crossed_dev_forward(double (*function)(double*), double* x0, double h, double k, int var1, int var2){

    double original_1 = x0[var1];
    double original_2 = x0[var2];
    double result = 0;
    result += function(x0);

    x0[var1] += h;
    x0[var2] += k;

    result += function(x0);

    x0[var2] = original_2;
    result -= function(x0);

    x0[var2] += k;
    x0[var1] = original_1;
    result -= function(x0);

    x0[var2] = original_2;

    result /= (h*k);

    return result;
}

// función para calcular derivadas cruzadas (backward) como xy. Pide puntero a función, x0, h (para primera variable), k (para segunda variable)
// número de variables, y qué variables quieres sacar la derivada
double mult_var_crossed_dev_backwards(double (*function)(double*), double* x0, double h, double k, int var1, int var2){

    double original_1 = x0[var1];
    double original_2 = x0[var2];
    double result = 0;
    result += function(x0);

    x0[var1] -= h;
    x0[var2] -= k;

    result += function(x0);

    x0[var2] = original_2;
    result -= function(x0);

    x0[var2] -= k;
    x0[var1] = original_1;
    result -= function(x0);

    x0[var2] = original_2;

    result /= (h*k);

    return result;
}

//segunda derivada (centrada) para función multivariable, pide puntero a función que recibe puntero, x0 arreglo de puntos x_i0 y número de variables
double *mult_var_dev2_mid(double (*function)(double*), double* x0, double h, int num_var){
    double *derivada = (double*)calloc(num_var, sizeof(double));
    double original;

    for(int i = 0; i < num_var; i++){
        derivada[i] -= 2*function(x0);
        original = x0[i];
        x0[i] += h;
        derivada[i] += function(x0);
        x0[i] = original - h;
        derivada[i] += function(x0);
        x0[i] = original;
        derivada[i] /= pow(h, 2);
        x0[i] = original;
    }

    return derivada;
}


//función para calcular el jacobiano, pide arreglo de punteros a funciones, número de funciones, número de variables de las funciones
//vector de evaluación y h
double **Jacobiano(double (*function_array[])(double*), int num_fun, int num_var, double* x0, double h){
    double** jacobiano = (double**)calloc(num_fun, sizeof(double*));

    for(int i = 0; i < num_fun; i++){
        jacobiano[i] = mult_var_dev_centered(function_array[i], x0, h, num_var);
    }

    return jacobiano;
}

//función para calcular el hessiano de una función, pide puntero a función, número de variables, x0 y h
double **Hessiano(double (*function)(double*), int num_var, double* x0, double h){
    double** hess = createMatrix0s(num_var, num_var);
    double* diagonal = mult_var_dev2_mid(function, x0, h, num_var);

    for(int i = 0; i < num_var; i++){
        hess[i][i] = diagonal[i];
        for(int j = 0; j < num_var; j++){
            if(i != j){
                hess[i][j] = mult_var_crossed_dev_centered(function, x0, h, h, i, j);
            }
        }
    }
    free(diagonal);
    return hess;
}



//derivada centered para función multivariable, pide puntero a función que recibe puntero, x0 arreglo de puntos x_i0
//número de variables y variable que quieres derivar
double mult_var_dev_centered_index(double (*function)(double*), double* x0, double h, int i){
    double derivada = 0;
    double original;


    original = x0[i];
    x0[i] -= h;
    derivada -= function(x0);
    x0[i] = original;
    x0[i] += h;
    derivada += function(x0);
    derivada /= 2*h;
    x0[i] = original;
    return derivada;
}

///////////////////////////////////void/////////////////////////////////////
//derivada centered (void) para función multivariable, pide puntero a función que recibe puntero, x0 arreglo de puntos x_i0 y número de variables
void *void_mult_var_dev_centered(double (*function)(double*), double* x0, double h, int num_var, double *derivada){
    double original;

    for(int i = 0; i < num_var; i++){
        derivada[i] = 0.0;
        original = x0[i];
        x0[i] -= h;
        derivada[i] -= function(x0);
        x0[i] = original;
        x0[i] += h;
        derivada[i] += function(x0);
        derivada[i] /= 2*h;
        x0[i] = original;

    }
}


//función (void) para calcular el jacobiano, pide arreglo de punteros a funciones, número de funciones, número de variables de las funciones
//vector de evaluación y h
void **void_Jacobiano(double (*function_array[])(double*), int num_fun, int num_var, double* x0, double h, double **jacobiano){
    for(int i = 0; i < num_fun; i++){
        void_mult_var_dev_centered(function_array[i], x0, h, num_var, jacobiano[i]);
    }
}



//segunda derivada (centrada) para función multivariable, pide puntero a función que recibe puntero, x0 arreglo de puntos x_i0 y número de variables
void void_mult_var_dev2_mid(double (*function)(double*), double* x0, double h, int num_var, double *derivada){
    // double *derivada = (double*)calloc(num_var, sizeof(double));
    double original;

    for(int i = 0; i < num_var; i++){
        derivada[i] -= 2*function(x0);
        original = x0[i];
        x0[i] += h;
        derivada[i] += function(x0);
        x0[i] = original - h;
        derivada[i] += function(x0);
        x0[i] = original;
        derivada[i] /= pow(h, 2);
        x0[i] = original;
    }

}


//función para calcular el hessiano de una función, pide puntero a función, número de variables, x0 y h
void **void_Hessiano(double (*function)(double*), int num_var, double* x0, double h, double **hess){
    // double** hess = createMatrix0s(num_var, num_var);
    double* diagonal = mult_var_dev2_mid(function, x0, h, num_var);

    for(int i = 0; i < num_var; i++){
        hess[i][i] = diagonal[i];
        for(int j = 0; j < num_var; j++){
            if(i != j){
                hess[i][j] = mult_var_crossed_dev_centered(function, x0, h, h, i, j);
            }
        }
    }
    free(diagonal);
}