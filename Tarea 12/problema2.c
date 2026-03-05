#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "derivacion.h"
#include "linalg.h"

double fun_1(double *x){
    return 3*x[0] - cos(x[1]*x[2]) - 0.5;
}

double fun_2(double *x){
    return pow(x[0], 2) - 81*pow(x[1] + 0.1, 2) + sin(x[2]) + 1.06;
}

double fun_3(double *x){
    return exp(-1.0*x[0]*x[1]) + 20*x[2] + (10.0*3.14159265359 - 3.0) / 3.0;
}

double fun_hess(double *x){
    return pow(x[0] + x[1] - 3, 2) + pow(pow(x[0], 2) + pow(x[1], 2) - 9, 2); 
}

int main(){
    double x0[] = {0.1, 0.1, -0.1};
    int num_fun = 3;
    int num_var = 3;
    double h = 1e-3;
    double (*function_array[])(double*) = {fun_1, fun_2, fun_3};

    double **jacobiano = Jacobiano(function_array, num_fun, num_var, x0, h);

    printMatrix(jacobiano, num_fun, num_var);

    double x_hess[] = {0.0, 0.0};
    int num_var_hess = 2;

    double **hess = Hessiano(fun_hess, num_var_hess, x_hess, h);
    printMatrix(hess, num_var_hess, num_var_hess);

    //Imprimamos en un archivo
    {
        char nombreArchivo[50];
        sprintf(nombreArchivo, "OUT/problema2.txt");
        FILE *archivo = fopen(nombreArchivo, "w");
        if (archivo == NULL)
        {
            fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
            exit(1);
        }
        fprintf(archivo, "El Jacobiano del sistema de ecuaciones en el punto (");
        for(int i = 0; i < num_var-1; i++){
            fprintf(archivo, "%lf,", x0[i]);
        }
        fprintf(archivo, "%lf) es:\n", x0[num_var - 1]);
        for(int i = 0; i < num_fun; i++){
            for(int j = 0; j < num_var; j++){
                fprintf(archivo, "%lf ", jacobiano[i][j]);
            }
            fprintf(archivo, "\n");
        }
        fprintf(archivo, "\n");
        
        fprintf(archivo, "El Hessiano de la función en el punto (");
        for(int i = 0; i < num_var_hess-1; i++){
            fprintf(archivo, "%lf,", x_hess[i]);
        }
        fprintf(archivo, "%lf) es:\n", x_hess[num_var_hess - 1]);
        for(int i = 0; i < num_var_hess; i++){
            for(int j = 0; j < num_var_hess; j++){
                fprintf(archivo, "%lf ", hess[i][j]);
            }
            fprintf(archivo, "\n");
        }
        
        fclose(archivo);
    }



    freeMatrix(jacobiano, num_fun, num_var);
    freeMatrix(hess, num_var_hess, num_var_hess);

    return 0;
}