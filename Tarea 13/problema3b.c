#include<stdlib.h>
#include<stdio.h>
#include<math.h>
#include "linalg.h"
#include "derivacion.h"
#include "solvers.h"
#include "integracion.h"

double fun1(double *x){
    return 0.4*x[1] - 0.018*x[1]*x[2];
}
double fun2(double *x){
    return -0.8*x[2] + 0.023*x[1]*x[2];
}

int main(){
    double (*function_array[])(double*) = {fun1, fun2};
    double x0[] = {0.0, 30.0, 4.0};
    double h = 0.01;
    double a = 0.0;
    double b = 25.0;
    int n = ((b - a) / h) + 1;
    int num_var = 3; 

    double **euler = euler_df_vec(function_array, x0, h, a, b, num_var);
    double **RK4 = RK4_df_vec(function_array, x0, h, a, b, num_var);
    double **Heun = Heun_df_vec(function_array, x0, h, a, b, num_var);
    double **Taylor2 = Taylor2_df_vec(function_array, x0, h, a, b, num_var);

    printf("10 primero puntos de euler: \n");
    printMatrix(euler, 10, num_var);
    printf("10 primero puntos de Haun: \n");
    printMatrix(Heun, 10, num_var);
    printf("10 primero puntos de Taylor: \n");
    printMatrix(Taylor2, 10, num_var);
    printf("10 primero puntos de RK4: \n");
    printMatrix(RK4, 10, num_var);

    //Imprimir en archivo
    {
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Problema3b_euler.txt");
    FILE *archivo = fopen(nombreArchivo, "w");
    fprintf(archivo, "%d %d\n", n, num_var);
    for (int i = 0; i < n; i++)
    {
        for(int j = 0; j < num_var; j++){
            fprintf(archivo, "%lf ", euler[i][j]);
        }
        fprintf(archivo,"\n");
    }
    fclose(archivo);

    char nombreArchivo2[50];
    sprintf(nombreArchivo2, "OUT/Problema3b_Heun.txt");
    FILE *archivo2 = fopen(nombreArchivo2, "w");
    fprintf(archivo2, "%d %d\n", n, num_var);
    for (int i = 0; i < n; i++)
    {
        for(int j = 0; j < num_var; j++){
            fprintf(archivo, "%lf ", Heun[i][j]);
        }
        fprintf(archivo,"\n");
    }
    fclose(archivo2);

    char nombreArchivo3[50];
    sprintf(nombreArchivo3, "OUT/Problema3b_Taylor.txt");
    FILE *archivo3 = fopen(nombreArchivo3, "w");
    fprintf(archivo3, "%d %d\n", n, num_var);
    for (int i = 0; i < n; i++)
    {
        for(int j = 0; j < num_var; j++){
            fprintf(archivo, "%lf ", Taylor2[i][j]);
        }
        fprintf(archivo,"\n");
    }
    fclose(archivo3);

    char nombreArchivo4[50];
    sprintf(nombreArchivo4, "OUT/Problema3b_RK4.txt");
    FILE *archivo4 = fopen(nombreArchivo4, "w");
    fprintf(archivo4, "%d %d\n", n, num_var);
    for (int i = 0; i < n; i++)
    {
        for(int j = 0; j < num_var; j++){
            fprintf(archivo, "%lf ", RK4[i][j]);
        }
        fprintf(archivo,"\n");
    }
    }

    freeMatrix(euler, n);
    freeMatrix(RK4, n);
    freeMatrix(Heun, n);
    freeMatrix(Taylor2, n);
    return 0;
}