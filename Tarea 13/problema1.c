#include<stdlib.h>
#include<stdio.h>
#include<math.h>
#include "linalg.h"
#include "derivacion.h"
#include "solvers.h"

double f1(double*x){
    return x[1];
}

int main(){
    double x0[] = {0, 1};
    double a = 0;
    double b = 4;
    double h = 0.05;
    int n = ((b - a) / h) + 1;

    double **euler = euler_df(f1, x0, h, a, b);
    double **Heun = Heun_df(f1, x0, h, a, b);
    double **Taylor2 = Taylor2_df(f1, x0, h, a, b);
    double **RK4 = RK4_df(f1, x0, h, a, b);

    printf("10 primero puntos de euler: \n");
    printMatrix(euler, 10, 2);
    printf("10 primero puntos de Haun: \n");
    printMatrix(Heun, 10, 2);
    printf("10 primero puntos de Taylor: \n");
    printMatrix(Taylor2, 10, 2);
    printf("10 primero puntos de RK4: \n");
    printMatrix(RK4, 10, 2);



    //Imprimir en archivo
    {
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Problema1_euler.txt");
    FILE *archivo = fopen(nombreArchivo, "w");
    fprintf(archivo, "%d %d\n", n, 2);
    for (int i = 0; i < n; i++)
    {
        fprintf(archivo, "%lf %lf\n", euler[i][0], euler[i][1]);
    }
    fclose(archivo);

    char nombreArchivo2[50];
    sprintf(nombreArchivo2, "OUT/Problema1_Heun.txt");
    FILE *archivo2 = fopen(nombreArchivo2, "w");
    fprintf(archivo2, "%d %d\n", n, 2);
    for (int i = 0; i < n; i++)
    {
        fprintf(archivo2, "%lf %lf\n", Heun[i][0], Heun[i][1]);
    }
    fclose(archivo2);

    char nombreArchivo3[50];
    sprintf(nombreArchivo3, "OUT/Problema1_Taylor.txt");
    FILE *archivo3 = fopen(nombreArchivo3, "w");
    fprintf(archivo3, "%d %d\n", n, 2);
    for (int i = 0; i < n; i++)
    {
        fprintf(archivo3, "%lf %lf\n", Taylor2[i][0], Taylor2[i][1]);
    }
    fclose(archivo3);

    char nombreArchivo4[50];
    sprintf(nombreArchivo4, "OUT/Problema1_RK4.txt");
    FILE *archivo4 = fopen(nombreArchivo4, "w");
    fprintf(archivo4, "%d %d\n", n, 2);
    for (int i = 0; i < n; i++)
    {
        fprintf(archivo4, "%lf %lf\n", RK4[i][0], RK4[i][1]);
    }
    fclose(archivo4);
    }


    freeMatrix(euler, n);
    freeMatrix(Heun, n);
    freeMatrix(Taylor2, n);
    freeMatrix(RK4, n);

    return 0; 
}