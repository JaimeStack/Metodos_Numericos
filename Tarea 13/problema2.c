#include<stdlib.h>
#include<stdio.h>
#include<math.h>
#include "linalg.h"
#include "derivacion.h"
#include "solvers.h"
#include "integracion.h"

double f(double *x){
    return sqrt(1 + pow(x[0], 3));
}

double f_integral(double x){
    return sqrt(1 + pow(x, 3));
}

int main(){
    double a = 0;
    double b = 2;
    double h = 0.2;
    int n = ((b - a) / h) + 1;
    double x0[] = {0, 0};

    double integral = cuad_gauss_n3(f_integral, a, b);
    double **euler = euler_df(f, x0, h, a, b);
    double **Heun = Heun_df(f, x0, h, a, b);
    double **RK4 = RK4_df(f, x0, h, a, b);
    double **Taylor = Taylor2_df(f, x0, h, a, b);


    printf("Integral con cuadratura gaussiana n = 3: %lf\n", integral);
    printf("Euler y(2): %lf\n", euler[n - 1][1]);
    printf("Heun y(2): %lf\n", Heun[n - 1][1]);
    printf("RK4 y(2): %lf\n", RK4[n - 1][1]);
    printf("Taylor y(2): %lf\n", Taylor[n - 1][1]);


    //Imprimir en archivo
    {
    char nombreIntegral[50];
    sprintf(nombreIntegral, "OUT/Problema2_integral.txt");
    FILE *archivo_I = fopen(nombreIntegral, "w");
    fprintf(archivo_I, "%lf", integral);
    fclose(archivo_I);

    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Problema2_euler.txt");
    FILE *archivo = fopen(nombreArchivo, "w");
    fprintf(archivo, "%d %d\n", n, 2);
    for (int i = 0; i < n; i++)
    {
        fprintf(archivo, "%lf\t%lf\n", euler[i][0], euler[i][1]);
    }
    fclose(archivo);

    char nombreArchivo2[50];
    sprintf(nombreArchivo2, "OUT/Problema2_Heun.txt");
    FILE *archivo2 = fopen(nombreArchivo2, "w");
    fprintf(archivo2, "%d %d\n", n, 2);
    for (int i = 0; i < n; i++)
    {
        fprintf(archivo2, "%lf\t%lf\n", Heun[i][0], Heun[i][1]);
    }
    fclose(archivo2);

    char nombreArchivo3[50];
    sprintf(nombreArchivo3, "OUT/Problema2_Taylor.txt");
    FILE *archivo3 = fopen(nombreArchivo3, "w");
    fprintf(archivo3, "%d %d\n", n, 2);
    for (int i = 0; i < n; i++)
    {
        fprintf(archivo3, "%lf\t%lf\n", Taylor[i][0], Taylor[i][1]);
    }
    fclose(archivo3);

    char nombreArchivo4[50];
    sprintf(nombreArchivo4, "OUT/Problema2_RK4.txt");
    FILE *archivo4 = fopen(nombreArchivo4, "w");
    fprintf(archivo4, "%d %d\n", n, 2);
    for (int i = 0; i < n; i++)
    {
        fprintf(archivo4, "%lf\t%lf\n", RK4[i][0], RK4[i][1]);
    }
    fclose(archivo4);
    }


    freeMatrix(euler, n);
    freeMatrix(Heun, n);
    freeMatrix(RK4, n);
    freeMatrix(Taylor, n);
    return 0;
}