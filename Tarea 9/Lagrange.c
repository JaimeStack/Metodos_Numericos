/*
Fecha: Octubre 2023
Alumno: Jaime Alejandro Stack Sánchez
Materia: Métodos Numéricos
Descripción del programa: función para calcular la evaluación del polinomio de lagrange
jaime.stack@cimat.mx
*/
#include<stdlib.h>
#include<math.h>
#include<stdio.h>
#include "linalg.h"

double lagrange_polynom(double *y, double *x, int n, double z){

    double l;
    double valor = 0;
    for(int i = 0; i <= n; i++){
        l = y[i];
        for(int j = 0; j <= n; j++){
            if(i != j){
                // if(fabs(x[i] - x[j]) <= 22044604925031308085e-14){
                //     printf("División entre 0 en lagrange\n");
                //     exit(1);
                // }
                l *= ((z - x[j]) / (x[i] - x[j]));
            }
        }
        valor += l;
    }
    return valor;
}

int main(int argc, char *argv[]){

    if(argc != 5){
        printf("Favor de ingresar n y z como bandera, además de 2 archivos de texto en formato vector con las x's y las f(x)'s\n");
    }

    int n = atoi(argv[1]);
    double z = atof(argv[2]);

    int renglonesx, columnasx;
    int renglonesy, columnasy;

    double *x = readVector((char *)argv[3], &renglonesx, &columnasx);
    double *y = readVector((char *)argv[4], &renglonesy, &columnasy);

    if((renglonesx != renglonesy)  || (columnasx != columnasy)){
        printf("Las dimensiones de los vectores x, y no coinciden\n");
        exit(1);
    }

    if(renglonesx < n){
        printf("No hay suficientes puntos para el n dado\n");
        exit(1);
    }

    double result = lagrange_polynom(y, x, n, z);

    // double real = exp(z);
    // double error = fabs(real - result) / fabs(real);

    printf("El resultado del polinomio de lagrangre en z = %lf es: %lf\n", z, result);
    // printf("Con error absoluto de: %lf\n", error);



    {
    //Imprimir en archivo

    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Lagrange_n=%d_z=%lf", n, z);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL)
    {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        exit(1);
    }

    fprintf(archivo, "El resultado del polinomio de lagrangre en z = %lf es: %lf\n", z, result);
    // fprintf(archivo, "El error absoluto es: %lf", error);
    fclose(archivo);
    }
    //terminamos de imprimir

    free(x);
    free(y);
    return 0;

}