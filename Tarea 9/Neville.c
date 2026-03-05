/*
Fecha: Octubre 2023
Alumno: Jaime Alejandro Stack Sánchez
Materia: Métodos Numéricos
Descripción del programa: función para calcular la evaluación del polinomio de Neville
jaime.stack@cimat.mx
*/
#include<stdlib.h>
#include<math.h>
#include<stdio.h>
#include "linalg.h"

double** Neville_polynom(double *x, double *fx, int n, double z){

    double **Q = createMatrix0s(n+1, n+1);

    for(int i = 0; i <= n; i++){
        Q[i][0] = fx[i];
    }

    for(int i = 1; i <=n ; i++){
        for(int j = 1; j <= i; j++){
            Q[i][j] = ( (z - x[i - j]) * Q[i][j - 1] - (z - x[i]) * Q[i - 1][j - 1]) / (x[i] - x[i - j]);
        }
    }

    return Q;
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

    double **Q = Neville_polynom(x, y, n, z);

    printf("La matriz Q generada es: \n");
    printMatrix(Q, n+1, n+1);

    double real = exp(z);
    double error = fabs(real - Q[n][n]) / fabs(real);
    printf("El resultado del polinomio de Neville en z = %lf es: %lf\n", z, Q[n][n]);
    printf("El error absoluto es: %lf\n", error);
    // Imprimir en archivo
    {
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Neville_n=%d_z=%lf", n, z);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL)
    {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        exit(1);
    }
    fprintf(archivo, "La tabla con los polinomios de Neville generada es: \n");
    for(int i = 0; i <= n; i++){
        for(int j = 0; j <= n; j++){
            fprintf(archivo, "%lf ", Q[i][j]);
        }
        fprintf(archivo, "\n");
    }
    fprintf(archivo, "El error absoluto es: %lf", error);

    fclose(archivo);
    }
    //terminamos de imprimir

    free(x);
    free(y);
    freeMatrix(Q, n+1, n+1);
    return 0;

}