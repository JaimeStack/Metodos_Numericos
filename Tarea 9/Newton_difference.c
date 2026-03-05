/*
Fecha: Octubre 2023
Alumno: Jaime Alejandro Stack Sánchez
Materia: Métodos Numéricos
Descripción del programa: función para calcular la evaluación del polinomio de newton por el método de diferencias divididas
jaime.stack@cimat.mx
*/
#include<stdlib.h>
#include<math.h>
#include<stdio.h>
#include "linalg.h"

//Usamos esta función para calcular F, de F nos interesan las entradas F[i][i]
double **Newton_divided_difference(double *x, double *fx, int n){
    double **F = createMatrix0s(n+1, n+1);

    for(int i = 0; i <=n; i++){
        F[i][0] = fx[i];
    }

    for(int i = 1; i <=n; i++){
        for(int j = 1; j <= n; j++){
            F[i][j] = ( F[i][j - 1] - F[i - 1][j - 1] ) / (x[i] - x[i - j]);
        }
    }

    return F;
}

//Esta función calcula el P(x) utilizando F
double Newton_divided_difference_Pn(double *x, double **F, int n, double z){

    double Pn = F[0][0];
    double mult = 1;

    for(int i = 1; i <=n ; i++){
        mult = 1;
        for(int j = 0; j < i; j++){
            mult *= (z - x[j]);
        }

        Pn += (F[i][i] * mult);
    }

    return Pn;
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

    double **F = Newton_divided_difference(x, y, n);
    double Pn = Newton_divided_difference_Pn(x, F, n, z);

    printf("La matriz F generada es: \n");
    printMatrix(F, n+1, n+1);
    printf("El resultado de evaluar en z = %lf es: %lf\n", z, Pn);
    double real = exp(z);
    double error = fabs(real - Pn) / fabs(real);
    printf("El error absoluto es: %lf\n", error);

    // Imprimir en archivo
    {
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Newton_n=%d_z=%lf", n, z);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL)
    {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        exit(1);
    }
    fprintf(archivo, "La matriz F generada es: \n");
    for(int i = 0; i <= n; i++){
        for(int j = 0; j <= n; j++){
            fprintf(archivo, "%lf ", F[i][j]);
        }
        fprintf(archivo, "\n");
    }
    fprintf(archivo, "El error absoluto es: %lf", error);
    fclose(archivo);
    }
    //terminamos de imprimir

    free(x);
    free(y);
    freeMatrix(F, n+1, n+1);
    return 0;

}
