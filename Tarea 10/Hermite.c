/*
Fecha: Octubre 2023
Alumno: Jaime Alejandro Stack Sánchez
Materia: Métodos Numéricos
Descripción del programa: función para calcular la evaluación del polinomio de Hermite
jaime.stack@cimat.mx
*/
#include<stdlib.h>
#include<math.h>
#include<stdio.h>
#include "linalg.h"

double **Hermite_Coeff(double *x, double *f, double *df, int n){
    double *z = (double*)calloc(2*(n+1), sizeof(double));
    double **Q = createMatrix0s(2*(n+1), 2*(n+1));

    for(int i = 0; i <= n; i++){
        z[2*i] = x[i];
        z[2*i + 1] = x[i];
        Q[2*i][0] = f[i];
        Q[2*i + 1][0] = f[i];
        Q[2*i + 1][1] = df[i];

        if( i!= 0){
            Q[2*i][1] = (Q[2*i][0] - Q[2*i - 1][0]) / (z[2*i] - z[2*i - 1]);
        }
    }
    
    int m = 2*(n+1);
    for(int i = 2; i < m; i++){
        for(int j = 2; j <= i; j++){
            Q[i][j] = (Q[i][j - 1] - Q[i - 1][j - 1]) / (z[i] - z[i - j]);
        }
    }
    free(z);
    return Q;
}

double Hermite_evaluation(double *x, double z, double **Q, double n){
    double result = 0;
    result = Q[0][0];
    int m = 2*n;
    double aux = z - x[0];
    int index;

    for(int i = 1; i < m; i++){
        index = i / 2;
        result += (Q[i][i] * aux);
        aux *= (z - x[index]);
    }

    return result;
}

int main(int argc, char *argv[]){

    if(argc != 6){
        printf("Favor de ingresar n-1 y z como bandera, además de 3 archivos de texto en formato vector con las x's, las f(x)'s y las f'(x)'s\n");
    }

    int n = atoi(argv[1]);
    double z = atof(argv[2]);

    int renglonesx, columnasx;
    int renglonesf, columnasf;
    int renglonesdf, columnasdf;


    double *x = readVector((char *)argv[3], &renglonesx, &columnasx);
    double *f = readVector((char *)argv[4], &renglonesf, &columnasf);
    double *df = readVector((char *)argv[5], &renglonesdf, &columnasdf);


    if((renglonesx != renglonesf)  || (columnasx != columnasf)){
        printf("Las dimensiones de los vectores x, y no coinciden\n");
        exit(1);
    }

    if(renglonesx < n){
        printf("No hay suficientes puntos para el n dado\n");
        exit(1);
    }

    double **Q = Hermite_Coeff(x,f, df, n);
    printMatrix(Q, 2*(n+1), 2*(n+1));
    double result = Hermite_evaluation(x, z, Q, n);

    double real = sin(z);
    double error = fabs(real - result) / fabs(real);






    printf("El resultado de interpolar en %lf es: %lf\n", z, result);
    printf("Con error absoluto de: %lf\n", error);

    // double real = exp(z);
    // double error = fabs(real - result) / fabs(real);

    // printf("El resultado del polinomio de lagrangre en z = %lf es: %lf\n", z, result);
    // printf("Con error absoluto de: %lf\n", error);



    {
    // Imprimir en archivo

    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Herminte_n=%d_z=%lf", n, z);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL)
    {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        exit(1);
    }

    fprintf(archivo, "El resultado del polinomio de Hermite en z = %lf es: %lf\n", z, result);
    fprintf(archivo, "Con error absoluto de: %lf\n", error);
    fclose(archivo);
    }
    //terminamos de imprimir

    free(x);
    free(f);
    free(df);
    freeMatrix(Q, 2*n + 1, 2*n +1);
    return 0;

}