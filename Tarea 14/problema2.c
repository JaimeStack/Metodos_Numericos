#include<stdlib.h>
#include<stdio.h>
#include<math.h>
#include "linalg.h"
#include "solvers.h"

double u0(double x){
    return 4.0*x - 4.0*pow(x, 2);
}

double** theta_method_dirichlet(double theta, double t0, double tn, double x0, double xn, double h, double k, double c){
    int n = (xn - x0)/h - 1; //cantidad de pasos 
    int nt = (tn - t0)/k + 1; //cantidad de iteraciones (tiempo)
    double **B = createMatrix0s(n, n);
    double **BI = createMatrix0s(n, n);
    double **BD = createMatrix0s(n, n);
    double lambda = k*c/pow(h, 2);
    double **resultado = createMatrix0s(nt, n);

    for(int i = 0; i < n; i++){
        resultado[0][i] = u0(x0 + i*h);
    }

    //Creemos la matriz B
    for(int i = 0; i < n; i++){
        B[i][i] = 2.0;
        if(i != 0){
            B[i][i - 1] = -1.0;
        }
        if(i != n - 1){
            B[i][i + 1] = -1.0;
        }        
    }
    // printMatrix(B, n, n);

    //Creemso la matriz (I + theta lambda B)
    for(int i = 0; i < n; i++){
        for(int j = 0; j < n; j++){
            BI[i][j] = lambda*theta*B[i][j];
        }
        BI[i][i] += 1.0;
    }

    //creemos la matriz ( I - (1 - theta)lambda B )
    for(int i = 0; i < n; i++){
        for(int j = 0; j < n; j++){
            BD[i][j] = -1.0*(1.0 - theta)*lambda*B[i][j];
        }
        BD[i][i] += 1.0;
    }

    freeMatrix(B, n);

    //Hay que invertir BD
    invertMatrixInPlace(BD, n);

    //ahora hay que multiplicar BI*BD para tener un sistema de ecuaciones 
    double **matrix = multiplyMM(BD, n, n, BI, n, n);
    freeMatrix(BI, n);
    freeMatrix(BD, n);

    //Para resolver rápidamente el sistema vamos a hacer factorización LU en la misma matriz
    FactorizacionLU(matrix, n);

    for(int i = 1; i < nt; i++){
        //resolvemos el sistema
        double *v = SolLU(matrix, resultado[i - 1], n);
        // printVector(resultado[i], n);
        copyVector(v, resultado[i], n);
        free(v);
    }


    freeMatrix(matrix, n);
    return resultado;
}

int main(){
    double theta = 0.5;
    double t0 = 0.0;
    double tn = 0.4;
    double x0 = 0.0;
    double xn = 1.0;
    double h = 0.01;
    double k = 0.01;
    int n = (xn - x0)/h - 1; //cantidad de pasos 
    int nt = (tn - t0)/k + 1; //cantidad de iteraciones (tiempo)
    printf("Entrando a método\n");
    double **result = theta_method_dirichlet(theta, t0, tn, x0, xn, h, k, 1.0);
    printf("Saliendo de método\n");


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
        fprintf(archivo, "%d %d\n", nt, n);
        for(int i = 0; i < nt; i++){
            for(int j = 0; j < n; j++){
                fprintf(archivo, "%lf ", result[i][j]);
            }
            fprintf(archivo, "\n");
        }
        
        fclose(archivo);
    }




    freeMatrix(result, nt);

    return 0;

}