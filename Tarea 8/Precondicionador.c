#include<stdlib.h>
#include<stdio.h>
#include<math.h>
#include "linalg.h"
#include "solvers.h"

double *GradienteConjugado(double **matriz, double *b, int dim){

    double *rk = (double*)malloc(dim * sizeof(double));
    double *zk = (double*)malloc(dim * sizeof(double));
    double *pk = (double*)malloc(dim * sizeof(double));
    double *x = (double*)calloc(dim, sizeof(double));
    double alpha;
    double beta;
    double num;
    double denom;
    double denom2;
    double tol = 1e-10;
    int k = 0;
    int itermax = 1000;
    double *w;
    double *M = (double*)calloc(dim, sizeof(double));
    double *bnuevo = (double*)malloc(dim * sizeof(double));

    for(int i = 0; i < dim; i++){
        if(matriz[i][i] == 0){
            printf("Matriz no puede ser condicionada por tener 0's en la diagonal\n");
            exit(1);
        }
        M[i] = matriz[i][i];
    }

    for(int i = 0; i < dim; i++){
        bnuevo[i] = b[i] / M[i];
    }

    for(int i = 0; i < dim; i++){
        rk[i] = b[i];
        zk[i] = bnuevo[i];
        pk[i] = bnuevo[i];
    }
    while(k < itermax){
        
        w = multiplyMV(matriz, dim, dim, pk);

        num = multiplyVV(rk, zk, dim);
        denom = multiplyVV(pk, w, dim);
        denom2 = multiplyVV(rk, zk, dim);

        if(denom <= 2.22044604925031308085e-16){
            printf("división entre 0\n");
            exit(1);
        }

        alpha = num / denom;

        for(int i = 0; i < dim; i++){
            x[i] = x[i] + alpha * pk[i];
            rk[i] = rk[i] - alpha * w[i];
            zk[i] = rk[i] / M[i];
        }

        num = multiplyVV(rk, zk, dim);

        if(denom2 <= 2.22044604925031308085e-16){
            printf("división entre 0\n");
            exit(1);
        }

        beta = num / denom2;

        for(int i = 0; i < dim; i++){
            pk[i] = zk[i] + beta * pk[i];
        }

        free(w);

        if(vectorNomr(rk, dim) <= tol) break;
        k++;
    }

    if( k >= itermax)printf("El método falló después de %d iteraciones\n", k);
    printf("Número de repeticiones %d de %d\n", k, itermax);

    free(pk);
    free(rk);
    return x;
}

int main(int argc, char *argv[]){

    if (argc != 3)
    {
        printf("Favor de ingresar la matriz y vector como bandera\n");
        return 1;
    }

    int renglones, columnas;
    double **matriz = readMatrix((char *)argv[1], &renglones, &columnas);
   
    int renvec, colvec;
    double *b = readVector((char*)argv[2], &renvec, &colvec);

    double *x = GradienteConjugado(matriz, b, renglones);
    double *r = multiplyMV(matriz, renglones, columnas, x);

    // Escribamos en el documento
    {
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Precon_n=%d", renglones);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL)
    {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        exit(1);
    }
    fprintf(archivo, "Vector solución\n");
    for(int i = 0; i < renglones; i++){
        fprintf(archivo, "%lf\n", x[i]);
    }

    fprintf(archivo, "Ax - b\n");
    for(int i = 0; i < renglones; i++){
        fprintf(archivo, "%lf\n", r[i] - b[i]);
    }
    fclose(archivo);
    }
    // termino de escribir en el documento

    freeMatrix(matriz, renglones, columnas);
    free(x);
    free(b);
    return 0;
}