#include <stdio.h>
#include <stdlib.h>
#include "linalg.h"
#include <math.h>

double **EigenJacobi(double **matriz, int dim){

    double tol = 1e-10;
    int index1 = 0, index2 = 0;
    double theta;
    double numerador;
    double denominador;
    int contador = 0;
    int itermax = 10000;
    double *bki = (double*)malloc(dim * sizeof(double));
    double *bkj = (double*)malloc(dim * sizeof(double));

    while(contador < itermax){

        //calculo el valor máximo fuera de la diagonal y asigno sus índices a index1 e index2
        maxMatrix(matriz, dim, dim, &index1, &index2);

        if(fabs(matriz[index1][index2]) < tol){
            //ya se alcanzó la convergencia con la tolerancia deseada
            printf("%d\n", contador);
            break;
        }

        numerador = 2 * matriz[index1][index2];
        denominador = matriz[index1][index1] - matriz[index2][index2];

        // //control de errores por división entre 0 (No funciona y no estoy muy seguro del porqué)
        // if((numerador <= 2.22044604925031308085e-16) && (denominador <= 2.22044604925031308085e-16)){
        //     printf("división entre 0 en tangente\n");
        //     exit(1);
        // }

        theta = 0.5 * atan2(numerador, denominador);

        //actualizamos la matriz A haciendo la rotación
        for(int k = 0; k < dim; k++){

            //como se utilizan los valores en ambas no se puede poner directamente en la matriz
            bki[k] = matriz[k][index1]*cos(theta) + matriz[k][index2]*sin(theta);
            bkj[k] = -1*matriz[k][index1]*sin(theta) + matriz[k][index2]*cos(theta);

            //ahora sí podemos asignar a la matriz
            matriz[k][index1] = bki[k];
            matriz[k][index2] = bkj[k];
        }

        //actualizamos la matriz B haciendo la rotación Tt
        for(int k = 0; k < dim; k++){

            //como se utilizan los valores en ambas no se puede poner directamente en la matriz
            bki[k] = matriz[index1][k]*cos(theta) + matriz[index2][k]*sin(theta);
            bkj[k] = -1*matriz[index1][k]*sin(theta) + matriz[index2][k]*cos(theta);

            //ahora sí podemos asignar a la matriz
            matriz[index1][k] = bki[k];
            matriz[index2][k] = bkj[k];
        }
        contador++;
        index1 = 0;
        index2 = 0;
    }
    
    //liberamos memoria que ya no nos es util
    free(bki);
    free(bkj);
    //regresamos la matriz con los eigenvalores en la diagonal
    return matriz;
}


int main(int argc, char *argv[])
{

    if (argc != 2)
    {
        printf("Favor de ingresar la matriz como bandera\n");
        return 1;
    }

    int renglones, columnas;
    double **matriz = readMatrix((char *)argv[1], &renglones, &columnas);
   
    matriz = EigenJacobi(matriz, renglones);

    printMatrix(matriz, renglones, columnas);

    freeMatrix(matriz, renglones, columnas);
    return 0;
}
