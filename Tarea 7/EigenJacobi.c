/*
Fecha: Septiembre 2023
Alumno: Jaime Alejandro Stack Sánchez
Materia: Métodos Numéricos
Descripción del programa: recibe por bandera una matriz y utiliza el método de Jacobi para calcular los eigevalores y eigenvectores de la matriz.
Escribe un archivo de texto como salida con los eigevalores y eigenvectores
jaime.stack@cimat.mx
*/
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

    //matriz que tendrá los eigenvectores
    double **Eigenvecs = createMatrix0s(dim, dim);
    for(int i = 0; i < dim; i++){
        Eigenvecs[i][i] = 1;
    }

    while(contador < itermax){

        //calculo el valor máximo fuera de la diagonal y asigno sus índices a index1 e index2
        maxMatrix(matriz, dim, dim, &index1, &index2);

        if(fabs(matriz[index1][index2]) < tol){
            //ya se alcanzó la convergencia con la tolerancia deseada
            break;
        }

        numerador = 2 * matriz[index1][index2];
        denominador = matriz[index1][index1] - matriz[index2][index2];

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

        //a partir de aquí inicia la modificación para obtener los eigenvectores
        //Para el cálculo de los eigenvectores tenemos que multiplicar las transformaciones
        //actualizamos la matriz Eigenvecs haciendo la rotación, de la misma manera que lo haríamos con A
        //esto se puede hacer dentro del ciclo anterior y sería más eficiente, solamente que quise hacerlo én un ciclo
        //separado para que fuera más fácil de entender
        for(int k = 0; k < dim; k++){

            //como se utilizan los valores en ambas no se puede poner directamente en la matriz
            bki[k] = Eigenvecs[k][index1]*cos(theta) + Eigenvecs[k][index2]*sin(theta);
            bkj[k] = -1*Eigenvecs[k][index1]*sin(theta) + Eigenvecs[k][index2]*cos(theta);

            //ahora sí podemos asignar a la Eigenvecs
            Eigenvecs[k][index1] = bki[k];
            Eigenvecs[k][index2] = bkj[k];
        }

        //aquí termina la modificación
        
        contador++;
        index1 = 0;
        index2 = 0;
    }
    
    //aquí inicia lo que no es parte del método, esto solamente es para escribir la matriz y el vector en un archivo
    //no lo hago en una función porque siempre terminamos imrpimiendo diferentes cosas
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Jacobi_dimension=%d", dim);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL) {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        exit(1);
    }
    fprintf(archivo, "Eigenvalores\n [\n");
    for(int i = 0; i < dim; i++){
        fprintf(archivo, "%lf \n", matriz[i][i]);
    }
    fprintf(archivo, "]\n");

    fprintf(archivo, "Eigenvectores: \n [\n");
    for(int i = 0; i < dim; i++){
        fprintf(archivo, "[");
        for(int j = 0; j < dim; j++){
            fprintf(archivo, "%lf ", Eigenvecs[i][j]);
        }
        fprintf(archivo, "]\n");
    }
    fprintf(archivo, "]\n");
    fclose(archivo);

    //termino de imprimir


    //liberamos memoria que ya no nos es util
    free(bki);
    free(bkj);
    freeMatrix(Eigenvecs, dim, dim);
    //regresamos la matriz con los eigenvalores en la diagonal
    printf("Procedimiento exitoso =), archivo de salida creado en %s\n", nombreArchivo);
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

    freeMatrix(matriz, renglones, columnas);
    return 0;
}
