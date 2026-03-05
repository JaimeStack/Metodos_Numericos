#include<stdlib.h>
#include<stdio.h>
#include<math.h>
#include "linalg.h"
#include "solvers.h"

//función para calcular el problema de mínimos cuadrados para una base polinomial de grado m - 1
//devuelve los puntos coeficientes del polinomio y en result guarda el resultado de la interpolación en los puntos z
double *min_cuad_cos(double *x, double *f, double *z, int renx, int renz, int m, double *result){
    // Ahora necesitamos crear nuestra matriz a resolver con los datos
    //////////////////////////////////////////////////////////////////
    double **matrix = createMatrix0s(renx, m);
    double **matrixT = createMatrix0s(m, renx);
    //lenamos la matriz con nuestra función evaluada en xi
    //ahora es en base coseno
    double const pi = 3.14159265358979323846;
    for(int i = 0; i < renx; i++){
        matrix[i][0] = 1.0; //cos(0pix/6) = 1
        for(int j = 1; j < m; j++){
            matrix[i][j] = cos((j * pi * x[i])/6);
        }
    }
    //creamos la matriz transpuesta
    transposeMatrix(matrix, matrixT, renx, m);

    //Multiplicamos para tener una matriz de mxm y un vector de m (m = m+1)
    double **BTB = multiplyMM(matrixT, m, renx, matrix, renx, m);
    // for(int i = 0; i < m; i++){
    //     BTB[i][i] += lambda;
    // }
    double *y = multiplyMV(matrixT, m, renx, f);

    //Ahora solamente tenemos que resolver el sistema para obtener los coeficientes de mínimos cuadrados
    double *coef = Gauss_Seidel(BTB, y, m);
    
    printf("La función es: \n");
    printf("%lf ", coef[0]);
    for(int i = 1; i < m; i++){
        printf("+ %lfcos(pi x %d / 6) ", coef[i], i);
    }
    printf("\n");
    //////////////////////////////////////////////////////////////////

    //Ahora procedamos a la evaluación de los puntos
    /////////////////////////////////////////////////////////////////
    for(int k = 0; k < renz; k++){
        result[k] = coef[0];
        for(int i = 1; i < m; i++){
            result[k] += (coef[i] * cos((i * pi * z[k])/6));
        }
        printf("El resultado de interpolar %lf es: %lf\n", z[k], result[k]);
    }
    ////////////////////////////////////////////////////////////////

    freeMatrix(matrix, renx, m);
    freeMatrix(matrixT, m, renx);
    freeMatrix(BTB, m, m);
    free(y);
    return coef;
}



int main(int argc, char *argv[]){

    if(argc != 5){
        printf("Favor de ingresar vectores x, f(x), z (puntos a evaluar) y m\n");
    }

    int renx, colx;
    int renf, colf;
    int renz, colz;

    double *x = readVector((char *)argv[1], &renx, &colx);
    double *f = readVector((char *)argv[2], &renf, &colf);
    double *z = readVector((char *)argv[3], &renz, &colz);
    int m = atoi(argv[4]) + 1; //le sumo 1 para llegar al grado del polinomio
    // double lambda = 1e-5;
    double *result = (double*)calloc(renz, sizeof(double));

    double *coef = min_cuad_cos(x, f, z, renx, renz, m, result);

    //Imprimamos en un archivo
    {
        char nombreArchivo[50];
        sprintf(nombreArchivo, "OUT/min_cuad_cos_m=%d", m-1);
        FILE *archivo = fopen(nombreArchivo, "w");
        if (archivo == NULL)
        {
            fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
            exit(1);
        }
        fprintf(archivo, "La función es: \n");
        fprintf(archivo, "%lf ", coef[0]);
        for(int i = 1; i < m; i++){
            fprintf(archivo, "+ %lfcos(pi x %d / 6) ", coef[i], i);
        }
        fprintf(archivo, "\n");
        
        for(int k = 0; k < renz; k++){
            fprintf(archivo, "El resultado de interpolar %lf es: %lf\n", z[k], result[k]);
        }
        fclose(archivo);
    }

    free(x);
    free(f);
    free(z);
    free(coef);
    free(result);
    return 0;
}