/*
Fecha: Octubre 2023
Alumno: Jaime Alejandro Stack Sánchez
Materia: Métodos Numéricos
Descripción del programa: función para calcular la evaluación del polinomio de taylor
jaime.stack@cimat.mx
*/
#include<stdlib.h>
#include<math.h>
#include<stdio.h>
#include "linalg.h"

double taylor_polynom(double *fx, int dim, int n, double x0, double z){

    if(n >= dim){
        printf("No hay suficientes evaluaciones disponibles\n");
        exit(1);
    }
    double result;
    double fact = 1;
    double power = (z - x0);

    result = fx[0];

    for(int i = 1; i <= n; i++){
        result += fx[i] * power / fact;
        power *= power;
        fact *= (i+1);
    }
    return result;
}

int main(int argc, char *argv[]){

    if(argc != 5){
        printf("Favor de ingresar n, x0 y x como bandera y un archivo de texto, en formato vector, con las n-ésimas derivadas evaludas en x0\n");
    }

    int n = atoi(argv[1]);
    double x0 = atof(argv[2]);
    double x = atof(argv[3]);

    int renglones, columnas;

    double *fx = readVector((char *)argv[4], &renglones, &columnas);

    double result = taylor_polynom(fx, renglones, n, x0, x);

    printf("El resultado aproximado de evaluar en %lf es: %lf\n", x, result);

    {
    //A partir de aquí vamos a suponer que la función evaluada es la función exponencial y calcularemos los errores 
    double real = exp(x);
    double error = fabs(real - result) / fabs(real);

    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Error_Taylor_n=%d_z=%lf", n, x);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL)
    {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        exit(1);
    }

    fprintf(archivo, "El resultado aproximado de evaluar en %lf, con n = %d y x0=%lf es: %lf\n", x, n, x0, result);
    fprintf(archivo, "El valor real es: %lf\n", real);
    fprintf(archivo, "El error absoluto es: %lf", error);

    fclose(archivo);
    }
    //terminamos de imprimir

    free(fx);

    return 0;

}