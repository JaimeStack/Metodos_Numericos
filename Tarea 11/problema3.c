#include<stdlib.h>
#include<stdio.h>
#include<math.h>
#include "integracion.h"

double prueba(double x){
    return pow(x, 6) - pow(x, 2)*sin(2*x);
}

double fun1(double x){
    return sin(x);
}

double fun2(double x){
    return pow(x, 2) * log(x);
}

double fun3(double x){
    return pow(x, 2) * exp(-x);
} 

int main(){
    printf("Para la función sin(x):\n");
    //de 0 a pi / 4
    Integra_Esto(sin, 0, 0.7853981634);

    printf("Para la función x^2 ln(x):\n");
    Integra_Esto(fun2, 1, 1.5);

    printf("Para la función x^2 e^-x:\n");
    Integra_Esto(fun3, 0, 1);

    {
    //Imprimir en archivo
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Intregrales_prob3");
    FILE *archivo = fopen(nombreArchivo, "w");
    fprintf(archivo, "Para la función sin(x):\n");
    //de 0 a pi / 4
    Integra_Esto_to_file(sin, 0, 0.7853981634, archivo);

    fprintf(archivo, "Para la función x^2 ln(x):\n");
    Integra_Esto_to_file(fun2, 1, 1.5, archivo);

    fprintf(archivo, "Para la función x^2 e^-x:\n");
    Integra_Esto_to_file(fun3, 0, 1, archivo);
    
    fclose(archivo);
    }


    return 0;
}