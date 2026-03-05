#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "derivacion.h"

//función del problema
double f_1(double x){
    return 3*x*exp(x) - cos(x);
}

int main(){
    Deriva_Esto(f_1, 1.3, 0.1);
    Deriva_Esto(f_1, 1.3, 0.01);

    //Imprimir en archivo
    {
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Problema1.txt");
    FILE *archivo = fopen(nombreArchivo, "w");
    Deriva_Esto_to_file(f_1, 1.3, 0.1, archivo);
    fprintf(archivo, "\n");
    Deriva_Esto_to_file(f_1, 1.3, 0.01, archivo);
    fclose(archivo);
    }


    return 0;
}