#include<stdlib.h>
#include<stdio.h>

int main(){
    double delta = (30.0 - 27.7)/100;
    double z = 27.7;
    char nombreArchivo[50];
    sprintf(nombreArchivo, "IN/problema3_curve3_z.txt");
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL)
    {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        exit(1);
    }
    fprintf(archivo, "100 1\n");
    for (int i = 0; i < 100; i++)
    {
        z += delta;
        fprintf(archivo, "%lf\n", z);
    }
    
    fclose(archivo);

    return 0;
}