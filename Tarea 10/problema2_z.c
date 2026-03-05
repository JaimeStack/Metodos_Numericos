#include<stdlib.h>
#include<stdio.h>

int main(){
    double delta = (13.3 - 0.9)/1000;
    double z = 0.9;
    char nombreArchivo[50];
    sprintf(nombreArchivo, "IN/problema2_z.txt");
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL)
    {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        exit(1);
    }
    fprintf(archivo, "1000 1\n");
    for (int i = 0; i < 1000; i++)
    {
        z += delta;
        fprintf(archivo, "%lf\n", z);
    }
    
    fclose(archivo);

    return 0;
}