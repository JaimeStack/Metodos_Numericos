/*
Fecha: Octubre 2023
Alumno: Jaime Alejandro Stack Sánchez
Materia: Métodos Numéricos
Descripción del programa: función para calcular la evaluación del clamped cubic spline
jaime.stack@cimat.mx
*/
#include<stdlib.h>
#include<math.h>
#include<stdio.h>
#include "linalg.h"

void clam_cubic_spline(double *x, double *f, double *df, double *a, double *b, double *c, double *d, int n){

    for(int i = 0; i <= n; i++) a[i] = f[i];
    double *h = (double*) calloc(n, sizeof(double));
    for(int i = 0; i < n; i++) h[i] = x[i + 1] - x[i];
    double *alpha = (double*)calloc(n + 1, sizeof(double));

    alpha[0] = 3 * (a[1] - a[0]) / h[0] - 3 * df[0];
    alpha[n] = 3 * df[1] - 3 * (a[n] - a[n - 1]) / h[n - 1];

    for(int i = 1; i < n; i++){
        alpha[i] = (3.0 / h[i]) * (a[i + 1] - a[i]) - (3.0 / h[i - 1]) * (a[i] - a[i - 1]);
    }   

    double *l = (double*)calloc(n + 1, sizeof(double));
    double *miu = (double*)calloc(n + 1, sizeof(double));
    double *z = (double*)calloc(n + 1, sizeof(double));
    l[0] = 2.0 * h[0];
    miu[0] = 0.5;
    z[0] = alpha[0] / l[0];
    for(int i = 1; i < n; i++){
        l[i] = 2 * (x[i + 1] - x[i - 1]) - h[i - 1] * miu[i - 1];
        miu[i] = h[i] / l[i];
        z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i];
    }
    
    l[n] = h[n - 1] * (2 - miu[n - 1]);
    z[n] = (alpha[n] - h[n - 1] * z[n - 1]) / l[n];
    c[n] = z[n];
    
    for(int i = n - 1; i >= 0; i--){
        c[i] = z[i] - miu[i] * c[i + 1];
        b[i] = ((a[i + 1] - a[i]) / h[i]) - h[i] * (c[i + 1] + 2 * c[i]) / 3.0;
        d[i] = (c[i + 1] - c[i]) / (3.0 * h[i]);
    }
    
    free(h);
    free(alpha);
    free(l);
    free(miu);
    free(z);

}

double *nat_cubic_eval(double *x, double *f, double *a, double *b, double *c, double *d, double *z, int n, int renglonesz){
    
    double *result = (double *)calloc(renglonesz, sizeof(double));
    int index = -1;

    for(int k = 0; k < renglonesz; k++){

        index = -1;
        for(int i = 0; i < n; i++){

            if(z[k] >= x[i] && z[k] <= x[i + 1]){
                index = i;
                break;
            }
        }

        if(index == -1){
            printf("No se puede interpolar el punto %lf\n porque se sale del rango de interpolación", z[k]);
            exit(1);
        }

        result[k] = a[index] + b[index] * (z[k] - x[index]) + c[index] * pow(z[k] - x[index], 2) + d[index] * pow( z[k] - x[index], 3);
    }

    return result;
}


int main(int argc, char *argv[]){

    if(argc != 6){
        printf("Favor de ingresar n-1 como bandera, además de 4 archivos de texto en formato vector con las x's, las f(x)'s, las z's a interpolar y las 2 f'(x) de frontera\n");
    }

    int n = atoi(argv[1]);

    int renglonesx, columnasx;
    int renglonesf, columnasf;
    int renglonesz, columnasz;
    int renglonesdf, columnasdf;

    double *x = readVector((char *)argv[2], &renglonesx, &columnasx);
    double *f = readVector((char *)argv[3], &renglonesf, &columnasf);
    double *z = readVector((char*)argv[4], &renglonesz, &columnasz);
    double *df = readVector((char*)argv[5], &renglonesdf, &columnasdf);


    if((renglonesx != renglonesf)  || (columnasx != columnasf)){
        printf("Las dimensiones de los vectores x, y no coinciden\n");
        exit(1);
    }

    if(renglonesx < n){
        printf("No hay suficientes puntos para el n dado\n");
        exit(1);
    }

    double *a = (double*)calloc(n + 1, sizeof(double));
    double *b = (double*)calloc(n + 1, sizeof(double));
    double *c = (double*)calloc(n + 1, sizeof(double));
    double *d = (double*)calloc(n + 1, sizeof(double));

    clam_cubic_spline(x, f, df, a, b, c, d, n);
    double *result = nat_cubic_eval(x, f, a, b, c, d, z, n, renglonesz);

    printf("a\n");
    printVector(a, n);
    printf("b\n");
    printVector(b, n);
    printf("c\n");
    printVector(c, n);
    printf("d\n");
    printVector(d, n);
    printf("Las evaluaciones son:\n");
    printf("z   f(z)\n");
    for(int i = 0; i < renglonesz; i++){
        printf("%lf %lf\n", z[i], result[i]);
    }



    {
    //Imprimir en archivo
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Clamped_spline_%s", argv[4]+3);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL)
    {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        exit(1);
    }

    fprintf(archivo, "%d 1\n", renglonesz);
    for(int i = 0; i < renglonesz; i++){
        fprintf(archivo, "%lf\n", result[i]);
    }
    fclose(archivo);
    }
    //terminamos de imprimir

    free(x);
    free(f);
    free(df);
    free(z);
    free(a);
    free(b);
    free(c);
    free(d);
    free(result);
    return 0;

}