/*
Fecha: Septiembre 2023
Alumno: Jaime Alejandro Stack Sánchez
Materia: Métodos Numéricos
Descripción del programa: recibe como bandera una matriz, la factoriza y la imprime en un txt en la carpeta OUT
jaime.stack@cimat.mx
*/
#include<stdio.h>
#include<stdlib.h>
#include<math.h>

//Para resolver el sistema de ecuaciones se necesita llamar a la función para resolver
//triangular inferior y superior
void Cholesky(double** matriz, int N){

    //usaremos esta variable para guardar las sumas que hagamos
    double suma = 0;
    //creo la matriz donde guardaré la factorización
    double** choleskyL = (double**)malloc(N * sizeof(double*));
    double** choleskyLT = (double**)malloc(N * sizeof(double*));

    for(int i = 0; i < N; i++){

        choleskyL[i] = (double*)calloc(N, sizeof(double)); 
        choleskyLT[i] = (double*)calloc(N, sizeof(double)); 
    }

    //creamos el archivo donde vamos a guardar las factorizaciones
    char nombreArchivo[100];
    //le ponemos un nombre que dependa de la N
    sprintf(nombreArchivo, "OUT/Cholesky_n=%d.txt", N);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL) {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        exit(1);
    }
    fprintf(archivo, "La factorización L de cholesky con n = %d es: \n", N);
    //iniciamos el método de factorización, donde crearemos una matriz triangular inferior

    for(int i = 0; i < N; i++){

        for(int j = 0; j < N; j++){

            if(i == j){
                suma = 0;
                for(int k = 0; k < i; k++){

                    suma += (choleskyL[i][k] * choleskyL[i][k]);
                }

                choleskyL[i][i] = sqrt(matriz[i][i] - suma);
                choleskyLT[i][i] = sqrt(matriz[i][i] - suma);

            }else if (i > j)
            {
                suma = 0;
                for(int k = 0; k < j; k++){

                    suma += (choleskyL[i][k] * choleskyL[j][k]);
                }

                choleskyL[i][j] = (matriz[i][j] - suma) / choleskyL[j][j];
                choleskyLT[j][i] = (matriz[i][j] - suma) / choleskyL[j][j];
            }

            fprintf(archivo, "%lf ", choleskyL[i][j]);
            
        }
        fprintf(archivo, "\n");
    }

    fprintf(archivo, "La factorización LT de cholesky con n = %d es: \n", N);
    for(int i = 0; i < N; i++){
        for(int j = 0; j < N; j++){

            fprintf(archivo, "%lf ", choleskyLT[i][j]);
        }
        fprintf(archivo, "\n");
    }

    fclose(archivo);

    //liberar memoria
    for(int i = 0; i < N; i++){

        free(choleskyL[i]);
        free(choleskyLT[i]);

    }

    free(choleskyL);
    free(choleskyLT);
}

int main(int argc, char *argv[]) {

    if (argc != 2) {
        printf("Uso: %s <numero>\n", argv[0]);
        return 1;
    }

    int N = atoi(argv[1]);

    //creo la matriz 
    double** matriz = (double**)malloc(N * sizeof(double*));

    for(int i = 0; i < N; i++){

        //la lleno de 0's
        matriz[i] =(double*)calloc(N, sizeof(double));

        //leno la matriz con las condiciones que se solicitan
        for(int j = 0; j < N; j++){

            if(j == i){
                matriz[i][j] = 2;
            }else if ((i == (j + 1)) || (i == (j - 1)))
            {
                matriz[i][j] = -1;
            }
        }
    }

    //llamamos a la función, como es void no regresa nada, pero dentro de 
    //la función se crean los archivos donde se guardarán las matrices
    Cholesky(matriz, N);


    return 0;
}