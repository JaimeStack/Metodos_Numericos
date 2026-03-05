#include<stdio.h>
#include<stdlib.h>
#include<math.h>

//función para devolver el vectro solución de una matriz triangular inferior:
double *SolMatrizL(double** matriz, double *b, int N){

    //creamos el arreglo x donde guardaremos la solución
    double* x = (double*)malloc(N * sizeof(double));

    //al ser triangular inferior es fácil encontrar la solución sustituyendo hacia adelante
    //primero, como la primer entrada ya es solución simplemente dividimos por su coeficiente
    x[0] = b[0] / matriz[0][0];

    double suma;

    //ahora simplemente es utilizar el algoritmo visto en clase
    for(int i = 1; i < N; i++){
        suma = 0;

        for(int j = 0; j < i; j++){

            suma += x[j] * matriz[i][j];
        }

        x[i] = (b[i] - suma) / matriz[i][i];
    }
    
    return x;
}

//función para devolver el vectro solución de una matriz triangular superior:
float *SolMatrizU(float** matriz, float *b, int N){

    //creamos el arreglo x donde guardaremos la solución
    float* x = (float*)malloc(N * sizeof(float));

    //al ser triangular superior es fácil encontrar la solución sustituyendo hacia atrás
    //pues la última entrada ya es solución simplemente dividimos por su coeficiente
    x[N - 1] = b[N - 1] / matriz[N - 1][N - 1];

    float suma;

    //ahora simplemente es utilizar el algoritmo visto en clase
    for(int i = N - 2; i >= 0; i--){
        suma = 0;

        for(int j = N - 1; j > i; j--){

            suma += x[j] * matriz[i][j];
        }

        x[i] = (b[i] - suma) / matriz[i][i];
    }
    
    return x;
}

//Para resolver el sistema de ecuaciones se necesita llamar a la función para resolver
//triangular inferior y superior
double* Cholesky(double** matriz,double *b, int N){

    //usaremos esta variable para guardar las sumas que hagamos
    double suma = 0;
    //creo la matriz donde guardaré la factorización
    double** choleskyL = (double**)malloc(N * sizeof(double*));
    double** choleskyLT = (double**)malloc(N * sizeof(double*));

    for(int i = 0; i < N; i++){

        choleskyL[i] = (double*)calloc(N, sizeof(double)); 
        choleskyLT[i] = (double*)calloc(N, sizeof(double)); 
    }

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
            
        }
    }
    //ya creamos nuestra matriz L y LT, ahora resolveremos L LT x = b
    //tenemos que resolver primero Ly = b
    double* y;
    y = SolMatrizU(choleskyL, b, N);

    //ahora resolveremos LT x = y
    double* x;
    x = SolMatrizL(choleskyLT, y, N);

    //liberar memoria
    for(int i = 0; i < N; i++){

        free(choleskyL[i]);
        free(choleskyLT[i]);

    }

    free(choleskyL);
    free(choleskyLT);
    free(y);

    //devolvemos la solución
    return x;

}



int main(int argc, char *argv[]) {
    if (argc != 3) {
        printf("Uso incorrecto. Debe proporcionar un archivo de texto como argumento.\n");
        return 1;
    }

    FILE *matrix;
    FILE *vector;
    matrix = fopen(argv[1], "r"); // Abre el archivo en modo lectura

    if (matrix == NULL) {
        perror("Error al abrir el archivo de matriz");
        return 1;
    }

    int filas, columnas;
    
    // Leer la dimensión de la matriz desde el archivo
    if (fscanf(matrix, "%d %d", &filas, &columnas) != 2) {
        perror("Error al leer la dimensión de la matriz");
        fclose(matrix);
        return 1;
    }

    double** matriz = (double**)malloc(filas * sizeof(double*)); // Declara la matriz para almacenar los datos
    

    // Leer la matriz desde el archivo
    for (int i = 0; i < filas; i++) {
        matriz[i] = (double*)malloc(columnas * sizeof(double));
        for (int j = 0; j < columnas; j++) {
            if (fscanf(matrix, "%lf", &matriz[i][j]) != 1) {
                perror("Error al leer matriz");
                fclose(matrix);
                return 1;
            }
        }
    }

    // Cerrar el archivo
    fclose(matrix);

    vector = fopen(argv[2], "r");
    if (vector == NULL) {
        perror("Error al abrir el archivo de vector");
        return 1;
    }

    filas = 0;
    columnas = 0;

    // Leer la dimensión del vector desde el archivo
    if (fscanf(vector, "%d %d", &filas, &columnas) != 2) {
        perror("Error al leer la dimensión del vector");
        fclose(vector);
        return 1;
    }

    double* b = calloc(filas, sizeof(double));
    //leer el vector desde el archivo
    for(int i = 0; i < filas; i++){

        if(fscanf(vector, "%lf", &b[i]) != 1){
            perror("Error al leer vector");
            fclose(vector);
            return 1;
        }
    }
    fclose(vector);

    //ahora sí podemos resolver nuestro sistema

    double*x = Cholesky(matriz, b, filas);

    //crear archivo de salida
    char nombreArchivo[] = "OUT/CholeskytSolution.txt";
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL) {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        return 1;
    }

    fprintf(archivo, "La solución al sistema de ecuaciones es: \n");
    for(int i = 0; i < filas; i++){

        fprintf(archivo, "| %lf |\n", x[i]);
    }
    fclose(archivo);
    
    // Liberar memoria
    for (int i = 0; i < filas; i++) {
        free(matriz[i]);
    }
    free(x);
    free(matriz);


    return 0;
}
