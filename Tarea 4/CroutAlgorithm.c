/*
Fecha: Septiembre 2023
Alumno: Jaime Alejandro Stack Sánchez
Materia: Métodos Numéricos
Descripción del programa: recibe como bandera una matriz y un vector, factoriza la matriz por el método de Crout y resuelve el sistema de ecuaciones
devuelve un archivo txt en la carpeta OUT con el vector solución
jaime.stack@cimat.mx
*/
#include<stdlib.h>
#include<stdio.h>


void multiplicarMatrices(double **matrizA, double **matrizB,int N) {
     double **resultado = (double**)malloc(N * sizeof(double*));
    for (int i = 0; i < N; i++) {
        resultado[i] = (double*)calloc(N, sizeof(N, sizeof(double)));
        for (int j = 0; j < N; j++) {
            resultado[i][j] = 0.0; // Inicializamos el elemento en la posición i, j del resultado en 0
            for (int k = 0; k < N; k++) {
                resultado[i][j] += matrizA[i][k] * matrizB[k][j];
            }

            printf("%lf ", resultado[i][j]);
        }
        printf("\n");
    }
}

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
double *SolMatrizU(double** matriz, double *b, int N){

    //creamos el arreglo x donde guardaremos la solución
    double* x = (double*)malloc(N * sizeof(double));

    //al ser triangular superior es fácil encontrar la solución sustituyendo hacia atrás
    //pues la última entrada ya es solución simplemente dividimos por su coeficiente
    x[N - 1] = b[N - 1] / matriz[N - 1][N - 1];

    double suma;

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

//Para resolver el sistema de ecuaciones se necesita llamar a las funciones para resolver
//triangular superior e inferior (SolMatrizU y SolMatrizL)
double *CroutAlgorithm(double** matriz, double *b, int N){

    double** L = (double**)malloc(N * sizeof(double*));
    double** U = (double**)malloc(N * sizeof(double*));

    for(int i = 0; i < N; i ++){

        L[i] = (double*)malloc(N * sizeof(double));
        U[i] = (double*)malloc(N * sizeof(double));
        for(int j = 0; j < N; j++){

                if( i == j ){
                    U[i][i] = 1;
                }else{

                    U[i][j] = 0;
                }

                L[i][j] = 0;
        }
    }

    double suma = 0;

    //vamos a factoriazar en L y U en la misma matríz
    for(int i = 0; i < N; i++){

        for(int j = 0; j < N; j++){

            suma = 0;
            //L
            if (j <= i)      
            {   
                suma = 0;
                for(int k = 0; k < i; k++){

                    suma += (L[i][k] * U[k][j]);
                }

                L[i][j] = (matriz[i][j] - suma);

            }else if (i < j)    //U
            {
                suma = 0;
                for (int k = 0; k < j; k++)
                {
                    suma += (L[i][k] * U[k][j]);  
                }
                U[i][j] = (matriz[i][j] - suma)/L[i][i];
            }   
        }
    }

    //para imprimir y comprobar si estoy bien
    /*
    for(int i = 0; i < N; i++){
        for(int j = 0; j < N; j++){
            printf("%lf ", L[i][j]);
        }
        printf("\n");
    }
    printf("\n\n");
    for(int i = 0; i < N; i++){
        for(int j = 0; j < N; j++){
            printf("%lf ", U[i][j]);
        }
        printf("\n");
    }

    printf("\n\nmultiplicación\n");

    multiplicarMatrices(L, U, N);
    */

    //primero tenemos que resolver el sistema Ly = b
    double* y;
    y = SolMatrizL(L, b, N);

    //ahora tenemos que resolver el sistema Ux = y
    double* x;
    x = SolMatrizU(U, y, N);

    //ahora ya tenemos nuestra solución, liberemos la memoria de y
    free(y);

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

    double*x = CroutAlgorithm(matriz, b, filas);

    //crear archivo de salida
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/Crout_%s", argv[1]+3);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL) {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        return 1;
    }

    fprintf(archivo, "La solución al sistema de ecuaciones es: \n");
    for(int i = 0; i < filas; i++){

        fprintf(archivo, "| %lf |\n", x[i]);
    }

    fprintf(archivo, "\nAx - b = \n");

    for(int i = 0; i < filas; i++){
        double suma = 0;
        for(int j = 0; j < filas; j++){

            suma += matriz[i][j] * x[j];
        }

        suma -= b[i];

        fprintf(archivo, "| %lf |\n", suma);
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
