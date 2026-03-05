/*
Fecha: Septiembre 2023
Alumno: Jaime Alejandro Stack Sánchez
Materia: Métodos Numéricos
Descripción del programa: recibe de bandera Q K phi_0 phi_n n L, construye la matriz para resolver la ecuación de calor 1D por el método de factorización
cholesky LDLT. Devuelve un archivo txt en la carpeta OUT con el vector solución de la ecuación de calor
jaime.stack@cimat.mx
*/
#include<stdio.h>
#include<stdlib.h>

/*A continuación pondré las funciones necesarias para resolver el sistema de ecuaciones de LDLt = b, las cuales son una 
modificación de las funciones para resolver sistemas LU*/
// Función para resolver L*y = b (matriz triangular inferior) con factorización cholesky
void printMatrix(double **matrix, int n, int m)
{
  printf("[\n");
  for (int i = 0; i < n; i++)
  {
    printf("   [");
    for (int j = 0; j < m; j++)
    {
      printf("%lf", matrix[i][j]);
      if (j < m - 1)
      {
        printf(",\t");
      }
    }
    printf("]\n");
  }
  printf("]\n\n");
}

double *SolMatrizLChol(double** L, double *b, int N){

    double* y = (double*)malloc(N * sizeof(double));
    double suma;

    // Resolución hacia adelante (sustitución hacia adelante)
    for(int i = 0; i < N; i++){
        suma = 0;

        for(int j = 0; j < i; j++){
            suma += y[j] * L[i][j];
        }

        y[i] = (b[i] - suma) / L[i][i];
    }

    return y;
}

// Función para resolver L^T*x = z (matriz triangular superior) con factorización cholesky
double *SolMatrizLTChol(double** LT, double *z, int N){

    double* x = (double*)malloc(N * sizeof(double));
    double suma;

    // Resolución hacia atrás (sustitución hacia atrás)
    for(int i = N - 1; i >= 0; i--){
        suma = 0;

        for(int j = N - 1; j > i; j--){
            suma += x[j] * LT[i][j];
        }

        x[i] = (z[i] - suma) / LT[i][i];
    }

    return x;
}

// Función para resolver D*z = y (matriz diagonal)
double *SolMatrizD(double** D, double *y, int N){

    double* z = (double*)malloc(N * sizeof(double));

    for(int i = 0; i < N; i++){
        z[i] = y[i] / D[i][i];
    }

    return z;
}

/* Función para resolver un sistema de ecuaciones Ax = b utilizando la factorización L * D * L^T
simplemente junto todas las funciones de solución de cholesky para tenerlo más organizado */
double *SolCholesky(double** L, double** LT, double** D, double *b, int N){

    // Resuelve L*y = b
    double* y = SolMatrizLChol(L, b, N);

    // Resuelve D*z = y
    double* z = SolMatrizD(D, y, N);

    // Resuelve L^T*x = z
    double* x = SolMatrizLTChol(LT, z, N);

    // Limpia la memoria
    free(y);
    free(z);

    return x;
}


double *CholeskyLDL(double** matriz, double *b, int N){

    double** L = (double**)malloc(N * sizeof(double*));
    double** LT = (double**)malloc(N * sizeof(double*));
    double** D = (double**)malloc(N * sizeof(double*));

    //relleno mis matrices con 0's y 1's en la diagonal para L y LT
    for(int i = 0; i < N; i++){

        L[i] = (double*)calloc(N, sizeof(double));
        LT[i] = (double*)calloc(N, sizeof(double));
        D[i] = (double*)calloc(N, sizeof(double));

        L[i][i] = 1;
        LT[i][i] = 1;

    }

    //inicio el ciclo donde calculare la factorización
    double suma;
    for(int i = 0; i < N; i++){

        suma = 0;
        for(int j = 0; j < N; j++){

            suma = 0;
            if(i > j){

                for(int k = 0; k <N; k++){

                    suma += (L[i][k] * L[j][k] * D[k][k]);
                }

                L[i][j] = (matriz[i][j] - suma) /  D[j][j];
                LT[j][i] = (matriz[i][j] - suma) /  D[j][j];   
            }else if (i == j)
            {
                for(int k = 0; k < N; k++){

                    suma+= (L[i][k] * L[i][k] * D[k][k]);
                }
                D[i][i] = matriz[i][i] - suma;
            }
            
        }
    }

    /*ya tenemos la factorización A = LDLt, ahora tenemos que resolver el sistema de ecuaciones
    para esto llamemos a la función SolCholesky, que resuelve el sistema de ecuaciones generado por la
    factorización cholesky */

    double* x = SolCholesky(L, LT, D, b, N);

    //ya tenemos nuestra solución, ahora simplemente liberaremos memoria

    for(int i = 0; i < N; i++){

        free(L[i]);
        free(LT[i]);
        free(D[i]);
    }

    free(L);
    free(LT);
    free(D);

    return x;

}



int main(int argc, char *argv[]){

    if(argc != 7){
        printf("Ingrese todos los parámetros (Q K phi_i phi_n n L)");
        return 1;
    }

    //inicializo mis variables con los valores que me dan
    double Q = atof(argv[1]);
    double K = atof(argv[2]);
    double phi_0 = atof(argv[3]);
    double phi_n = atof(argv[4]);
    int n = atof(argv[5]) - 1;   //necesitamos n - 1 nodos 
    double L = atof(argv[6]);

    L = L / (n + 1);

    double** matriz = (double**)malloc(n * sizeof(double*));
    //ahora crearé mi vector de soluciones
    double* b = (double*)calloc(n, sizeof(double));

    //creo mi matriz, ya comprobé que está bien :)
    //y lleno mi vector de soluciones también 
    for(int i = 0; i < n; i++ ){
        matriz[i] = (double*)calloc(n, sizeof(double));

        for(int j = 0; j < n; j++){

            if(j == i){
                matriz[i][j] = 2;
            }else if ( (i < (n - 1)) && (j == i + 1))
            {
                matriz[i][j] = -1;
            }else if ( (i > 0) && (j == i - 1))
            {
                matriz[i][j] = -1;
            }
        }

        if(i == 0){
            b[i] = ((Q * L *L) / K) + phi_0;
        }else if( i == n - 1){
            b[i] = ((Q * L *L) / K) + phi_n;
        }else{

            b[i] = (Q * L * L) / K;
        }

    }

    //calculo la factorización y resuelvo el sistema de ecuaciones
    double* phi = CholeskyLDL(matriz, b, n); //ya comprobé que resuelve bien :)

    //crear archivo de salida
    char nombreArchivo[50];
    sprintf(nombreArchivo, "OUT/EcCalor_n=%d", n + 1);
    FILE *archivo = fopen(nombreArchivo, "w");
    if (archivo == NULL) {
        fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
        return 1;
    }

    fprintf(archivo, "Q=%lf, K=%lf, phi_0=%lf, phi_n=%lf, n=%d, L=%lf \n", Q, K, phi_0, phi_n, n, L);
    
    fprintf(archivo, "El vector solución con las variaciones de temperatura es: \n");
    for(int i = 0; i < n; i++){

        fprintf(archivo, "| %lf |\n", phi[i]);
    }

    fprintf(archivo, "la temperatura del nodo central es: \n");
    int cen = (n - 1)/2;
    fprintf(archivo,"%lf\n", phi[cen]);


    fclose(archivo);

    //liberar memoria de matriz, b y phi
    for(int i = 0; i < n; i++){
        
        free(matriz[i]);
    }
    free(matriz);
    free(b);
    free(phi);

    
    return 0;

}