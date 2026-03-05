/*
Fecha: Septiembre 2023
Alumno: Jaime Alejandro Stack Sánchez
Materia: Métodos Numéricos
Descripción del programa: resuelve un sistema de ecuaciones NxN convirtiendo la matriz en una triangular superior y luego resolviendo esa matriz
jaime.stack@cimat.mx
*/
#include<stdio.h>
#include<stdlib.h>


//función para devolver el vectro solución:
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

//función que construye el sistema triangular superior y lo resuelve utilizando la función SolMatrizU
float *ConstMatrizU(float** matriz, float* b, int N){

    
    //matriz donde guardaré l
    float** l = (float**)malloc(N * sizeof(float*));

    //creo los renglones de la matriz
    for(int i = 0; i < N; i++){

        l[i] = (float*)malloc(N * sizeof(N * sizeof(float)));
    }

    //algoritmo para convertir a la matriz en una triangular superior visto en clase
    for(int k = 0; k < N - 1; k++){

        for(int i = k + 1; i < N; i++){

            l[i][k] = matriz[i][k] / matriz[k][k];

            for(int j = k + 1; j < N; j++){

                matriz[i][j] = matriz[i][j] - l[i][k] * matriz[k][j];
            }

            b[i] = b[i] - l[i][k] * b[k];
        }
    }

    //Creo mi vector solución utilizando la nueva matriz, el nuevo vecto b y la función del problema 2
    float* x = SolMatrizU(matriz, b, N);
    
    return x;
}

int main(){

    int N;

    printf("Ingrese la dimensión de su matriz: ");
    scanf("%d", &N);
    float** matriz = (float**)malloc(N * sizeof(float*));
    float b[N];
    printf("A continuación ingresará los renglones de su matríz y el vector b: \n");
    
    for(int i = 0; i < N; i++){

        matriz[i] = (float*)malloc(N * sizeof(N * sizeof(float)));
        printf("Ingrese su renglón %d: \n", i+1);
        for(int j = 0; j < N; j++){

            scanf("%f", &matriz[i][j]);       
        }

        printf("Ahora ingrese la entrada %d de su vector b: ", i+1);
        scanf("%f", &b[i]);
    }

    
        
    float* x = ConstMatrizU(matriz, b, N);

    printf("Su vector solución es: \n");
    for(int i = 0; i < N; i++){

        printf("| %.3f |\n", x[i]);
    }

    return 0;
}