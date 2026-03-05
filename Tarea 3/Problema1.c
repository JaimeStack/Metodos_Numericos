/*
Fecha: Septiembre 2023
Alumno: Jaime Alejandro Stack Sánchez
Materia: Métodos Numéricos
Descripción del programa: resuelve una matriz triangular inferior (no revisa si tiene solución)
jaime.stack@cimat.mx
*/
#include<stdio.h>
#include<stdlib.h>

//función para devolver el vectro solución:
float *SolMatrizL(float** matriz, float *b, int N){

    //creamos el arreglo x donde guardaremos la solución
    float* x = (float*)malloc(N * sizeof(float));

    //al ser triangular inferior es fácil encontrar la solución sustituyendo hacia adelante
    //primero, como la primer entrada ya es solución simplemente dividimos por su coeficiente
    x[0] = b[0] / matriz[0][0];

    float suma;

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


int main(){

    int N;

    printf("Ingrese la dimensión de su matriz triangular inferior: ");
    scanf("%d", &N);
    float** matriz = (float**)malloc(N * sizeof(float*));
    float b[N];
    printf("A continuación ingresará los renglones de su matríz triangular inferior y el vector b: \n");
    
    for(int i = 0; i < N; i++){

        matriz[i] = (float*)malloc(N * sizeof(N * sizeof(float)));
        printf("Ingrese su renglón %d: \n", i+1);
        for(int j = 0; j < N; j++){

            scanf("%f", &matriz[i][j]);       
        }

        printf("Ahora ingrese la entrada %d de su vector b: ", i+1);
        scanf("%f", &b[i]);
    }

    
        
    float* x = SolMatrizL(matriz, b, N);

    printf("Su vector solución es: \n");
    for(int i = 0; i < N; i++){

        printf("| %.3f |\n", x[i]);
    }

    return 0;
}
