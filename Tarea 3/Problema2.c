/*
Fecha: Septiembre 2023
Alumno: Jaime Alejandro Stack Sánchez
Materia: Métodos Numéricos
Descripción del programa: resuelve una matriz triangular superior (no revisa si tiene solución)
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



int main(){

    int N;

    printf("Ingrese la dimensión de su matriz triangular superior: ");
    scanf("%d", &N);
    float** matriz = (float**)malloc(N * sizeof(float*));
    float b[N];
    printf("A continuación ingresará los renglones de su matríz triangular superior y el vector b: \n");
    
    for(int i = 0; i < N; i++){

        matriz[i] = (float*)malloc(N * sizeof(N * sizeof(float)));
        printf("Ingrese su renglón %d: \n", i+1);
        for(int j = 0; j < N; j++){

            scanf("%f", &matriz[i][j]);       
        }

        printf("Ahora ingrese la entrada %d de su vector b: ", i+1);
        scanf("%f", &b[i]);
    }

    
        
    float* x = SolMatrizU(matriz, b, N);

    printf("Su vector solución es: \n");
    for(int i = 0; i < N; i++){

        printf("| %.3f |\n", x[i]);
    }

    return 0;
}