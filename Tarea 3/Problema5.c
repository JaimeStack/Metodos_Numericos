#include<stdio.h>
#include<stdlib.h>
#include<math.h>

//función que intercambia dos renglones cualesquiera en una matriz A
//ren1 intercambia lugar con ren2
double** InterReng(double** matriz, int ren1, int ren2){

    double* ptr = matriz[ren1];

    matriz[ren1] = matriz[ren2];

    matriz[ren2] = ptr;

    

    return matriz;    
}

//lo mismo pero con el vector b Ax =b
double* InterRenb(double *b, int ren1, int ren2){

    double ptr = b[ren1];

    b[ren1] = b[ren2];

    b[ren2] = ptr;

    return b;
}

//función para devolver el vector solución:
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

//función que construye el sistema triangular superior y lo resuelve utilizando la función SolMatrizU
double *ConstMatrizU(double** matriz, double* b, int N){

    
    //matriz donde guardaré l
    double** l = (double**)malloc(N * sizeof(double*));

    //creo los renglones de la matriz
    for(int i = 0; i < N; i++){

        l[i] = (double*)malloc(N * sizeof(N * sizeof(double)));
    }

    //creamos variables para el pivoteo donde guardaremos el valor del pivote y del renglón
    int max_row;
    double max_val;
    for (int k = 0; k < N - 1; k++) {
        // Encuentra el elemento pivotante y realiza el pivoteo parcial si es necesario
        max_row = k;
        max_val = fabs(matriz[k][k]);
        for (int i = k + 1; i < N; i++) {
            if (fabs(matriz[i][k]) > max_val) {
                max_row = i;
                max_val = fabs(matriz[i][k]);
            }
        }

        //algoritmo para convertir a la matriz en una triangular superior visto en clase
        for(int i = k + 1; i < N; i++){

            l[i][k] = matriz[i][k] / matriz[k][k];

            for(int j = k + 1; j < N; j++){

                matriz[i][j] = matriz[i][j] - l[i][k] * matriz[k][j];
            }

            b[i] = b[i] - l[i][k] * b[k];
        }
    }

    //Creo mi vector solución utilizando la nueva matriz, el nuevo vecto b y la función del problema 2
    double* x = SolMatrizU(matriz, b, N);
    
    return x;
}


int main(){

    int N;

    printf("Ingrese la dimensión de su matriz: ");
    scanf("%d", &N);
    double** matriz = (double**)malloc(N * sizeof(double*));
    double b[N];
    printf("A continuación ingresará los renglones de su matríz y el vector b: \n");
    
    for(int i = 0; i < N; i++){

        matriz[i] = (double*)malloc(N * sizeof(N * sizeof(double)));
        printf("Ingrese su renglón %d: \n", i+1);
        for(int j = 0; j < N; j++){

            scanf("%lf", &matriz[i][j]);       
        }

        printf("Ahora ingrese la entrada %d de su vector b: ", i+1);
        scanf("%lf", &b[i]);
    }

    
        
    double* x = ConstMatrizU(matriz, b, N);

    printf("Su vector solución es: \n");
    for(int i = 0; i < N; i++){

        printf("| %.lf |\n", x[i]);
    }

    return 0;
}
