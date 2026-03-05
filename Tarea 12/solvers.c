#include "solvers.h"
#include<math.h>
#include "linalg.h"
#include "derivacion.h"


// Función para devolver el vector solución de una matriz triangular inferior:
double *SolMatrizL(double** A, double *b, int N) {
    // Crear el arreglo x donde guardaremos la solución
    double* x = (double*)malloc(N * sizeof(double));

    // Sustitución hacia adelante para resolver Ly = b
    x[0] = b[0];
    for (int i = 1; i < N; i++) {
        double suma = 0;
        for (int j = 0; j < i; j++) {
            suma += A[i][j] * x[j];
        }
        x[i] = b[i] - suma;
    }

    return x;
}

// Función para devolver el vector solución de una matriz triangular superior:
double *SolMatrizU(double** A, double *b, int N) {
    // Crear el arreglo x donde guardaremos la solución
    double* x = (double*)malloc(N * sizeof(double));

    // Sustitución hacia atrás para resolver Ux = y, donde y es el resultado de SolMatrizL
    x[N - 1] = b[N - 1] / A[N - 1][N - 1];
    for (int i = N - 2; i >= 0; i--) {
        double suma = 0;
        for (int j = N - 1; j > i; j--) {
            suma += A[i][j] * x[j];
        }
        x[i] = (b[i] - suma) / A[i][i];
    }

    return x;
}

//factorización LU in place
void FactorizacionLU(double **A, int N) {
    for (int k = 0; k < N; k++) {
        for (int j = k; j < N; j++) {
            double suma = 0.0;
            for (int p = 0; p < k; p++) {
                suma += A[k][p] * A[p][j];
            }
            A[k][j] -= suma;
        }
        for (int i = k + 1; i < N; i++) {
            double suma = 0.0;
            for (int p = 0; p < k; p++) {
                suma += A[i][p] * A[p][k];
            }
            A[i][k] = (A[i][k] - suma) / A[k][k];
        }
    }
}

//función que resuelve el sistema de ecuaciones LU, dada A ya factorizada
double *SolLU(double **A, double *b, int N) {

    // Resolver Ly = b (donde y se almacena en la matriz b)
    double *y = SolMatrizL(A, b, N);

    // Resolver Ux = y (donde x es la solución final)
    double *x = SolMatrizU(A, y, N);

    free(y);
    return x;
}

/*
recuerda que pare resolver un sistema de ecuaciones LU se debe hacer: 
// Realizar la factorización LU en la misma matriz A
    FactorizacionLU(A, N);

    // Resolver Ly = b (donde y se almacena en la matriz b)
    double *y = SolMatrizL(A, b, N);

    // Resolver Ux = y (donde x es la solución final)
    double *x = SolMatrizU(A, y, N);
*/

// método para resolver ecuaciones lineales, es un método iterativo
double *Gauss_Seidel(double **matriz, double *b, int n)
{

    // declaro mis variables que utilizaré en el programa
    double toler = 1e-6;
    double *x_viejo = (double *)calloc(n, sizeof(double));
    double *x_nuevo = (double *)calloc(n, sizeof(double));
    int contador = 0;
    int iter_max = 10000;
    double valor = 1000000000;
    double suma;

    // asgino el valor inicial a mi vecto v_0
    for (int i = 0; i < n; i++)
    {

        x_viejo[i] = b[i] / matriz[i][i];
    }

    // ahora sí comenzamos el método iterativo
    while ((valor > toler) && (contador <= iter_max))
    {

        contador++;
        valor = 0;

        for (int i = 0; i < n; i++)
        {

            suma = 0;

            for (int j = 0; j < n; j++)
            {

                if (j < i)
                {

                    suma += matriz[i][j] * x_nuevo[j];
                }
                else if (j != i)
                {
                    suma += matriz[i][j] * x_viejo[j];
                }

            }

            // if (matriz[i][i] <= 2.22044604925031308085e-12) {
            //     perror("Error: División por cero en gauss seidel");
            //     exit(1);
            // }

            x_nuevo[i] = (b[i] - suma) / matriz[i][i];

            valor += fabs(x_viejo[i] - x_nuevo[i]);
        }


        for (int i = 0; i < n; i++)
        {
            x_viejo[i] = x_nuevo[i];
        }
    }
    
    if ((contador >= iter_max + 1) && (valor > toler))
    {
        printf("El método Gauss Seidel falló después de %d iteraciones.\n", contador);
    }

    free(x_viejo);

    return x_nuevo;
}

//calcula la factorización QR para una matriz cuadrada
//Si la matriz es singular de todos modos calcula alguna matriz Q, pero esto es incorrecto
void QRFact(double **matriz, int dim, double **Q, double **R)
{
    double *producto_punto = (double*)calloc(dim - 1, sizeof(double)); 
    //copiamos y transponemos A en Q, obtenemos QT
    transposeMatrix(matriz, Q, dim, dim);
    normalizeVector(Q[0], dim);

    for(int vec = 1; vec < dim; vec++){
        //calculo la proyección de los vectores
        for(int j = 0; j < vec; j++){
            producto_punto[j] = multiplyVV(Q[j], Q[vec], dim);
        }
        //Quito la contribución de los vectores anteriores
        for(int j = 0; j < vec; j++){
            for(int i = 0; i < dim; i++){
                Q[vec][i] -= (producto_punto[j] * Q[j][i]);
            }
        }
        //Normalizamos
        normalizeVector(Q[vec], dim);
    }
    free(producto_punto);

    //La matriz R se calcula haciendo QT A = R
    multiplyMMInMatrix(Q, dim, dim, matriz, dim, dim, R);
    // Transponemos QT
    transposeInPlace(Q, dim);
}


//función para calcular la solución a un sistema de ecuaciones no lineales, pide puntero a funciones, número de variables, punto donde evaluar y
//x dónde guarda la solución
void punto_fijo_nolin(double (*function_array[])(double*), int num_var, double *x0, double *x){
    double* x_new = (double*)calloc(num_var, sizeof(double)); //para guardar los valores
    int count = 0;  
    int limit = 1000;
    double tol = 1e-5;
    //copiamos el valor de x0 a x para iterar
    for(int i = 0; i < num_var; i++){
        x[i] = x0[i];
    }

    while(count < limit){
        //evaluamos punto fijo
        for(int i = 0; i < num_var; i++){
            x_new[i] = function_array[i](x);
        }
        //aplicamos la norma del supremo para comprobar si ya tenemos la solución
        if(norm_sup(x_new, x, num_var) <= tol){
            for(int i = 0; i < num_var; i++){
                x[i] = x_new[i];
            }
            break;
        }else{
            //si no entonces x toma x_new y sigue iterando
            count++;
            for(int i = 0; i < num_var; i++){
                x[i] = x_new[i];
            }
        }
    }

    if(count < limit){
        printf("Se calculó el mínimo de manera exitosa después de %d iteraciones :) \n", count);
    }else{
        printf("El método del punto fijo falló después de %d iteraciones \n", count);
    }
    free(x_new);
}

//Función para para calcular la solución a un sistema de ecuaciones no lineales, pide puntero a funciones, número de variables, punto donde evaluar y
//x dónde guarda la solución
void Newton_nolin(double (*function_array[])(double*), int num_var, double *x0, double *x){
    double* y;
    double* F = (double*)calloc(num_var, sizeof(double));
    double **jacobiano = createMatrix0s(num_var, num_var);
    double h = 0.00001;
    int count = 0;  
    int limit = 1000;
    double tol = 1e-5;
    //copiamos el valor de x0 a x para iterar
    for(int i = 0; i < num_var; i++){
        x[i] = x0[i];
    }

    while(count < limit){
        //creamos vector de evaluaciones -F
        for(int i = 0; i < num_var; i++){
            F[i] = -1.0*function_array[i](x);
        }

        //creamos jacobiano y resolvemos el sistema de ecuaciones
        void_Jacobiano(function_array, num_var, num_var, x, h, jacobiano);
        FactorizacionLU(jacobiano, num_var);
        y = SolLU(jacobiano, F, num_var);
        
        //Sumamos el incremento 
        for(int i = 0; i < num_var; i++){
            x[i] += y[i];
        }
        
        //si el incremento es pequeño ya terminamos
        if(fabs(vector_norm(y, num_var)) <= tol){
            free(y);
            break;
        }else{
            count++;
            free(y);
        }
    }

    if(count < limit){
        printf("Se calculó la solución del sistema de manera exitosa después de %d iteraciones :) \n", count);
    }else{
        printf("El método de Newton después de %d iteraciones \n", count);
    }
    free(F);
    freeMatrix(jacobiano, num_var, num_var);    
}

//Función para para calcular la solución a un sistema de ecuaciones no lineales, pide puntero a funciones, número de variables, punto donde evaluar y
//x dónde guarda la solución
void Broyden(double (*function_array[])(double*), int num_var, double *x0, double *x){
    for(int i = 0; i < num_var; i++){
        x[i] = x0[i];
    }
    double **A = createMatrix0s(num_var, num_var);
    double *s = (double*)calloc(num_var, sizeof(double));
    double *z = (double*)calloc(num_var, sizeof(double));
    double h = 0.01;
    int count = 0;  
    int limit = 1000;
    double tol = 1e-5;
    void_Jacobiano(function_array, num_var, num_var, x0, h, A);
    invertMatrixInPlace(A, num_var);
    double *v = (double*)calloc(num_var, sizeof(double));
    double *w = (double*)calloc(num_var, sizeof(double));
    double *y = (double*)calloc(num_var, sizeof(double));
    double p;
    double **product = createMatrix0s(num_var, num_var);
    double *u = (double*)calloc(num_var, sizeof(double));
    double *suma = (double*)calloc(num_var, sizeof(double));
    for(int i = 0; i < num_var; i++){
        v[i] = function_array[i](x);
    }
    void_multiplyMV(A, num_var, num_var, v, s);
    for(int i = 0; i < num_var; i++){
        s[i] *= -1.0;
    }

    for(int i = 0; i < num_var; i++){
        x[i] = x[i] + s[i];
    }
    
    while(count < limit){
        //guardamos v
        for(int i = 0; i < num_var; i++){
            w[i] = v[i];
        }
        //calculamos v de nuevo
        for(int i = 0; i < num_var; i++){
            v[i] = function_array[i](x);
        }

        for(int i = 0; i < num_var; i++){
            y[i] = v[i] - w[i];
        }

        void_multiplyMV(A, num_var, num_var, y, z);
        for(int i = 0; i < num_var; i++){
            z[i] *= -1.0;
        }

        p = -1.0 * multiplyVV(s, z, num_var);

        void_multiplyVM(A, num_var, num_var, s, u);

        for(int i = 0; i < num_var; i++){
            suma[i] = (s[i] + z[i]);
        }
        void_multiplyVVT(suma, u, num_var, product);
        for(int i = 0; i < num_var; i++){
            for(int j = 0; j < num_var; j++){
                product[i][j] /= p;
            }
        }

        for(int i = 0; i < num_var; i++){
            for(int j = 0; j < num_var; j++){
                A[i][j] += product[i][j];
            }
        }

        void_multiplyMV(A, num_var, num_var, v, s);
        for(int i = 0; i < num_var; i++){
            s[i] *= -1.0;
        }

        for(int i = 0; i < num_var; i++){
            x[i] = x[i] + s[i];
        }

        if(vector_norm(s, num_var) <= tol){
            break;
        }else{
            count++;
        }
    }

    if(count < limit){
        printf("Se calculó la solución del sistema de manera exitosa después de %d iteraciones :) \n", count);
    }else{
        printf("El método de Broyden después de %d iteraciones \n", count);
    }

    freeMatrix(A, num_var, num_var);
    free(s);
    free(z);
    free(v);
    free(w);
    free(y);
    free(u);
    free(suma);
    freeMatrix(product, num_var, num_var);
}

//Función para para calcular la minimización de una función, pide puntero a función, número de variables, punto donde evaluar y
//x dónde guarda la solución
void Grad_Conj_nolin(double (*function)(double*), int num_var, double *x0, double *x){
    for(int i = 0; i < num_var; i++){
        x[i] = x0[i];
    }
    double tol = 1e-5;
    double h = 0.01;
    int count = 0;  
    int limit = 4000;
    int k = 0;
    double **A = createMatrix0s(num_var, num_var); //Hessiano
    double *p = (double*)calloc(num_var, sizeof(double)); //gradiente
    double *q = (double*)calloc(num_var, sizeof(double)); //gradiente atrasado
    double *s = (double*)calloc(num_var, sizeof(double));
    double lambda = 0;
    double beta = 0;

    void_Hessiano(function, num_var, x, h, A);
    void_mult_var_dev_centered(function, x, h, num_var, p);
    void_mult_var_dev_centered(function, x, h, num_var, q);
    for(int i = 0; i <num_var; i++){
        s[i] = -1.0*p[i];
    }
    lambda = multiplyVV(p, p, num_var) / multiplyVMV(s, A, s, num_var);
    for(int i = 0; i < num_var; i++){
        x[i] = x[i] + lambda*s[i];
    }
    void_Hessiano(function, num_var, x, h, A);
    void_mult_var_dev_centered(function, x, h, num_var, p);

    while(count < limit){
        beta = multiplyVV(p, p, num_var) / multiplyVV(q, q, num_var);
        for(int i = 0; i <num_var; i++){
            s[i] = -1.0*p[i] + beta*s[i];
        }
        lambda = multiplyVV(p, p, num_var) / multiplyVMV(s, A, s, num_var);
        for(int i = 0; i < num_var; i++){
            x[i] = x[i] + lambda*s[i];
        }
        //guardo el gradiente anterior
        for(int i = 0; i < num_var; i++){
            q[i] = p[i];
        }
        void_Hessiano(function, num_var, x, h, A);
        void_mult_var_dev_centered(function, x, h, num_var, p);
        //revisamos la norma del gradiente para ver convergencia
        if(vector_norm(p, num_var) <= tol){
            break;
        }else{
            count++;
        }
    }

    if(count < limit){
        printf("Se calculó la solución del sistema de manera exitosa después de %d iteraciones :) \n", count);
    }else{
        printf("El método de gradiente conjugado no lineal falló después de %d iteraciones \n", count);
    }
    freeMatrix(A, num_var, num_var);
    free(p);
    free(q);
    free(s);
}
