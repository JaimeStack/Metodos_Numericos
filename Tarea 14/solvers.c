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
    freeMatrix(jacobiano, num_var);    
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

    freeMatrix(A, num_var);
    free(s);
    free(z);
    free(v);
    free(w);
    free(y);
    free(u);
    free(suma);
    freeMatrix(product, num_var);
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
    freeMatrix(A, num_var);
    free(p);
    free(q);
    free(s);
}


//Método para aprximar soluciones de ecuaciones diferenciales ordinarias
//pide puntero a la función (dy/dx = f(x,y)), punto inicial, incremento e intervalo 
double **euler_df(double(function)(double*), double *x0, double h, double a, double b){
    int n = ((b - a) / h) + 1;
    double **result = createMatrix0s(n, 2); //guardaré xi yi
    result[0][0] = x0[0]; //x0 tiene (x,y) inicial
    result[0][1] = x0[1];

    for(int i = 1; i < n; i++){
        result[i][0] = result[i - 1][0] + h;
        result[i][1] = result[i - 1][1] + function(result[i - 1])*h;
    }

    return result;
}

//Método para aprximar soluciones de ecuaciones diferenciales ordinarias
//pide puntero a la función (dy/dx = f(x,y)), punto inicial, incremento e intervalo 
double **Heun_df(double(function)(double*), double *x0, double h, double a, double b){
    int n = ((b - a) / h) + 1;
    double **result = createMatrix0s(n, 2); //guardaré xi yi
    result[0][0] = x0[0]; //x0 tiene (x,y) inicial
    result[0][1] = x0[1];
    double x_ast[2] = {0, 0}; //va a guardar (xi, yi*)


    for(int i = 1; i < n; i++){
        result[i][0] = result[i - 1][0] + h;
        x_ast[0] = result[i][0];    //xi
        x_ast[1] = result[i - 1][1] + function(result[i - 1])*h; //yi*
        result[i][1] = result[i - 1][1] + (h / 2.0) * (function(result[i - 1]) + function(x_ast));
    }

    return result;
}

//Método para aprximar soluciones de ecuaciones diferenciales ordinarias
//pide puntero a la función (dy/dx = f(x,y)), punto inicial, incremento e intervalo 
double **Taylor2_df(double(function)(double*), double *x0, double h, double a, double b){
    int n = ((b - a) / h) + 1;
    double k = 0.01;
    double **result = createMatrix0s(n, 2); //guardaré xi yi
    result[0][0] = x0[0]; //x0 tiene (x,y) inicial
    result[0][1] = x0[1];

    for(int i = 1; i < n; i++){
        result[i][0] = result[i - 1][0] + h;
        result[i][1] = result[i - 1][1] + function(result[i - 1])*h + 
        (h*h / 2) *( mult_var_dev_centered_index(function, result[i - 1], k, 0) 
        + mult_var_dev_centered_index(function, result[i - 1], k, 1) * function(result[i - 1]));
    }

    return result;
}

//Método para aprximar soluciones de ecuaciones diferenciales ordinarias
//pide puntero a la función (dy/dx = f(x,y)), punto inicial, incremento e intervalo 
double **RK4_df(double(function)(double*), double *x0, double h, double a, double b){
    int n = ((b - a) / h) + 1;
    double **result = createMatrix0s(n, 2); //guardaré xi yi
    double k1 = 0;
    double k2 = 0;
    double k3 = 0;
    double k4 = 0;
    double x_ast[2] = {0, 0}; //va a guardar (xi + h's, yi + h's)
    result[0][0] = x0[0]; //x0 tiene (x,y) inicial
    result[0][1] = x0[1];

    for(int i = 1; i < n; i++){
        result[i][0] = result[i - 1][0] + h;

        k1 = function(result[i - 1]); //f(x, y)

        x_ast[0] = result[i - 1][0] + (h / 2.0);
        x_ast[1] = result[i - 1][1] + (h / 2.0) * k1;
        k2 = function(x_ast);

        x_ast[1] = result[i - 1][1] + (h / 2.0) * k2;
        k3 = function(x_ast);

        x_ast[0] = result[i - 1][0] + h;
        x_ast[1] = result[i - 1][1] + h * k3;
        k4 = function(x_ast);

        result[i][1] = result[i - 1][1] + (h / 6.0) * (k1 + 2*k2 + 2*k3 + k4);
    }

    return result;
}


//Método para aprximar soluciones de ecuaciones diferenciales ordinarias
//pide puntero a las funciones f(t, \vec{x}), punto inicial, incremento, intervalo y número de variables dependientes 
double **euler_df_vec(double(*function_array[])(double*), double *x0, double h, double a, double b, int num_var){
    int n = ((b - a) / h) + 1;
    double **result = createMatrix0s(n, num_var); //guardaré xi yi
    for(int i = 0; i < num_var; i++){
        result[0][i] = x0[i];
    }

    for(int i = 1; i < n; i++){
        result[i][0] = result[i - 1][0] + h;
        for(int k = 0; k < num_var - 1; k++){
            result[i][k + 1] = result[i - 1][k + 1] + function_array[k](result[i - 1])*h;
        }
    }

    return result;
}

//Método para aprximar soluciones de ecuaciones diferenciales ordinarias
//pide puntero a las funciones f(t, \vec{x}), punto inicial, incremento, intervalo y número de variables dependientes 
double **RK4_df_vec(double(*function_array[])(double*), double *x0, double h, double a, double b, int num_var){
    int n = ((b - a) / h) + 1;
    double **result = createMatrix0s(n, num_var); //guardaré xi yi
    double *k1 = (double*)calloc(num_var, sizeof(double));
    double *k2 = (double*)calloc(num_var, sizeof(double));
    double *k3 = (double*)calloc(num_var, sizeof(double));
    double *k4 = (double*)calloc(num_var, sizeof(double));
    double *x_ast = (double*)calloc(num_var, sizeof(double)); //va a guardar (xi + h's, yi + h's)
    for(int i = 0; i < num_var; i++){
        result[0][i] = x0[i];
    }
    

    for(int i = 1; i < n; i++){
        result[i][0] = result[i - 1][0] + h;
            for(int j = 0; j < num_var - 1; j++){
                k1[j] = function_array[j](result[i - 1]); //f(x, y)
            }
            
            x_ast[0] = result[i - 1][0];
            x_ast[0] += (h/2.0);
            for(int j = 0; j < num_var - 1; j++){
                x_ast[j + 1] = result[i - 1][j + 1] + (h / 2.0)*k1[j];
            }

            for(int j = 0; j < num_var - 1; j++){
                k2[j] = function_array[j](x_ast);
            }

            
            for(int j = 0; j < num_var - 1; j++){
                x_ast[j + 1] = result[i - 1][j + 1] + (h / 2.0)*k2[j];
            }

            for(int j = 0; j < num_var - 1; j++){
                k3[j] = function_array[j](x_ast);
            }
            x_ast[0] = result[i - 1][0] + h;
            for(int j = 0; j < num_var - 1; j++){
                x_ast[j + 1] = result[i - 1][j + 1] + 1 + h*k3[j];
            }
            
            for(int j = 0; j < num_var - 1; j++){
                k4[j] = function_array[j](x_ast);
            }
            
            for(int j = 0; j < num_var - 1; j++){
                result[i][j + 1] = result[i - 1][j + 1] + (h / 6.0) * (k1[j] + 2*k2[j] + 2*k3[j] + k4[j]);
            }

    }

    free(k1);
    free(k2);
    free(k3);
    free(k4);
    free(x_ast);

    return result;
}

//Método para aprximar soluciones de ecuaciones diferenciales ordinarias
//pide puntero a las funciones f(t, \vec{x}), punto inicial, incremento, intervalo y número de variables dependientes 
double **Heun_df_vec(double(*function_array[])(double*), double *x0, double h, double a, double b, int num_var){
    int n = ((b - a) / h) + 1;
    double **result = createMatrix0s(n, num_var); //guardaré xi yi
    for(int i = 0; i < num_var; i++){
        result[0][i] = x0[i];
    }
    result[0][0] = x0[0]; //x0 tiene (x,y) inicial
    result[0][1] = x0[1];
    double *x_ast = (double*)calloc(num_var, sizeof(double)); //va a guardar (xi + h's, yi + h's)


    for(int i = 1; i < n; i++){
        result[i][0] = result[i - 1][0] + h;
        x_ast[0] = result[i][0];
        for(int j = 0; j < num_var - 1; j++){
            x_ast[j + 1] = result[i - 1][j + 1] + h*function_array[j](result[i - 1]);
        }

        for(int j = 0; j < num_var - 1; j++){
            result[i][j + 1] = result[i - 1][j + 1] + (h / 2.0) * (function_array[j](result[i - 1]) + function_array[j](x_ast));
        }
    }

    return result;
}

//Método para aprximar soluciones de ecuaciones diferenciales ordinarias
//pide puntero a la función (dy/dx = f(x,y)), punto inicial, incremento e intervalo 
double **Taylor2_df_vec(double(*function_array[])(double*), double *x0, double h, double a, double b, int num_var){
    int n = ((b - a) / h) + 1;
    double k = 0.01;
    double **result = createMatrix0s(n, num_var); //guardaré xi yi
    for(int i = 0; i < num_var; i++){
        result[0][i] = x0[i];
    }
    double suma = 0;

    for(int i = 1; i < n; i++){
        result[i][0] = result[i - 1][0] + h;

        for(int j = 0; j < num_var - 1; j++){

            result[i][j + 1] = result[i - 1][j + 1] + function_array[j](result[i - 1])*h;
            suma = 0;
            for(int l = 0; l < num_var - 1; l++){
                suma += mult_var_dev_centered_index(function_array[l], result[i - 1], k, l + 1) * 
                    function_array[l](result[i - 1]);
            }
            result[i][j + 1] += (h*h / 2.0)*suma;
        }


        
    }

    return result;
}

