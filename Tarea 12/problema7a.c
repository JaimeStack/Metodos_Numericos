#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include "linalg.h"
#include "solvers.h"
#include "derivacion.h"

/*
Las funciones que se van a llamar para solucionar el sistema de ecuaciones se encuentran en solvers, y las funciones
como jacobiano y hessiano se encuentran en derivacion
las demás se encuentran en linalg :)
*/

/////////////////////Funciones para Newton y Broyden//////////////////////////////////////
double fun_1(double *x){
    return x[0] + x[1] - 3;
}

double fun_2(double *x){
    return pow(x[0], 2) + pow(x[1], 2) - 9;
}
//////////////////////////////////////////////////////////////////////////////////////////

////////////////////Funciones para punto fijo////////////////////////////////////////////
double fun_1_pf(double *x){
    return 3 - x[1];
}

double fun_2_pf(double *x){
    return sqrt(9 - pow(x[0], 2));
}
/////////////////////////////////////////////////////////////////////////////////////////

/////////////////////Función para gradiente conjugado///////////////////////////////////
double fun_grad_conj(double *x){
    return pow(x[0] + x[1] - 3, 2) + pow( pow(x[0], 2) + pow(x[1], 2) - 9, 2 );
}
///////////////////////////////////////////////////////////////////////////////////////


int main(){
    double (*function_array_NB[])(double*) = {fun_1, fun_2};
    double (*function_array_pf[])(double*) = {fun_1_pf, fun_2_pf};
    int num_var = 2;
    double x0[] = {1.0, 5.0};
    double *x_pf = (double*)calloc(num_var, sizeof(double));
    double *x_N = (double*)calloc(num_var, sizeof(double));
    double *x_B = (double*)calloc(num_var, sizeof(double));
    double *x_Gc = (double*)calloc(num_var, sizeof(double));

    punto_fijo_nolin(function_array_pf, num_var, x0, x_pf);
    Newton_nolin(function_array_NB, num_var, x0, x_N);
    Broyden(function_array_NB, num_var, x0, x_B);
    Grad_Conj_nolin(fun_grad_conj, num_var, x0, x_Gc);

    //Imprimamos en un archivo
    {
        char nombreArchivo[50];
        sprintf(nombreArchivo, "OUT/problema7a.txt");
        FILE *archivo = fopen(nombreArchivo, "w");
        if (archivo == NULL)
        {
            fprintf(stderr, "No se pudo abrir el archivo %s.\n", nombreArchivo);
            exit(1);
        }
        fprintf(archivo, "Solución por medio del método de punto fijo: (");
        for(int i = 0; i < num_var-1; i++){
            fprintf(archivo, "%lf, ", x_pf[i]);
        }
        fprintf(archivo, "%lf)\n", x_pf[num_var - 1]);
        fprintf(archivo, "Solución por medio del método de Newton: (");
        for(int i = 0; i < num_var-1; i++){
            fprintf(archivo, "%lf, ", x_N[i]);
        }
        fprintf(archivo, "%lf)\n", x_N[num_var - 1]);
        fprintf(archivo, "Solución por medio del método de Broyden: (");
        for(int i = 0; i < num_var-1; i++){
            fprintf(archivo, "%lf, ", x_B[i]);
        }
        fprintf(archivo, "%lf)\n", x_B[num_var - 1]);
        fprintf(archivo, "Solución por medio del método del gradiente conjugado: (");
        for(int i = 0; i < num_var-1; i++){
            fprintf(archivo, "%lf, ", x_Gc[i]);
        }
        fprintf(archivo, "%lf)\n", x_Gc[num_var - 1]);
        fclose(archivo);
    }




    free(x_pf);
    free(x_N);
    free(x_B);
    free(x_Gc);

}