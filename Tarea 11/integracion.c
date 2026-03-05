#include<math.h>
#include<stdlib.h>
#include<stdio.h>

//Newton cotas abiertas n=0, pide apuntador a función e intervalo de integración
double Newton_Cotas_abiertas_n0(double (*function)(double), double a, double b){
    double h = (b - a) / 2;
    return 2 * h * function(a + h);
}

//Newton cotas abiertas n=1, pide apuntador a función e intervalo de integración
double Newton_Cotas_abiertas_n1(double (*function)(double), double a, double b){
    double h = (b - a) / 3;
    return (3*h/2)*(function(a + h) + function(a + 2*h));
}

//Newton cotas abiertas n=2, pide apuntador a función e intervalo de integración
double Newton_Cotas_abiertas_n2(double (*function)(double), double a, double b){
    double h = (b - a) / 4;
    return (4*h / 3)*(2*function(a + h) - function(a + 2*h) + 2*function(a + 3*h));
}

//Newton cotas abiertas n=3, pide apuntador a función e intervalo de integración
double Newton_Cotas_abiertas_n3(double (*function)(double), double a, double b){
    double h = (b - a) / 5;
    return (5 * h / 24)*(11*function(a + h) + function(a + 2*h) + function(a + 3*h) + 11*function(a + 4*h));
}

//Newton cotas cerradas n=1, pide apuntador a función e intervalo de integración
double Newton_Cotas_cerradas_n1(double (*function)(double), double a, double b){
    double h = (b - a);
    return (h / 2) * (function(a) + function(b));
}

//Newton cotas cerradas n=2, pide apuntador a función e intervalo de integración
double Newton_Cotas_cerradas_n2(double (*function)(double), double a, double b){
    double h = (b - a)/ 2;
    return (h / 3) * (function(a) + 4*function(a + h) + function(b));
}

//Newton cotas cerradas n=3, pide apuntador a función e intervalo de integración
double Newton_Cotas_cerradas_n3(double (*function)(double), double a, double b){
    double h = (b - a)/ 3;
    return (3*h / 8) * (function(a) + 3*function(a + h) + 3*function(a + 2*h) + function(b));
}

//Newton cotas cerradas n=4, pide apuntador a función e intervalo de integración
double Newton_Cotas_cerradas_n4(double (*function)(double), double a, double b){
    double h = (b - a)/ 4;
    return (2*h / 45) * (7*function(a) + 32*function(a + h) + 12*function(a + 2*h) + 32*function(a + 3*h) + 7*function(b));
}

//función para hacer el cambio de límites en la cuadratura gaussiana
double transf_limits_int(double a, double b, double x){
    return ((b - a)*x + (b + a)) / 2;
}

//Formula para cuadratura Gaussiana n=1, pide apuntador a función e intervalo de integración
double cuad_gauss_n1(double (*function)(double), double a, double b){
    double x = 2 * function(transf_limits_int(a, b, (b+a)/2)) * (b-a)/2;
    return x;
}

//Formula para cuadratura Gaussiana n=2, pide apuntador a función e intervalo de integración
double cuad_gauss_n2(double (*function)(double), double a, double b){
    double roots[] = {0.5773502692,-0.5773502692};
    double coef[] = {1.0, 1.0};
    double result = 0;
    for(int i = 0; i < 2; i++){
        result += (coef[i] * (function(transf_limits_int(a, b, roots[i]))*(b - a) / 2));
    }
    return result;
}

//Formula para cuadratura Gaussiana n=3, pide apuntador a función e intervalo de integración
double cuad_gauss_n3(double (*function)(double), double a, double b){
    double roots[] = {0.7745966692, 0.0, -0.7745966692};
    double coef[] = {0.5555555556, 0.8888888889, 0.5555555556};
    double result = 0;
    for(int i = 0; i < 3; i++){
        result += (coef[i] * (function(transf_limits_int(a, b, roots[i]))*(b - a) / 2));
    }
    return result;
}

//Formula para cuadratura Gaussiana n=4, pide apuntador a función e intervalo de integración
double cuad_gauss_n4(double (*function)(double), double a, double b){
    double roots[] = {0.8611363116, 0.3399810436, -0.3399810436, -0.8611363116};
    double coef[] = {0.3478548451, 0.6521451549, 0.6521451549, 0.3478548451};
    double result = 0;
    for(int i = 0; i < 4; i++){
        result += (coef[i] * (function(transf_limits_int(a, b, roots[i]))*(b - a) / 2));
    }
    return result;
}

//Formula para cuadratura Gaussiana n=5, pide apuntador a función e intervalo de integración
double cuad_gauss_n5(double (*function)(double), double a, double b){
    double roots[] = {0.9061798459, 0.5384693101, 0.0, -0.5384693101, -0.9061798459};
    double coef[] = {0.2369268850, 0.4786286705, 0.5688888889, 0.4786286705, 0.2369268850};
    double result = 0;
    for(int i = 0; i < 5; i++){
        result += (coef[i] * (function(transf_limits_int(a, b, roots[i]))*(b - a) / 2));
    }
    return result;
}

//Función para llamar a todos los métodos de integración e imprimir en consola
void Integra_Esto(double (*function)(double), double a, double b){
    printf("Las integrales de su función en el intervalo (%lf, %lf) son: \n", a, b);
    printf("Para Newton cotas abiertas:\n");
    printf("N = 0: %lf\n", Newton_Cotas_abiertas_n0(function, a, b));
    printf("N = 1: %lf\n", Newton_Cotas_abiertas_n1(function, a, b));
    printf("N = 2: %lf\n", Newton_Cotas_abiertas_n2(function, a, b));
    printf("N = 3: %lf\n", Newton_Cotas_abiertas_n3(function, a, b));
    printf("Para Newton cotas cerradas:\n");
    printf("N = 1: %lf\n", Newton_Cotas_cerradas_n1(function, a, b));
    printf("N = 2: %lf\n", Newton_Cotas_cerradas_n2(function, a, b));
    printf("N = 3: %lf\n", Newton_Cotas_cerradas_n3(function, a, b));
    printf("N = 4: %lf\n", Newton_Cotas_cerradas_n4(function, a, b));
    printf("Para Cuadratura Gaussiana:\n");
    printf("N = 1: %lf\n", cuad_gauss_n1(function, a, b));
    printf("N = 2: %lf\n", cuad_gauss_n2(function, a, b));
    printf("N = 3: %lf\n", cuad_gauss_n3(function, a, b));
    printf("N = 4: %lf\n", cuad_gauss_n4(function, a, b));
    printf("N = 5: %lf\n", cuad_gauss_n5(function, a, b));

}

void Integra_Esto_to_file(double (*function)(double), double a, double b, FILE *archivo){
    fprintf(archivo, "Las integrales de su función en el intervalo (%lf, %lf) son: \n", a, b);
    fprintf(archivo, "Para Newton cotas abiertas:\n");
    fprintf(archivo, "N = 0: %lf\n", Newton_Cotas_abiertas_n0(function, a, b));
    fprintf(archivo, "N = 1: %lf\n", Newton_Cotas_abiertas_n1(function, a, b));
    fprintf(archivo, "N = 2: %lf\n", Newton_Cotas_abiertas_n2(function, a, b));
    fprintf(archivo, "N = 3: %lf\n", Newton_Cotas_abiertas_n3(function, a, b));
    fprintf(archivo, "Para Newton cotas cerradas:\n");
    fprintf(archivo, "N = 1: %lf\n", Newton_Cotas_cerradas_n1(function, a, b));
    fprintf(archivo, "N = 2: %lf\n", Newton_Cotas_cerradas_n2(function, a, b));
    fprintf(archivo, "N = 3: %lf\n", Newton_Cotas_cerradas_n3(function, a, b));
    fprintf(archivo, "N = 4: %lf\n", Newton_Cotas_cerradas_n4(function, a, b));
    fprintf(archivo, "Para Cuadratura Gaussiana:\n");
    fprintf(archivo, "N = 1: %lf\n", cuad_gauss_n1(function, a, b));
    fprintf(archivo, "N = 2: %lf\n", cuad_gauss_n2(function, a, b));
    fprintf(archivo, "N = 3: %lf\n", cuad_gauss_n3(function, a, b));
    fprintf(archivo, "N = 4: %lf\n", cuad_gauss_n4(function, a, b));
    fprintf(archivo, "N = 5: %lf\n", cuad_gauss_n5(function, a, b));

}