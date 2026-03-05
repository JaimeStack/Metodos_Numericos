#if !defined(INTEGRACION_H)
#define INTEGRACION_H
#include <stdlib.h>
#include <stdio.h>
#include <math.h>

//Newton cotas abiertas n=0, pide apuntador a función e intervalo de integración
double Newton_Cotas_abiertas_n0(double (*function)(double), double a, double b);

//Newton cotas abiertas n=1, pide apuntador a función e intervalo de integración
double Newton_Cotas_abiertas_n1(double (*function)(double), double a, double b);

//Newton cotas abiertas n=2, pide apuntador a función e intervalo de integración
double Newton_Cotas_abiertas_n2(double (*function)(double), double a, double b);

//Newton cotas abiertas n=3, pide apuntador a función e intervalo de integración
double Newton_Cotas_abiertas_n3(double (*function)(double), double a, double b);

//Newton cotas cerradas n=1, pide apuntador a función e intervalo de integración
double Newton_Cotas_cerradas_n1(double (*function)(double), double a, double b);

//Newton cotas cerradas n=2, pide apuntador a función e intervalo de integración
double Newton_Cotas_cerradas_n2(double (*function)(double), double a, double b);

//Newton cotas cerradas n=3, pide apuntador a función e intervalo de integración
double Newton_Cotas_cerradas_n3(double (*function)(double), double a, double b);

//Newton cotas cerradas n=4, pide apuntador a función e intervalo de integración
double Newton_Cotas_cerradas_n4(double (*function)(double), double a, double b);

//función para hacer el cambio de límites en la cuadratura gaussiana
double transf_limits_int(double a, double b, double x);

//Formula para cuadratura Gaussiana n=1, pide apuntador a función e intervalo de integración
double cuad_gauss_n1(double (*function)(double), double a, double b);

//Formula para cuadratura Gaussiana n=2, pide apuntador a función e intervalo de integración
double cuad_gauss_n2(double (*function)(double), double a, double b);

//Formula para cuadratura Gaussiana n=3, pide apuntador a función e intervalo de integración
double cuad_gauss_n3(double (*function)(double), double a, double b);

//Formula para cuadratura Gaussiana n=4, pide apuntador a función e intervalo de integración
double cuad_gauss_n4(double (*function)(double), double a, double b);


//Función para llamar a todos los métodos de integración e imprimir en consola
void Integra_Esto(double (*function)(double), double a, double b);
void Integra_Esto_to_file(double (*function)(double), double a, double b, FILE *archivo);

#endif // INTEGRACION_H
