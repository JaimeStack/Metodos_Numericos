# Definición de variables
CC = gcc
CFLAGS = -Wall -Wextra -std=c99
LIBS = solvers.c linalg.c derivacion.c integracion.c
HEADERS = solvers.h linalg.h derivacion.h integracion.h

# Regla por defecto para compilar cualquier programa
%: %.c $(LIBS) $(HEADERS)
	$(CC) $(CFLAGS) -o $@ $< $(LIBS) -lm

.PHONY: clean

clean:
	rm -f *~ *.o

