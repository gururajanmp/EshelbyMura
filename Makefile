CC = gcc
LFLAGS = -lgsl -lgslcblas -lm -g 
HDR = ./headers
SRC = src
OBJ = obj
CFLAGS = -I$(HDR) -O3

_DEPS = functions.h
DEPS =  $(patsubst %,$(HDR)/%,$(_DEPS))

VPATH = src

TARGET = InclAni

sources = $(wildcard $(SRC)/*.c)
objects = $(sources:$(SRC)/%.c=$(OBJ)/%.o)

$(TARGET): $(objects)
	$(CC) $(objects) $(CFLAGS) $(LFLAGS) -o $@

$(OBJ)/%.o: $(SRC)/%.c | $(OBJ)
	$(CC) $(CFLAGS) -c $< -o $@

$(OBJ):
	mkdir -p $(OBJ)

clean:
	rm -rf obj/*.o InclAni
