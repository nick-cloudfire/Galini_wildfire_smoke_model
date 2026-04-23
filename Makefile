FC      = gfortran
FFLAGS  = -fopenmp -O2 -Wall -Wextra -fcheck=all -g -fbacktrace
BIN     = bin/galini
SRCS    = src/galini_vars.f95 \
          src/galini_namelists.f95 \
		  src/galini_subs.f95 \
          src/galini_io.f95 \
		  src/galini_atmoStab.f95 \
          src/galini.f95

.PHONY: all run clean

all: $(BIN)

$(BIN): $(SRCS)
	mkdir -p bin
	$(FC) $(FFLAGS) $(SRCS) -o $(BIN)
	rm -f **/*.mod *.mod
	
run: $(BIN)
	./$(BIN)

clean:
	rm -f $(BIN) **/*.mod *.mod