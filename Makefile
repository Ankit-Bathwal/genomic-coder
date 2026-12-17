CC ?= gcc
CFLAGS ?= -O2

genomic: src/genomic.c
	$(CC) $(CFLAGS) -o $@ $< -lm

bench: genomic
	python3 bench/gen_data.py
	python3 bench/bench.py

clean:
	rm -f genomic
	rm -rf data

.PHONY: bench clean
