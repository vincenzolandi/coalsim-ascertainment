CC ?= gcc
CFLAGS ?= -O3
PROGRAMS = bin/coalsim bin/coalsim_pool bin/pool_stats

all: $(PROGRAMS)

bin/%: src/%.c
	@mkdir -p bin
	$(CC) $(CFLAGS) -o $@ $< -lm

clean:
	rm -rf bin

.PHONY: all clean
