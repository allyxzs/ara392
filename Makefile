# Makefile do ARA 392 — Teoria das distribuições em Oz (Mozart).

.PHONY: build test demo grafico serve clean

build:
	./bin/ara392 --version

test:
	sh tests/testes.sh

demo:
	./bin/ara392 demo

grafico:
	./bin/ara392 grafico > assets/grafico.svg

serve:
	python3 src/web.py 3920

clean:
	rm -rf build
