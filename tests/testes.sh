#!/bin/sh
# Testes de integração do ARA 392.
set -eu
cd "$(dirname "$0")/.."
falhas=0
total=0
conferir() {
    total=$((total + 1))
    if [ "$1" = "$2" ]; then
        :
    else
        falhas=$((falhas + 1))
        echo "FALHOU: $3 (esperado [$2], obtido [$1])"
    fi
}
contem() {
    total=$((total + 1))
    case "$1" in
        *"$2"*) : ;;
        *) falhas=$((falhas + 1)); echo "FALHOU: $3 não contém [$2]" ;;
    esac
}

conferir "$(./bin/ara392 --version)" "ARA 392 1.0.0" "versão"
demo=$(./bin/ara392 demo)
contem "$demo" "pareamento = 0.967221" "demo delta eps 0.25"
contem "$demo" "pareamento = 0.998041" "demo delta eps 0.0625"
contem "$demo" "= psi(0) = 1" "demo H'=delta"
contem "$demo" "sign' = 2 delta" "demo sign"
contem "$demo" "(f*g)(0) numérico = 0.178412" "demo convolução gaussiana"
contem "$demo" "delta_eps^ (xi)" "demo fourier"
contem "$demo" "SOLUÇÕES FUNDAMENTAIS" "demo fundamental"
contem "$(./bin/ara392 delta 0.5)" "altura no centro" "delta 0.5"
contem "$(./bin/ara392 heaviside)" "H_eps(0.00) = 0.500000" "heaviside"
contem "$(./bin/ara392 derivadas)" "Sokhotski" "derivadas"
contem "$(./bin/ara392 convolucao)" "(caixa*caixa)(0.00) numérico = 2.000000" "convolução"
contem "$(./bin/ara392 fourier)" "0.539641" "fourier"
contem "$(./bin/ara392 fundamental)" "cone de luz" "fundamental"
contem "$(./bin/ara392 api resumo)" '"linguagem":"Oz (Mozart 2.0.1)"' "api resumo"
contem "$(./bin/ara392 api delta 0.25)" '"pareamento_psi":0.967221' "api delta"
contem "$(./bin/ara392 api fourier)" '"delta_eps_0_25_xi_1":0.539641' "api fourier"
contem "$(./bin/ara392 pagina)" "ONDAS LONGAS" "página"
contem "$(./bin/ara392 ajuda)" "grafico" "ajuda"

# grafico.svg gerado pelo núcleo deve ser byte-idêntico ao versionado
./bin/ara392 grafico > build/grafico-teste.svg
total=$((total + 1))
if ! cmp -s build/grafico-teste.svg assets/grafico.svg; then
    falhas=$((falhas + 1)); echo "FALHOU: grafico.svg difere do gerado"
fi
rm -f build/grafico-teste.svg

# testes internos em Oz
./bin/ara392 testes > build/testes-teste.txt
contem "$(cat build/testes-teste.txt)" "passaram" "testes Oz"
total=$((total + 1))
if grep -q "FALHOU" build/testes-teste.txt; then
    falhas=$((falhas + 1)); echo "FALHOU: testes internos Oz"
fi
rm -f build/testes-teste.txt

echo "Integração: $((total - falhas))/$total passaram"
[ "$falhas" -eq 0 ]
