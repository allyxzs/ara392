# ARA 392 — Teoria das distribuições em Oz

![logo](assets/logo.svg)

**O impulso, sintonizado**

![demo](assets/demo.gif)

Um dial de rádio antigo de válvulas, agulha parada em 392 kHz: o
delta de Dirac como um impulso sintonizado numa única frequência, o
degrau de Heaviside, derivadas fracas de funções que não são
deriváveis, convolução, Fourier de distribuições temperadas e
soluções fundamentais. Todo o núcleo matemático é escrito em **Oz**
(Mozart 2.0.1), a linguagem multiparadigma do Mozart Programming
System — cada identidade é verificada numericamente pelo pareamento
com uma função teste.

![print](assets/print.png)

![gráfico](assets/grafico.svg)

## Perguntas e respostas

| Pergunta | Resposta |
|---|---|
| O que é o delta de Dirac? | Não é função: é o funcional ⟨δ, φ⟩ = φ(0) sobre funções teste |
| ⟨δ_ε, ψ⟩ gaussiano, ε = 0,25, ψ bump com ψ(0)=1? | **0,967221** (→ 1 quando ε → 0; ε = 0,0625 dá 0,998041) |
| Massa de δ_ε? | Integral **1,000000** para todo ε; altura 1/(ε√π) = 2,256758 em ε = 0,25 |
| H′ (derivada fraca do degrau)? | **δ**: ⟨H′, ψ⟩ = −∫₀¹ ψ′ = 1,000000 |
| sign′ e \|x\|′? | sign′ = **2δ** (pareamento 2,000000); \|x\|′ = sign |
| ⟨δ′, f⟩, f(x) = x·e^(−x²)? | −f′(0) = **−1** (aproximação ε = 0,125: −0,977012) |
| x·δ e x·δ′? | x·δ = **0**; x·δ′ = **−δ** (pareamento −0,976096 em ε = 0,125) |
| log\|x\|′? | **pv(1/x)**: pareamento com f vale √π = 1,772454 |
| N(0,1) ∗ N(0,4) em 0? | N(0,5): **0,178412** = 1/√(10π); variâncias somam |
| Caixa ∗ caixa e H ∗ H? | Tenda max(0, 2−\|x\|) (vale 2, 1.5, 1 em 0, 0.5, 1); H∗H = **rampa** |
| δ̂ (Fourier, convenção e^(−2πixξ))? | **1**: δ_ε^(ξ) = e^(−π²ε²ξ²), ε = 0,25, ξ = 1 dá 0,539641 |
| e^(−πx²) é autodual? | Sim: em ξ = 1 vale e^(−π) = **0,043214** |
| Solução fundamental de d²/dx²? | E = \|x\|/2, com ⟨E, ψ′′⟩ = **1,000000** |
| De −u′′+u = δ? | E = e^(−\|x\|)/2, E(0) = 0,5, salto da derivada **−1** |
| Laplace 2D/3D e calor? | log r/(2π) (fluxo 1), −1/(4πr), núcleo do calor com variância 2t |

## Como rodar

Requer o Mozart 2.0.1 (release oficial). O lançador procura, nesta
ordem: `$MOZART_HOME`, `~/mozart-ara392/usr`, `./mozart/usr` e
`ozc`/`ozengine` no PATH. Sem instalar nada globalmente, dá para
extrair o `.deb` oficial numa pasta:

```sh
curl -sL -o /tmp/mozart2.deb \
  https://github.com/mozart/mozart2/releases/download/v2.0.1/mozart2-2.0.1-x86_64-linux.deb
mkdir -p ~/mozart-ara392
dpkg-deb -x /tmp/mozart2.deb ~/mozart-ara392
chmod +x bin/ara392
./bin/ara392 --version
./bin/ara392 demo
./bin/ara392 delta 0.125
make test
make serve   # http://127.0.0.1:3920
```

Na primeira execução o lançador compila `src/ara392.oz` com o `ozc`
para `build/ara392.ozf` (e recompila quando a fonte muda); as
execuções seguintes usam o `ozengine` sobre o bytecode em cache.

Saída real de `./bin/ara392 heaviside` (trecho):

```text
HEAVISIDE — o degrau e sua derivada fraca
H(x) = 0 (x<0), 1/2 (x=0), 1 (x>0). Classicamente H' = 0 fora
da origem; como distribuição, H' = delta:
  <H', psi> = -<H, psi'> = -integral_0^1 psi' = 1.000000 = psi(0) = 1
```

## Comandos

| Comando | O que faz |
|---|---|
| `--version` | `ARA 392 1.0.0` |
| `demo` | demonstração determinística completa |
| `delta [eps]` | aproximações de Dirac (gaussiana, caixa, lorentziana, sinc) |
| `heaviside` | degrau, regularização H_ε e rampa |
| `derivadas` | sign′, \|x\|′, δ′, log\|x\|′ = pv(1/x), Sokhotski |
| `convolucao` | δ como identidade, gaussianas, caixa∗caixa, H∗H |
| `fourier` | Fourier de distribuições temperadas |
| `fundamental` | soluções fundamentais clássicas |
| `grafico` | SVG do dial e das aproximações (stdout) |
| `pagina` | página HTML do rádio de válvulas (stdout) |
| `api <rota> [eps]` | JSON: `resumo`, `delta`, `heaviside`, `derivadas`, `convolucao`, `fourier`, `fundamental` |
| `testes` | 78 verificações internas em Oz |
| `ajuda` | ajuda |

## Web e API

`make serve` sobe um despachante Python mínimo em **127.0.0.1:3920**
(o núcleo é todo Oz; o despachante só repassa rotas, porque o Mozart
de linha de comando não expõe um servidor HTTP simples sem a
interface gráfica Tk). A página é o dial do rádio: madeira escura,
janela creme com a escala de 150 a 450 kHz e a agulha em 392.

- `GET /` — página do rádio
- `GET /api/resumo`, `/api/heaviside`, `/api/derivadas`,
  `/api/convolucao`, `/api/fourier`, `/api/fundamental` — JSON
- `GET /api/delta?eps=0.25` — JSON com o pareamento (`eps` de 0,01 a
  2; fora disso, 400)
- rota desconhecida: 404; método diferente de GET: 405

Exemplo real de `GET /api/delta?eps=0.25`:

```json
{"eps":0.250000,"integral":1.000000,"altura":2.256758,"pareamento_psi":0.967221,"pareamento_cos":0.984496,"limite":1.000000}
```

## A matemática, estação por estação

**Funções teste e pareamento.** Uma distribuição é um funcional
linear contínuo T sobre funções teste φ ∈ C_c^∞. Aqui a função teste
é o bump normalizado ψ(x) = exp(1 − 1/(1−x²)) para |x| < 1 (e 0
fora), com ψ(0) = 1 — assim ⟨δ, ψ⟩ = 1 e cada identidade vira um
número conferível por integração numérica (Simpson composto e ponto
médio, em Oz).

**Delta de Dirac.** Quatro aproximações com massa 1 — gaussiana
e^(−(x/ε)²)/(ε√π), caixa (1/2ε)·1_{|x|<ε}, lorentziana
(ε/π)/(x²+ε²) (o núcleo de Poisson) e sinc sin(x/ε)/(πx) — todas
convergem para δ: ⟨δ_ε, ψ⟩ = 0,588974; 0,858122; 0,967221;
0,992095; 0,998041 para ε = 1; 0,5; 0,25; 0,125; 0,0625. Valem ainda
δ(ax) = δ(x)/|a|, x·δ = 0 e x·δ′ = −δ.

**Derivadas fracas.** ⟨T′, φ⟩ = −⟨T, φ′⟩ deriva qualquer
distribuição: H′ = δ, sign′ = 2δ, |x|′ = sign, R′ = H para a rampa
R(x) = x·H(x), log|x|′ = pv(1/x) (valor principal de Cauchy) e a
fórmula de Sokhotski 1/(x+i0) = pv(1/x) − iπδ, cuja parte imaginária
numérica em ε = 0,01 vale −3,099355, a caminho de −π.

**Convolução.** δ é a identidade: δ_ε ∗ cos → cos. Gaussianas
somam variâncias, N(0,1) ∗ N(0,4) = N(0,5); caixa ∗ caixa é a tenda
max(0, 2−|x|); H ∗ H é a rampa. E a derivada passa para qualquer
fator: (f∗g)′ = f′∗g = f∗g′ — é assim que se resolve EDO com
coeficientes constantes.

**Fourier temperada.** Na convenção f̂(ξ) = ∫ e^(−2πixξ) f(x) dx:
δ̂ = 1, 1̂ = δ, cos(2πx)^ = (δ₁+δ_{−1})/2, Ĥ = δ/2 + pv(1/(2πiξ)) e
a gaussiana e^(−πx²) é autodual. A caixa 1_{|x|<1} transforma na
sinc sin(2πξ)/(πξ) — o par caixa/sinc é o mesmo que aparece nas
aproximações de δ.

**Soluções fundamentais.** E com LE = δ resolve Lu = f por u = E∗f:
|x|/2 para d²/dx², e^(−|x|)/2 para −d²/dx²+1 (o salto −1 da
derivada é o impulso), log r/(2π) e −1/(4πr) para o laplaciano em
2D/3D (fluxo 1 através de círculo/esfera), o núcleo do calor
(4πt)^(−1/2)·e^(−x²/(4t)) com variância 2t e H(t−|x|)/2 para a onda
1D, com suporte no cone de luz.

## Ressalvas

- Distribuições não são funções: nenhum número aqui é "δ(0)". Os
  valores são **pareamentos** ⟨T, φ⟩ com funções teste explícitas e
  aproximações δ_ε com ε finito — o limite ε → 0 é mostrado pela
  tabela de convergência, não calculado de uma vez.
- Integrais impróprias são truncadas (gaussiana em [−6,6],
  lorentziana em [−40,40] etc.) e calculadas por Simpson/ponto médio
  em Oz; os valores foram ancorados em quadratura de alta precisão
  (mpmath) e as tolerâncias dos testes refletem o truncamento.
- H(0) = 1/2 é a convenção simétrica; como distribuição, o valor num
  ponto não importa. A erf da regularização H_ε usa a aproximação de
  Abramowitz–Stegun 7.1.26 (erro < 1,5×10⁻⁷).
- A transformada de Fourier usa a convenção e^(−2πixξ); com a
  convenção e^(−ixξ) os fatores 2π mudam de lugar.

## Estrutura

```text
src/ara392.oz     núcleo em Oz (matemática, CLI, gráfico, página, API)
src/web.py        despachante web mínimo (127.0.0.1:3920)
bin/ara392        lançador (localiza o Mozart, compila e executa)
tests/testes.sh   testes de integração
tools/make_gifs.py gera demo.gif e print.png a partir da demo real
assets/           logo.svg, grafico.svg, demo.gif, print.png
```

## Licença

MIT — veja [LICENSE](LICENSE).
