# Changelog

## 1.0.0 — 2026-12-13

- Primeira versão do ARA 392, agente de teoria das distribuições
  em Oz (Mozart 2.0.1).
- Delta de Dirac por aproximações (gaussiana, caixa, lorentziana e
  sinc) e pareamentos com a função teste bump psi, psi(0) = 1.
- Heaviside, rampa e derivadas fracas: H' = delta, sign' = 2 delta,
  |x|' = sign, delta', log|x|' = pv(1/x) e a fórmula de Sokhotski.
- Convolução (delta como identidade, gaussianas, caixa*caixa = tenda,
  H*H = rampa) e Fourier de distribuições temperadas.
- Soluções fundamentais: laplaciano 1D, -u''+u, Laplace 2D/3D,
  núcleo do calor e onda 1D.
- CLI, página em estilo de dial de rádio antigo de válvulas e API
  JSON em 127.0.0.1:3920.
- 78 verificações internas em Oz e testes de integração.
