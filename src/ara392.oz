%% ARA 392 — Teoria das distribuições em Oz (Mozart 2.0.1).
%% Delta de Dirac, derivadas fracas, Heaviside, convolução,
%% Fourier de distribuições e soluções fundamentais.
%% Slogan: "O impulso, sintonizado".
%%
%% As distribuições não são funções: são funcionais lineares contínuos
%% sobre funções teste. Aqui cada identidade é verificada numericamente
%% pelo pareamento <T, phi>, com phi a função teste "bump" normalizada
%% psi(x) = exp(1 - 1/(1-x^2)) para |x| < 1 (psi(0) = 1) e 0 fora,
%% e por aproximações delta_epsilon que tendem a delta quando eps -> 0.
functor
import
   Application
   System
define
   %% Literais float do Mozart são truncados a 5 dígitos
   %% significativos; pi é calculado, não digitado.
   Pi = 4.0 * {Float.atan 1.0}

   %% ---------- utilidades numéricas ----------
   fun {AbsF X} if X < 0.0 then ~X else X end end
   fun {MaxF A B} if A > B then A else B end end
   fun {MinF A B} if A < B then A else B end end
   fun {Pow10 D}
      if D == 0 then 1.0 else 10.0 * {Pow10 D - 1} end
   end

   %% Formata com D casas decimais (Float.toString do Mozart trunca).
   fun {Fmt X D}
      Escala = {Pow10 D}
      Total = {Float.toInt {Float.round {AbsF X} * Escala}}
      EscalaI = {Float.toInt Escala}
      ParteInt = Total div EscalaI
      ParteFrac = Total mod EscalaI
      Sinal = if X < 0.0 andthen Total \= 0 then "-" else "" end
      FracStr = {Int.toString ParteFrac}
      Faltam = D - {Length FracStr}
      Zeros = {List.make Faltam}
   in
      {List.forAll Zeros proc {$ C} C = 48 end}
      Sinal # {Int.toString ParteInt} # "." # Zeros # FracStr
   end
   fun {F6 X} {Fmt X 6} end
   fun {F4 X} {Fmt X 4} end
   fun {F2 X} {Fmt X 2} end

   proc {Print S} {System.showInfo S} end

   %% Integração numérica: Simpson composto e ponto médio.
   fun {Simpson F A B N}
      H = (B - A) / {Int.toFloat N}
      fun {Loop I Acc}
         if I > N then Acc
         else
            X = A + {Int.toFloat I} * H
            W = if I == 0 orelse I == N then 1.0
                elseif I mod 2 == 1 then 4.0
                else 2.0 end
         in
            {Loop I + 1 Acc + W * {F X}}
         end
      end
   in
      H / 3.0 * {Loop 0 0.0}
   end

   fun {PontoMedio F A B N}
      H = (B - A) / {Int.toFloat N}
      fun {Loop I Acc}
         if I >= N then Acc
         else
            X = A + ({Int.toFloat I} + 0.5) * H
         in
            {Loop I + 1 Acc + {F X}}
         end
      end
   in
      H * {Loop 0 0.0}
   end

   %% Analisa um float decimal simples ("0.25", "-1.5", ".5").
   fun {ParseFloat S}
      fun {Digitos Cs Acc Div}
         case Cs of nil then Acc
         [] C|R then
            if C == 46 then {Digitos R Acc 10.0}
            elseif Div == 0.0 then
               {Digitos R Acc * 10.0 + {Int.toFloat C - 48} 0.0}
            else
               {Digitos R Acc + {Int.toFloat C - 48} / Div Div * 10.0}
            end
         end
      end
   in
      case S of 45|R then ~{Digitos R 0.0 0.0}
      [] 43|R then {Digitos R 0.0 0.0}
      else {Digitos S 0.0 0.0} end
   end

   %% ---------- função teste bump psi, psi(0) = 1 ----------
   fun {Psi X}
      if {AbsF X} >= 1.0 then 0.0
      else {Float.exp 1.0 - 1.0 / (1.0 - X * X)} end
   end
   fun {PsiP X}
      if {AbsF X} >= 1.0 then 0.0
      else
         D = 1.0 - X * X
      in
         {Psi X} * (~2.0 * X / (D * D))
      end
   end
   fun {PsiPP X}
      if {AbsF X} >= 1.0 then 0.0
      else
         D = 1.0 - X * X
         G = ~2.0 * X / (D * D)
         GP = ~2.0 / (D * D) - 8.0 * X * X / (D * D * D)
      in
         {Psi X} * (G * G + GP)
      end
   end
   %% Teste deslocado psi(x - C) e derivada, para |x|' = sign.
   fun {PsiDesl C}
      fun {$ X} {Psi X - C} end
   end
   fun {PsiPDesl C}
      fun {$ X} {PsiP X - C} end
   end
   %% Teste f(x) = x*exp(-x^2), com f'(0) = 1.
   fun {TesteF X} X * {Float.exp ~X * X} end
   fun {TesteFP X} {Float.exp ~X * X} * (1.0 - 2.0 * X * X) end

   %% ---------- aproximações de delta ----------
   fun {DeltaGauss Eps X}
      T = X / Eps
   in
      {Float.exp ~T * T} / (Eps * {Float.sqrt Pi})
   end
   fun {DeltaGaussP Eps X}
      {DeltaGauss Eps X} * (~2.0 * X / (Eps * Eps))
   end
   fun {DeltaCaixa Eps X}
      if {AbsF X} < Eps then 1.0 / (2.0 * Eps) else 0.0 end
   end
   fun {DeltaLorentz Eps X}
      (Eps / Pi) / (X * X + Eps * Eps)
   end
   fun {DeltaSinc Eps X}
      if {AbsF X} < 1.0e~12 then 1.0 / (Pi * Eps)
      else {Float.sin X / Eps} / (Pi * X) end
   end

   %% Pareamento <delta_eps, psi> e <delta_eps, cos>.
   fun {PareamentoPsi Eps}
      {Simpson fun {$ X} {DeltaGauss Eps X} * {Psi X} end ~1.0 1.0 4000}
   end
   fun {PareamentoCos Eps}
      {Simpson fun {$ X} {DeltaGauss Eps X} * {Float.cos X} end
       ~6.0 6.0 4000}
   end

   %% ---------- Heaviside, sinal, rampa ----------
   fun {Heaviside X}
      if X > 0.0 then 1.0 elseif X < 0.0 then 0.0 else 0.5 end
   end
   fun {Sinal X}
      if X > 0.0 then 1.0 elseif X < 0.0 then ~1.0 else 0.0 end
   end
   fun {Rampa X} if X > 0.0 then X else 0.0 end end

   %% erf por Abramowitz-Stegun 7.1.26 (erro < 1.5e-7).
   fun {Erf X}
      S = if X < 0.0 then ~1.0 else 1.0 end
      A = {AbsF X}
      T = 1.0 / (1.0 + {Int.toFloat 3275911} / 10000000.0 * A)
      P = T * ({Int.toFloat 254829592} / 1000000000.0 +
          T * (~{Int.toFloat 284496736} / 1000000000.0 +
          T * ({Int.toFloat 1421413741} / 1000000000.0 +
          T * (~{Int.toFloat 1453152027} / 1000000000.0 +
          T * {Int.toFloat 1061405429} / 1000000000.0))))
   in
      S * (1.0 - P * {Float.exp ~A * A})
   end
   %% Heaviside regularizada: integral de delta_eps gaussiana.
   fun {HeavisideEps Eps X} 0.5 * (1.0 + {Erf X / Eps}) end

   %% ---------- convolução ----------
   fun {GaussNorm Sigma X}
      {Float.exp ~X * X / (2.0 * Sigma * Sigma)} /
      (Sigma * {Float.sqrt 2.0 * Pi})
   end
   fun {ConvGauss X}
      %% N(0,1) * N(0,4) por integração numérica em t.
      {Simpson fun {$ T} {GaussNorm 1.0 T} * {GaussNorm 2.0 X - T} end
       ~10.0 10.0 2000}
   end
   fun {Caixa X} if {AbsF X} < 1.0 then 1.0 else 0.0 end end
   fun {ConvCaixa X}
      {PontoMedio fun {$ T} {Caixa T} * {Caixa X - T} end ~2.0 2.0 4000}
   end
   fun {Tenda X} {MaxF 0.0 2.0 - {AbsF X}} end
   fun {ConvHH X}
      %% (H * H)(x) = rampa(x): integral de H(t) H(x-t) dt.
      if X =< 0.0 then 0.0
      else {PontoMedio fun {$ T} {Heaviside T} * {Heaviside X - T} end
            0.0 X 400} end
   end

   %% ---------- Fourier (convenção exp(-2 pi i x xi)) ----------
   fun {FourierDeltaGauss Eps Xi}
      %% parte real: integral de delta_eps(x) cos(2 pi xi x) dx
      {Simpson fun {$ X}
                  {DeltaGauss Eps X} * {Float.cos 2.0 * Pi * Xi * X}
               end ~4.0 4.0 4000}
   end
   fun {FourierGauss Xi}
      %% f(x) = exp(-pi x^2) é autodual: f^ = f.
      {Simpson fun {$ X}
                  {Float.exp ~Pi * X * X} * {Float.cos 2.0 * Pi * Xi * X}
               end ~4.0 4.0 4000}
   end
   fun {FourierCaixa Xi}
      %% caixa 1_{|x|<1}: transformada sin(2 pi xi)/(pi xi).
      {Simpson fun {$ X} {Float.cos 2.0 * Pi * Xi * X} end
       ~1.0 1.0 2000}
   end

   %% ---------- soluções fundamentais ----------
   fun {FundLaplaciano1D X} {AbsF X} / 2.0 end          %% E'' = delta
   fun {FundHelmholtz X} {Float.exp ~{AbsF X}} / 2.0 end %% -E''+E = delta
   fun {FundLaplace2D R} {Float.log R} / (2.0 * Pi) end  %% Delta E = delta
   fun {FundLaplace3D R} ~1.0 / (4.0 * Pi * R) end
   fun {NucleoCalor T X}
      {Float.exp ~X * X / (4.0 * T)} / {Float.sqrt 4.0 * Pi * T}
   end
   fun {FundOnda T X}
      %% E(t,x) = H(t-|x|)/2 para a equação da onda 1D.
      if T > {AbsF X} then 0.5 else 0.0 end
   end

   %% ---------- comandos de texto ----------
   proc {CmdDelta Eps}
      {Print "DELTA DE DIRAC — o impulso sintonizado (eps = " # {F4 Eps} # ")"}
      {Print "delta não é função: é o funcional <delta, phi> = phi(0)."}
      {Print "Aproximação gaussiana delta_eps(x) = exp(-(x/eps)^2)/(eps*sqrt(pi)):"}
      {Print "  integral de delta_eps = " #
              {F6 {Simpson fun {$ X} {DeltaGauss Eps X} end ~6.0 6.0 4000}} #
              "  (massa 1)"}
      {Print "  altura no centro delta_eps(0) = " # {F6 {DeltaGauss Eps 0.0}}}
      {Print "  <delta_eps, psi> = " # {F6 {PareamentoPsi Eps}} #
              "  -> psi(0) = 1"}
      {Print "  <delta_eps, cos> = " # {F6 {PareamentoCos Eps}} #
              "  (exato exp(-eps^2/4) = " #
              {F6 {Float.exp ~Eps * Eps / 4.0}} # ")"}
      {Print "Outras aproximações, mesmo limite:"}
      {Print "  caixa (1/2eps) 1_{|x|<eps}: <delta_eps, psi> = " #
              {F6 {PontoMedio fun {$ X} {DeltaCaixa Eps X} * {Psi X} end
                   ~1.0 1.0 4000}}}
      {Print "  lorentziana (eps/pi)/(x^2+eps^2): <delta_eps, cos> = " #
              {F6 {Simpson fun {$ X}
                              {DeltaLorentz Eps X} * {Float.cos X}
                           end ~40.0 40.0 8000}} #
              "  (exato exp(-eps) = " # {F6 {Float.exp ~Eps}} # ")"}
      {Print "  sinc sin(x/eps)/(pi x): integral em [-20,20] = " #
              {F6 {PontoMedio fun {$ X} {DeltaSinc Eps X} end
                   ~20.0 20.0 20000}}}
      {Print "Tabela de convergência <delta_eps, psi> -> 1:"}
      {List.forAll [1.0 0.5 0.25 0.125 0.0625]
       proc {$ E}
          {Print "  eps = " # {F4 E} # "  pareamento = " #
                  {F6 {PareamentoPsi E}} # "  altura = " #
                  {F6 {DeltaGauss E 0.0}}}
       end}
      {Print "Escala e multiplicação: delta(2x) = delta(x)/2, x*delta = 0,"}
      {Print "  x*delta' = -delta: <x delta_eps', psi> = " #
              {F6 {Simpson fun {$ X}
                              X * {DeltaGaussP 0.125 X} * {Psi X}
                           end ~1.0 1.0 4000}} # " -> -1"}
   end

   proc {CmdHeaviside}
      {Print "HEAVISIDE — o degrau e sua derivada fraca"}
      {Print "H(x) = 0 (x<0), 1/2 (x=0), 1 (x>0). Classicamente H' = 0 fora"}
      {Print "da origem; como distribuição, H' = delta:"}
      {Print "  <H', psi> = -<H, psi'> = -integral_0^1 psi' = " #
              {F6 ~{Simpson PsiP 0.0 1.0 2000}} # " = psi(0) = 1"}
      {Print "Regularizada H_eps(x) = (1 + erf(x/eps))/2, eps = 0.25:"}
      {List.forAll [~1.0 ~0.25 0.0 0.25 1.0]
       proc {$ X}
          {Print "  H_eps(" # {F2 X} # ") = " #
                  {F6 {HeavisideEps 0.25 X}}}
       end}
      {Print "  derivada H_eps' = delta_eps: <H_eps', psi> = " #
              {F6 {PareamentoPsi 0.25}} # " -> 1"}
      {Print "  inclinação máxima H_eps'(0) = " #
              {F6 {DeltaGauss 0.25 0.0}} # " = 1/(eps*sqrt(pi))"}
      {Print "Rampa R(x) = x H(x): R' = H, R'' = delta."}
      {Print "  <R', psi> = -integral_0^1 x psi' = " #
              {F6 ~{Simpson fun {$ X} X * {PsiP X} end 0.0 1.0 2000}} #
              " = integral_0^1 psi = " #
              {F6 {Simpson Psi 0.0 1.0 2000}}}
   end

   proc {CmdDerivadas}
      {Print "DERIVADAS FRACAS — derivar sem ser derivável"}
      {Print "Definição: <T', phi> = -<T, phi'> para toda função teste phi."}
      {Print "  H' = delta:        <H', psi> = " #
              {F6 ~{Simpson PsiP 0.0 1.0 2000}}}
      {Print "  sign' = 2 delta:   <sign', psi> = " #
              {F6 ~{PontoMedio fun {$ X} {Sinal X} * {PsiP X} end
                   ~1.0 1.0 4000}} # " = 2 psi(0)"}
      {Print "  |x|' = sign:       <|x|', psi(. - 0.3)> = " #
              {F6 ~{Simpson fun {$ X} {AbsF X} * {{PsiPDesl 0.3} X} end
                   ~1.0 2.0 4000}} #
              ", <sign, psi(. - 0.3)> = " #
              {F6 {PontoMedio fun {$ X} {Sinal X} * {{PsiDesl 0.3} X} end
                   ~1.0 2.0 4000}}}
      {Print "  delta': <delta', f> = -f'(0); f(x) = x exp(-x^2), f'(0) = 1:"}
      {List.forAll [0.5 0.25 0.125]
       proc {$ E}
          {Print "    eps = " # {F4 E} # "  <delta_eps', f> = " #
                  {F6 {Simpson fun {$ X}
                                  {DeltaGaussP E X} * {TesteF X}
                               end ~4.0 4.0 4000}} # " -> -1"}
       end}
      {Print "  log|x|' = pv(1/x): <log|x|', f> = " #
              {F6 ~{PontoMedio fun {$ X}
                                  {Float.log {MaxF {AbsF X} 1.0e~12}} *
                                  {TesteFP X}
                               end ~4.0 4.0 8000}} #
              ", <pv(1/x), f> = integral exp(-x^2) = sqrt(pi) = " #
              {F6 {Float.sqrt Pi}}}
      {Print "  Sokhotski: 1/(x + i0) = pv(1/x) - i pi delta:"}
      {Print "    parte imaginária com eps = 0.01: " #
              {F6 {Simpson fun {$ X}
                              ~0.01 / (X * X + 0.0001) * {Psi X}
                           end ~1.0 1.0 20000}} #
              " -> -pi = " # {F6 ~Pi}}
   end

   proc {CmdConvolucao}
      {Print "CONVOLUÇÃO — delta é a identidade"}
      {Print "(f * g)(x) = integral f(t) g(x-t) dt; delta * f = f."}
      {Print "  (delta_eps * cos)(0), eps = 0.5: " #
              {F6 {PareamentoCos 0.5}} # " -> cos(0) = 1"}
      {Print "Gaussianas: N(0,1) * N(0,4) = N(0,5) (variâncias somam):"}
      {Print "  (f*g)(0) numérico = " # {F6 {ConvGauss 0.0}} #
              ", exato 1/sqrt(10 pi) = " #
              {F6 1.0 / {Float.sqrt 10.0 * Pi}}}
      {Print "  (f*g)(1) numérico = " # {F6 {ConvGauss 1.0}} #
              ", exato = " #
              {F6 {Float.exp ~0.1} / {Float.sqrt 10.0 * Pi}}}
      {Print "Caixa * caixa = tenda max(0, 2-|x|):"}
      {List.forAll [0.0 0.5 1.0 1.5 2.0]
       proc {$ X}
          {Print "  (caixa*caixa)(" # {F2 X} # ") numérico = " #
                  {F6 {ConvCaixa X}} # ", tenda = " # {F6 {Tenda X}}}
       end}
      {Print "H * H = rampa: (H*H)(2) = " # {F6 {ConvHH 2.0}} #
              ", (H*H)(-1) = " # {F6 {ConvHH ~1.0}}}
      {Print "Derivada passa para qualquer fator: (f*g)' = f' * g = f * g'."}
   end

   proc {CmdFourier}
      {Print "FOURIER DE DISTRIBUIÇÕES — convenção exp(-2 pi i x xi)"}
      {Print "  delta^ = 1: delta_eps^ (xi) = exp(-pi^2 eps^2 xi^2) -> 1"}
      {List.forAll [0.25#1.0 0.25#2.0 0.05#1.0]
       proc {$ E#Xi}
          {Print "    eps = " # {F2 E} # ", xi = " # {F2 Xi} #
                  ": numérico = " # {F6 {FourierDeltaGauss E Xi}} #
                  ", exato = " # {F6 {Float.exp ~Pi * Pi * E * E * Xi * Xi}}}
       end}
      {Print "  1^ = delta; cos(2 pi x)^ = (delta_1 + delta_-1)/2."}
      {Print "  H^ = delta/2 + pv(1/(2 pi i xi))."}
      {Print "Gaussiana autodual f(x) = exp(-pi x^2), f^ = f:"}
      {Print "  f^(0) = " # {F6 {FourierGauss 0.0}} #
              ", f^(1) numérico = " # {F6 {FourierGauss 1.0}} #
              ", exato exp(-pi) = " # {F6 {Float.exp ~Pi}}}
      {Print "Caixa 1_{|x|<1}: transformada sin(2 pi xi)/(pi xi):"}
      {List.forAll [0.25 0.5]
       proc {$ Xi}
          {Print "  xi = " # {F2 Xi} # ": numérico = " #
                  {F6 {FourierCaixa Xi}} # ", exato = " #
                  {F6 {Float.sin 2.0 * Pi * Xi} / (Pi * Xi)}}
       end}
      {Print "Parseval: integral exp(-2 pi x^2) dx = 1/sqrt(2) = " #
              {F6 {Simpson fun {$ X} {Float.exp ~2.0 * Pi * X * X} end
                   ~4.0 4.0 4000}}}
   end

   proc {CmdFundamental}
      {Print "SOLUÇÕES FUNDAMENTAIS — L E = delta, solução = E * f"}
      {Print "  d^2/dx^2: E(x) = |x|/2; <E, psi''> = psi(0): " #
              {F6 {Simpson fun {$ X}
                              {FundLaplaciano1D X} * {PsiPP X}
                           end ~1.0 1.0 4000}}}
      {Print "  -d^2/dx^2 + 1: E(x) = exp(-|x|)/2, E(0) = " #
              {F6 {FundHelmholtz 0.0}} # "; <E, -psi'' + psi> = " #
              {F6 {Simpson fun {$ X}
                              {FundHelmholtz X} * (~{PsiPP X} + {Psi X})
                           end ~1.0 1.0 4000}}}
      {Print "  salto da derivada E'(0+) - E'(0-) = -1 (o impulso)."}
      {Print "  Laplace 2D: E = log(r)/(2 pi); fluxo no círculo r = 0.5: " #
              {F6 {Simpson fun {$ T} 1.0 / (2.0 * Pi) end
                   0.0 2.0 * Pi 200}} # " = 1"}
      {Print "  Laplace 3D: E = -1/(4 pi r); E(1) = " #
              {F6 {FundLaplace3D 1.0}} # ", fluxo na esfera = 1"}
      {Print "  Calor: núcleo (4 pi t)^(-1/2) exp(-x^2/(4t)), t = 0.25:"}
      {Print "    integral = " #
              {F6 {Simpson fun {$ X} {NucleoCalor 0.25 X} end
                   ~6.0 6.0 4000}} # ", variância = 2t = " #
              {F6 {Simpson fun {$ X}
                              X * X * {NucleoCalor 0.25 X}
                           end ~6.0 6.0 4000}}}
      {Print "  Onda 1D: E(t,x) = H(t-|x|)/2; E(2,1) = " #
              {F6 {FundOnda 2.0 1.0}} # ", E(1,2) = " #
              {F6 {FundOnda 1.0 2.0}} # " (cone de luz)"}
   end

   proc {CmdDemo}
      {Print "ARA 392 — Teoria das distribuições em Oz"}
      {Print "O impulso, sintonizado: delta, Heaviside e derivadas fracas"}
      {Print ""}
      {CmdDelta 0.25}
      {Print ""}
      {CmdHeaviside}
      {Print ""}
      {CmdDerivadas}
      {Print ""}
      {CmdConvolucao}
      {Print ""}
      {CmdFourier}
      {Print ""}
      {CmdFundamental}
   end

   proc {CmdAjuda}
      {Print "ARA 392 — Teoria das distribuições em Oz (Mozart)"}
      {Print "Uso: ara392 <comando> [argumento]"}
      {Print "  --version      versão"}
      {Print "  demo           demonstração determinística completa"}
      {Print "  delta [eps]    aproximações de Dirac (eps padrão 0.25)"}
      {Print "  heaviside      degrau, rampa e derivada fraca"}
      {Print "  derivadas      sign, |x|, delta', pv(1/x), Sokhotski"}
      {Print "  convolucao     gaussianas, caixa*caixa, H*H"}
      {Print "  fourier        Fourier de distribuições temperadas"}
      {Print "  fundamental    soluções fundamentais clássicas"}
      {Print "  grafico        SVG do dial e das aproximações (stdout)"}
      {Print "  pagina         página HTML do radio de valvulas (stdout)"}
      {Print "  api <rota> [eps]  JSON: resumo delta heaviside derivadas"}
      {Print "                    convolucao fourier fundamental"}
      {Print "  testes         verificações internas em Oz"}
      {Print "  ajuda          esta ajuda"}
   end

   %% ---------- gráfico SVG: dial de rádio de válvulas ----------
   %% Janela do dial com escala 150-450 kHz e agulha em 392;
   %% abaixo, aproximações gaussianas de delta e H_eps.
   fun {PontosDelta Eps}
      fun {Loop I Acc}
         if I > 80 then Acc
         else
            X = ~2.0 + {Int.toFloat I} * 0.05
            Px = 410.0 + X * 150.0
            Py = 400.0 - {MinF {DeltaGauss Eps X} 2.6} * 72.0
         in
            {Loop I + 1 Acc # {F2 Px} # "," # {F2 Py} # " "}
         end
      end
   in
      {Loop 0 ""}
   end
   fun {PontosHeaviside}
      fun {Loop I Acc}
         if I > 80 then Acc
         else
            X = ~2.0 + {Int.toFloat I} * 0.05
            Px = 410.0 + X * 150.0
            Py = 400.0 - {HeavisideEps 0.25 X} * 72.0
         in
            {Loop I + 1 Acc # {F2 Px} # "," # {F2 Py} # " "}
         end
      end
   in
      {Loop 0 ""}
   end
   fun {TicksDial}
      fun {Loop F Acc}
         if F > 450 then Acc
         else
            Px = 90.0 + {Int.toFloat F - 150} / 300.0 * 640.0
            Altura = if F mod 50 == 0 then 16 else 9 end
            Rotulo = if F mod 50 == 0 then
                        "<text x=\"" # {F2 Px} #
                        "\" y=\"122\" font-size=\"13\" " #
                        "text-anchor=\"middle\" fill=\"#4a3220\">" #
                        {Int.toString F} # "</text>"
                     else "" end
         in
            {Loop F + 10
             Acc # "<line x1=\"" # {F2 Px} # "\" y1=\"86\" x2=\"" #
             {F2 Px} # "\" y2=\"" # {Int.toString 86 + Altura} #
             "\" stroke=\"#4a3220\" stroke-width=\"1.5\"/>" # Rotulo}
         end
      end
   in
      {Loop 150 ""}
   end

   proc {CmdGrafico}
      AgulhaX = 90.0 + (392.0 - 150.0) / 300.0 * 640.0
   in
      {Print "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"820\" " #
              "height=\"460\" viewBox=\"0 0 820 460\">"}
      {Print "<rect width=\"820\" height=\"460\" fill=\"#5b3a22\"/>"}
      {Print "<rect x=\"18\" y=\"18\" width=\"784\" height=\"424\" " #
              "fill=\"#6e4729\" stroke=\"#3c2614\" stroke-width=\"3\"/>"}
      {Print "<rect x=\"70\" y=\"48\" width=\"680\" height=\"96\" " #
              "fill=\"#f3e5c3\" stroke=\"#3c2614\" stroke-width=\"3\"/>"}
      {Print {TicksDial}}
      {Print "<text x=\"90\" y=\"72\" font-size=\"14\" fill=\"#4a3220\">" #
              "ONDAS LONGAS · kHz</text>"}
      {Print "<text x=\"730\" y=\"72\" font-size=\"14\" " #
              "text-anchor=\"end\" fill=\"#4a3220\">ARA 392</text>"}
      {Print "<line x1=\"" # {F2 AgulhaX} # "\" y1=\"52\" x2=\"" #
              {F2 AgulhaX} # "\" y2=\"140\" stroke=\"#a52a1e\" " #
              "stroke-width=\"3\"/>"}
      {Print "<text x=\"" # {F2 AgulhaX} # "\" y=\"160\" " #
              "font-size=\"15\" font-weight=\"bold\" " #
              "text-anchor=\"middle\" fill=\"#f3e5c3\">392</text>"}
      {Print "<rect x=\"70\" y=\"182\" width=\"680\" height=\"232\" " #
              "fill=\"#f7efdb\" stroke=\"#3c2614\" stroke-width=\"3\"/>"}
      {Print "<line x1=\"110\" y1=\"400\" x2=\"710\" y2=\"400\" " #
              "stroke=\"#4a3220\" stroke-width=\"1.5\"/>"}
      {Print "<line x1=\"410\" y1=\"196\" x2=\"410\" y2=\"400\" " #
              "stroke=\"#c9b48a\" stroke-width=\"1\"/>"}
      {Print "<polyline fill=\"none\" stroke=\"#8a6d3b\" " #
              "stroke-width=\"2\" points=\"" # {PontosDelta 0.5} # "\"/>"}
      {Print "<polyline fill=\"none\" stroke=\"#2e5e4e\" " #
              "stroke-width=\"2\" points=\"" # {PontosDelta 0.25} # "\"/>"}
      {Print "<polyline fill=\"none\" stroke=\"#a52a1e\" " #
              "stroke-width=\"2.5\" points=\"" # {PontosDelta 0.125} #
              "\"/>"}
      {Print "<polyline fill=\"none\" stroke=\"#27436b\" " #
              "stroke-width=\"2\" stroke-dasharray=\"6 4\" points=\"" #
              {PontosHeaviside} # "\"/>"}
      {Print "<text x=\"96\" y=\"210\" font-size=\"15\" " #
              "fill=\"#4a3220\">delta_eps gaussiana: eps = 0.5, 0.25, " #
              "0.125 (vermelha)</text>"}
      {Print "<text x=\"96\" y=\"232\" font-size=\"15\" " #
              "fill=\"#27436b\">H_eps regularizada (tracejada azul)</text>"}
      {Print "<text x=\"410\" y=\"432\" font-size=\"14\" " #
              "text-anchor=\"middle\" fill=\"#f3e5c3\">" #
              "O impulso, sintonizado</text>"}
      {Print "</svg>"}
   end

   %% ---------- página HTML: rádio antigo de válvulas ----------
   proc {CmdPagina}
      {Print "<!DOCTYPE html>"}
      {Print "<html lang=\"pt-BR\"><head><meta charset=\"utf-8\">"}
      {Print "<title>ARA 392 — Teoria das distribuições</title>"}
      {Print "<style>"}
      {Print "body{background:#4a2f1a;color:#f3e5c3;" #
              "font-family:Georgia,serif;margin:0;padding:28px}"}
      {Print ".radio{max-width:780px;margin:0 auto;background:#5b3a22;" #
              "border:4px solid #33200f;padding:26px 30px}"}
      {Print "h1{margin:0;font-size:30px;letter-spacing:2px}"}
      {Print ".slogan{font-style:italic;color:#e8cf9e;margin:4px 0 18px}"}
      {Print ".dial{background:#f3e5c3;color:#4a3220;border:3px solid " #
              "#33200f;padding:14px 18px 10px;position:relative}"}
      {Print ".escala{display:flex;justify-content:space-between;" #
              "font-size:14px;border-top:2px solid #4a3220;" #
              "padding-top:6px;margin-top:26px}"}
      {Print ".agulha{position:absolute;top:8px;bottom:34px;width:3px;" #
              "background:#a52a1e;left:80.7%}"}
      {Print ".freq{position:absolute;top:12px;left:80.7%;" #
              "transform:translateX(-50%);font-weight:bold;" #
              "color:#a52a1e}"}
      {Print "table{width:100%;border-collapse:collapse;margin-top:18px}"}
      {Print "td{border-bottom:1px solid #7a5636;padding:7px 4px}"}
      {Print "td.v{text-align:right;font-family:monospace}"}
      {Print ".botoes{display:flex;gap:26px;margin-top:20px}"}
      {Print ".botao{width:54px;height:54px;border-radius:50%;" #
              "background:#33200f;border:3px solid #c9a45c}"}
      {Print "a{color:#e8cf9e}"}
      {Print "</style></head><body><div class=\"radio\">"}
      {Print "<h1>ARA 392 · DISTRIBUIÇÕES</h1>"}
      {Print "<p class=\"slogan\">O impulso, sintonizado — delta de " #
              "Dirac em Oz (Mozart)</p>"}
      {Print "<div class=\"dial\"><div class=\"freq\">392</div>" #
              "<div class=\"agulha\"></div>"}
      {Print "<div>ONDAS LONGAS · kHz</div>"}
      {Print "<div class=\"escala\"><span>150</span><span>200</span>" #
              "<span>250</span><span>300</span><span>350</span>" #
              "<span>400</span><span>450</span></div></div>"}
      {Print "<table>"}
      {Print "<tr><td>&lt;delta_eps, psi&gt; com eps = 0.25</td>" #
              "<td class=\"v\">" # {F6 {PareamentoPsi 0.25}} #
              "</td></tr>"}
      {Print "<tr><td>&lt;H', psi&gt; = psi(0)</td>" #
              "<td class=\"v\">" #
              {F6 ~{Simpson PsiP 0.0 1.0 2000}} # "</td></tr>"}
      {Print "<tr><td>(N(0,1) * N(0,4))(0)</td><td class=\"v\">" #
              {F6 {ConvGauss 0.0}} # "</td></tr>"}
      {Print "<tr><td>delta^ (eps = 0.25, xi = 1)</td>" #
              "<td class=\"v\">" # {F6 {FourierDeltaGauss 0.25 1.0}} #
              "</td></tr>"}
      {Print "<tr><td>&lt;|x|/2, psi''&gt; (solução fundamental)</td>" #
              "<td class=\"v\">" #
              {F6 {Simpson fun {$ X}
                              {FundLaplaciano1D X} * {PsiPP X}
                           end ~1.0 1.0 4000}} # "</td></tr>"}
      {Print "</table>"}
      {Print "<p>API JSON: <a href=\"/api/resumo\">/api/resumo</a> · " #
              "<a href=\"/api/delta?eps=0.25\">/api/delta?eps=0.25</a> · " #
              "<a href=\"/api/fourier\">/api/fourier</a></p>"}
      {Print "<div class=\"botoes\"><div class=\"botao\"></div>" #
              "<div class=\"botao\"></div><div class=\"botao\"></div></div>"}
      {Print "</div></body></html>"}
   end

   %% ---------- API JSON ----------
   proc {CmdApi Rota Eps}
      case Rota of "resumo" then
         {Print "{\"projeto\":\"ARA 392\",\"tema\":\"teoria das " #
                 "distribuições\",\"linguagem\":\"Oz (Mozart 2.0.1)\"," #
                 "\"slogan\":\"O impulso, sintonizado\",\"porta\":3920," #
                 "\"pareamento_delta_psi_eps_0_25\":" #
                 {F6 {PareamentoPsi 0.25}} #
                 ",\"derivada_heaviside\":" #
                 {F6 ~{Simpson PsiP 0.0 1.0 2000}} # "}"}
      [] "delta" then
         {Print "{\"eps\":" # {F6 Eps} #
                 ",\"integral\":" #
                 {F6 {Simpson fun {$ X} {DeltaGauss Eps X} end
                      ~6.0 6.0 4000}} #
                 ",\"altura\":" # {F6 {DeltaGauss Eps 0.0}} #
                 ",\"pareamento_psi\":" # {F6 {PareamentoPsi Eps}} #
                 ",\"pareamento_cos\":" # {F6 {PareamentoCos Eps}} #
                 ",\"limite\":1.000000}"}
      [] "heaviside" then
         {Print "{\"derivada_pareamento_psi\":" #
                 {F6 ~{Simpson PsiP 0.0 1.0 2000}} #
                 ",\"h_eps_0\":" # {F6 {HeavisideEps 0.25 0.0}} #
                 ",\"h_eps_025\":" # {F6 {HeavisideEps 0.25 0.25}} #
                 ",\"rampa_pareamento\":" #
                 {F6 ~{Simpson fun {$ X} X * {PsiP X} end 0.0 1.0 2000}} #
                 "}"}
      [] "derivadas" then
         {Print "{\"sign_linha\":" #
                 {F6 ~{PontoMedio fun {$ X} {Sinal X} * {PsiP X} end
                       ~1.0 1.0 4000}} #
                 ",\"delta_linha_eps_0_125\":" #
                 {F6 {Simpson fun {$ X}
                                 {DeltaGaussP 0.125 X} * {TesteF X}
                              end ~4.0 4.0 4000}} #
                 ",\"pv_um_sobre_x\":" # {F6 {Float.sqrt Pi}} #
                 ",\"sokhotski_imag\":" # {F6 ~Pi} # "}"}
      [] "convolucao" then
         {Print "{\"gauss_0\":" # {F6 {ConvGauss 0.0}} #
                 ",\"gauss_1\":" # {F6 {ConvGauss 1.0}} #
                 ",\"caixa_caixa_0\":" # {F6 {ConvCaixa 0.0}} #
                 ",\"h_h_2\":" # {F6 {ConvHH 2.0}} # "}"}
      [] "fourier" then
         {Print "{\"delta_eps_0_25_xi_1\":" #
                 {F6 {FourierDeltaGauss 0.25 1.0}} #
                 ",\"delta_eps_0_25_xi_2\":" #
                 {F6 {FourierDeltaGauss 0.25 2.0}} #
                 ",\"gauss_autodual_xi_1\":" # {F6 {FourierGauss 1.0}} #
                 ",\"caixa_xi_0_25\":" # {F6 {FourierCaixa 0.25}} # "}"}
      [] "fundamental" then
         {Print "{\"laplaciano_1d_pareamento\":" #
                 {F6 {Simpson fun {$ X}
                                 {FundLaplaciano1D X} * {PsiPP X}
                              end ~1.0 1.0 4000}} #
                 ",\"helmholtz_e0\":" # {F6 {FundHelmholtz 0.0}} #
                 ",\"laplace_3d_e1\":" # {F6 {FundLaplace3D 1.0}} #
                 ",\"calor_integral\":" #
                 {F6 {Simpson fun {$ X} {NucleoCalor 0.25 X} end
                      ~6.0 6.0 4000}} # "}"}
      else
         {Print "{\"erro\":\"rota desconhecida\"}"}
      end
   end

   %% ---------- testes internos ----------
   proc {CmdTestes}
      Total = {NewCell 0}
      Falhas = {NewCell 0}
      proc {Perto Nome Obtido Esperado Tol}
         Total := @Total + 1
         if {AbsF Obtido - Esperado} > Tol then
            Falhas := @Falhas + 1
            {Print "FALHOU: " # Nome # " obtido " # {F6 Obtido} #
                    " esperado " # {F6 Esperado}}
         end
      end
      proc {Igual Nome Obtido Esperado}
         {Perto Nome Obtido Esperado 0.0}
      end
   in
      %% função teste psi
      {Igual "psi(0)=1" {Psi 0.0} 1.0}
      {Igual "psi(1)=0" {Psi 1.0} 0.0}
      {Igual "psi(-2)=0" {Psi ~2.0} 0.0}
      {Perto "psi(0.5)=exp(-1/3)" {Psi 0.5} 0.716531 0.00001}
      {Perto "psi'(0.5)" {PsiP 0.5} {Psi 0.5} * (~1.0 / 0.5625) 0.000001}
      {Perto "psi par" {Psi ~0.3} {Psi 0.3} 0.000000001}
      %% delta gaussiana: massa e pareamentos (âncoras mpmath)
      {Perto "integral delta eps=1"
       {Simpson fun {$ X} {DeltaGauss 1.0 X} end ~6.0 6.0 4000} 1.0 0.0001}
      {Perto "integral delta eps=0.25"
       {Simpson fun {$ X} {DeltaGauss 0.25 X} end ~6.0 6.0 4000} 1.0 0.0001}
      {Perto "altura delta eps=0.25" {DeltaGauss 0.25 0.0}
       4.0 / {Float.sqrt Pi} 0.000001}
      {Perto "<delta_1,psi>" {PareamentoPsi 1.0} 0.588974 0.0002}
      {Perto "<delta_0.5,psi>" {PareamentoPsi 0.5} 0.858122 0.0002}
      {Perto "<delta_0.25,psi>" {PareamentoPsi 0.25} 0.967221 0.0002}
      {Perto "<delta_0.125,psi>" {PareamentoPsi 0.125} 0.992095 0.0002}
      {Perto "<delta_0.0625,psi>" {PareamentoPsi 0.0625} 0.998041 0.0002}
      {Perto "<delta_0.5,cos>=exp(-1/16)" {PareamentoCos 0.5}
       0.939413 0.0002}
      {Perto "<delta_0.25,cos>" {PareamentoCos 0.25} 0.984496 0.0002}
      %% outras aproximações
      {Perto "integral caixa"
       {PontoMedio fun {$ X} {DeltaCaixa 0.25 X} end ~1.0 1.0 4000}
       1.0 0.0001}
      {Perto "<caixa_0.25,psi>"
       {PontoMedio fun {$ X} {DeltaCaixa 0.25 X} * {Psi X} end
        ~1.0 1.0 4000} 0.978770 0.0002}
      {Perto "integral lorentz truncada"
       {Simpson fun {$ X} {DeltaLorentz 0.25 X} end ~50.0 50.0 8000}
       0.996817 0.0005}
      {Perto "<lorentz_0.25,cos>=exp(-0.25)"
       {Simpson fun {$ X} {DeltaLorentz 0.25 X} * {Float.cos X} end
        ~40.0 40.0 8000} 0.778801 0.001}
      {Perto "integral sinc truncada"
       {PontoMedio fun {$ X} {DeltaSinc 0.25 X} end ~20.0 20.0 20000}
       1.0 0.02}
      {Perto "sinc no centro" {DeltaSinc 0.25 0.0} 4.0 / Pi 0.000001}
      %% escala, multiplicação, delta'
      {Perto "delta(2x)=delta/2"
       {Simpson fun {$ X} {DeltaGauss 0.125 2.0 * X} * {Psi X} end
        ~1.0 1.0 4000} 0.499021 0.0005}
      {Perto "x*delta=0"
       {Simpson fun {$ X} X * {DeltaGauss 0.25 X} * {Psi X} end
        ~1.0 1.0 4000} 0.0 0.000001}
      {Perto "x*delta'=-delta"
       {Simpson fun {$ X} X * {DeltaGaussP 0.125 X} * {Psi X} end
        ~1.0 1.0 4000} ~0.976096 0.0005}
      {Perto "<delta'_0.25,f>"
       {Simpson fun {$ X} {DeltaGaussP 0.25 X} * {TesteF X} end
        ~4.0 4.0 4000} ~0.913075 0.0005}
      {Perto "<delta'_0.125,f> -> -f'(0)"
       {Simpson fun {$ X} {DeltaGaussP 0.125 X} * {TesteF X} end
        ~4.0 4.0 4000} ~0.977012 0.0005}
      %% Heaviside e rampa
      {Igual "H(-1)=0" {Heaviside ~1.0} 0.0}
      {Igual "H(0)=1/2" {Heaviside 0.0} 0.5}
      {Igual "H(2)=1" {Heaviside 2.0} 1.0}
      {Perto "<H',psi>=1" ~{Simpson PsiP 0.0 1.0 2000} 1.0 0.0001}
      {Perto "H_eps(0)=1/2" {HeavisideEps 0.25 0.0} 0.5 0.000001}
      {Perto "H_eps(1)~1" {HeavisideEps 0.25 1.0} 1.0 0.0001}
      {Perto "H_eps(-1)~0" {HeavisideEps 0.25 ~1.0} 0.0 0.0001}
      {Perto "H_eps(0.25)" {HeavisideEps 0.25 0.25} 0.921350 0.00001}
      {Igual "R(-2)=0" {Rampa ~2.0} 0.0}
      {Igual "R(3)=3" {Rampa 3.0} 3.0}
      {Perto "<R',psi>"
       ~{Simpson fun {$ X} X * {PsiP X} end 0.0 1.0 2000}
       0.603450 0.0001}
      {Perto "integral_0^1 psi" {Simpson Psi 0.0 1.0 2000} 0.603450 0.0001}
      %% derivadas fracas
      {Perto "<sign',psi>=2"
       ~{PontoMedio fun {$ X} {Sinal X} * {PsiP X} end ~1.0 1.0 4000}
       2.0 0.001}
      {Perto "|x|'=sign (pareamentos)"
       ~{Simpson fun {$ X} {AbsF X} * {{PsiPDesl 0.3} X} end
         ~1.0 2.0 4000}
       {PontoMedio fun {$ X} {Sinal X} * {{PsiDesl 0.3} X} end
        ~1.0 2.0 4000} 0.001}
      {Perto "<log|x|',f>=sqrt(pi)"
       ~{PontoMedio fun {$ X}
                       {Float.log {MaxF {AbsF X} 1.0e~12}} * {TesteFP X}
                    end ~4.0 4.0 8000}
       {Float.sqrt Pi} 0.001}
      {Perto "<pv(1/x),f>=sqrt(pi)"
       {PontoMedio fun {$ X} {Float.exp ~X * X} end ~4.0 4.0 4000}
       {Float.sqrt Pi} 0.0001}
      {Perto "Sokhotski parte imaginária"
       {Simpson fun {$ X} ~0.01 / (X * X + 0.0001) * {Psi X} end
        ~1.0 1.0 20000} ~3.099355 0.001}
      {Perto "Sokhotski parte real (psi par)"
       {PontoMedio fun {$ X} X / (X * X + 0.0001) * {Psi X} end
        ~1.0 1.0 4000} 0.0 0.000001}
      %% convolução
      {Perto "(delta_0.5*cos)(0)" {PareamentoCos 0.5} 0.939413 0.0002}
      {Perto "gauss*gauss em 0" {ConvGauss 0.0} 0.178412 0.0001}
      {Perto "gauss*gauss em 1" {ConvGauss 1.0} 0.161434 0.0001}
      {Perto "gauss*gauss simétrica" {ConvGauss ~1.0} {ConvGauss 1.0}
       0.000001}
      {Perto "caixa*caixa(0)=2" {ConvCaixa 0.0} 2.0 0.001}
      {Perto "caixa*caixa(0.5)=1.5" {ConvCaixa 0.5} 1.5 0.001}
      {Perto "caixa*caixa(1)=1" {ConvCaixa 1.0} 1.0 0.001}
      {Perto "caixa*caixa(2)=0" {ConvCaixa 2.0} 0.0 0.001}
      {Perto "tenda(0.5)" {Tenda 0.5} 1.5 0.0}
      {Perto "(H*H)(2)=2" {ConvHH 2.0} 2.0 0.0001}
      {Perto "(H*H)(-1)=0" {ConvHH ~1.0} 0.0 0.0}
      {Perto "massa da convolução"
       {Simpson fun {$ X} {ConvGauss X} end ~8.0 8.0 160} 1.0 0.001}
      %% Fourier
      {Perto "delta^ eps=0.25 xi=1" {FourierDeltaGauss 0.25 1.0}
       0.539641 0.0002}
      {Perto "delta^ eps=0.25 xi=2" {FourierDeltaGauss 0.25 2.0}
       0.084804 0.0002}
      {Perto "delta^ eps=0.05 xi=1 -> 1" {FourierDeltaGauss 0.05 1.0}
       0.975627 0.0002}
      {Perto "gauss autodual xi=0" {FourierGauss 0.0} 1.0 0.0001}
      {Perto "gauss autodual xi=1" {FourierGauss 1.0} 0.043214 0.0001}
      {Perto "caixa^ xi=0.25" {FourierCaixa 0.25} 1.273240 0.0001}
      {Perto "caixa^ xi=0.5" {FourierCaixa 0.5} 0.0 0.0001}
      {Perto "Parseval gaussiana"
       {Simpson fun {$ X} {Float.exp ~2.0 * Pi * X * X} end
        ~4.0 4.0 4000} 0.707107 0.0001}
      %% soluções fundamentais
      {Perto "<|x|/2,psi''>=1"
       {Simpson fun {$ X} {FundLaplaciano1D X} * {PsiPP X} end
        ~1.0 1.0 4000} 1.0 0.0005}
      {Igual "E laplaciano 1D em 2" {FundLaplaciano1D 2.0} 1.0}
      {Perto "<exp(-|x|)/2,-psi''+psi>=1"
       {Simpson fun {$ X}
                   {FundHelmholtz X} * (~{PsiPP X} + {Psi X})
                end ~1.0 1.0 4000} 1.0 0.0005}
      {Igual "E Helmholtz em 0" {FundHelmholtz 0.0} 0.5}
      {Perto "salto da derivada Helmholtz"
       ({FundHelmholtz 0.001} - {FundHelmholtz 0.0}) / 0.001 -
       ({FundHelmholtz 0.0} - {FundHelmholtz ~0.001}) / 0.001
       ~1.0 0.001}
      {Perto "fluxo Laplace 2D"
       {Simpson fun {$ T} 1.0 / (2.0 * Pi) end 0.0 2.0 * Pi 200}
       1.0 0.000001}
      {Perto "E Laplace 2D em e" {FundLaplace2D 2.718281828459045}
       0.159155 0.00001}
      {Perto "E Laplace 3D em 1" {FundLaplace3D 1.0} ~0.079577 0.000001}
      {Perto "fluxo Laplace 3D r=2"
       4.0 * Pi * 4.0 * (1.0 / (4.0 * Pi * 4.0)) 1.0 0.000001}
      {Perto "integral núcleo do calor"
       {Simpson fun {$ X} {NucleoCalor 0.25 X} end ~6.0 6.0 4000}
       1.0 0.0001}
      {Perto "variância do calor = 2t"
       {Simpson fun {$ X} X * X * {NucleoCalor 0.25 X} end
        ~6.0 6.0 4000} 0.5 0.0001}
      {Igual "onda E(2,1)=1/2" {FundOnda 2.0 1.0} 0.5}
      {Igual "onda E(1,2)=0" {FundOnda 1.0 2.0} 0.0}
      {Print "Testes Oz: " # {Int.toString @Total - @Falhas} # "/" #
              {Int.toString @Total} # " passaram"}
      if @Falhas > 0 then {Application.exit 1} end
   end

   %% ---------- programa principal ----------
   Args = {Application.getCmdArgs plain}
   %% Remove um eventual "--" inicial (ozengine o repassa).
   ArgsLimpos = case Args of "--"|R then R else Args end
in
   case ArgsLimpos of nil then {CmdDemo}
   [] Cmd|Resto then
      case Cmd of "--version" then {Print "ARA 392 1.0.0"}
      [] "versao" then {Print "ARA 392 1.0.0"}
      [] "demo" then {CmdDemo}
      [] "delta" then
         {CmdDelta case Resto of E|_ then {ParseFloat E} else 0.25 end}
      [] "heaviside" then {CmdHeaviside}
      [] "derivadas" then {CmdDerivadas}
      [] "convolucao" then {CmdConvolucao}
      [] "fourier" then {CmdFourier}
      [] "fundamental" then {CmdFundamental}
      [] "grafico" then {CmdGrafico}
      [] "pagina" then {CmdPagina}
      [] "api" then
         case Resto of Rota|R2 then
            {CmdApi Rota case R2 of E|_ then {ParseFloat E} else 0.25 end}
         else {CmdApi "resumo" 0.25} end
      [] "testes" then {CmdTestes}
      [] "ajuda" then {CmdAjuda}
      [] "--help" then {CmdAjuda}
      else
         {Print "Comando desconhecido: " # Cmd}
         {CmdAjuda}
         {Application.exit 2}
      end
   end
   {Application.exit 0}
end
