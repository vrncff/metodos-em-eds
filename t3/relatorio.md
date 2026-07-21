---
header-includes: #[]/
  - \usepackage{graphicx}
  - \usepackage{float}
  - \usepackage{amsmath}
  - \usepackage{amsthm}
  - \newtheorem{theorem}{Theorem}
  - \newtheorem{corollary}{Corollary}
  - \newtheorem{lemma}{Lemma}
  - \newtheorem{proposition}{Proposition}
  - \newtheorem{definition}{Definition}
  - \newtheorem{example}{Example}
  - \newtheorem{teorema}{Teorema}
  - \newtheorem{corolario}{Corolário}
  - \newtheorem{lema}{Lema}
  - \newtheorem{proposicao}{Proposição}
  - \newtheorem{definicao}{Definição}
  - \newtheorem{exemplo}{Exemplo}
  - \newenvironment{prova}[1][Prova]{\begin{proof}[\textit{#1}]}{\end{proof}}
#/[]
---

---
#[]/
title: "Trabalho 3: Equações Parabólicas e Hiperbólicas"
author: "vrncff"
geometry: margin=2cm
output: pdf_document
abstract: Dada a equação unidimensional de advecção-difusão $u_{t} + u_{x} = \text{Pe}^{-1} u_{xx}$ com contorno periódico, busca-se estudar e implementar em Python uma solução numérica explícita. A partir de diferenças finitas com diferenças progressivas no tempo, comparam-se as discretizações com termo advectivo centrado e Upwind, analisando-se a estabilidade pelo critério de Von Neumann. É feita uma discussão a respeito do comportamento dos métodos nos casos difusivo dominante ($\text{Pe} \ll 1$) e advectivo dominante ($\text{Pe} \gg 1$), evidenciando comportamento difusivo da estratégia Upwind e a perda de estabilidade do método centrado quando o número de Péclet ultrapassa o limiar das centenas.
lang: pt-BR
#/[]
---

# 1. Introdução

A modelagem da interação entre processos advectivos e difusivos é um problema recorrente na aproximação numérica de equações diferenciais parciais, com aplicação direta em escoamentos transientes, difusão de quantidade de movimento e transporte de calor. A partir da Lei de Conservação de uma propriedade material $u$, combinada com a Lei de Fick (ou Fourier, para o caso do calor), chega-se na equação unidimensional de advecção-difusão. Em sua forma adimensional, com termo fonte nulo, o problema estudado neste trabalho é

\begin{align*}
u_{t} + u_{x} = \frac{1}{\text{Pe}} u_{xx}, \quad 0 \le x \le 15, \quad 0 \le t \le 12,
\end{align*}

sujeito a condições de contorno periódicas e à condição inicial

$$
u(x,0) = e^{-20(x-2)^{2}} + e^{-(x-5)^{2}},
$$

que descreve dois pulsos gaussianos.

O balanço entre os dois mecanismos de transporte é caracterizado pelo número de Péclet ($\text{Pe}$). Para $\text{Pe} \ll 1$ a difusão é dominante e a equação se aproxima de uma equação parabólica de difusão pura, e para $\text{Pe} \gg 1$ a advecção é dominante e a equação se aproxima de uma equação hiperbólica de advecção de velocidade $a = 1$. O objetivo deste relatório é discretizar o problema por meio de formulações explícitas de segunda ordem no espaço, implementá-las computacionalmente e discutir como cada uma se comporta.

# 2. Discretização do Problema

Considere uma malha uniforme com $x_{j} = j h$ e $t_{n} = n k$, em que $h$ é o passo espacial e $k$ o passo temporal. Denote por $U_{j}^{n}$ a aproximação de $u(x_{j}, t_{n})$. A periodicidade é dada fazendo $U_{-1}^{n} = U_{N-1}^{n}$ e $U_{N}^{n} = U_{0}^{n}$. Por conveniência, introduzem-se o número de Courant e o termo de difusão,

$$
\nu = \frac{a k}{h} = \frac{k}{h}, \qquad \mu = \frac{k}{\text{Pe}\, h^{2}}.
$$

Uma primeira discretização
--------------------------

Aplicando diferenças progressivas no tempo e centradas no espaço a todos os termos, obtém-se

$$
\frac{U_{j}^{n+1} - U_{j}^{n}}{k} + \frac{U_{j+1}^{n} - U_{j-1}^{n}}{2h} = \frac{1}{\text{Pe}} \frac{U_{j-1}^{n} - 2 U_{j}^{n} + U_{j+1}^{n}}{h^{2}}.
$$

Isolando o valor no novo instante de tempo, chega-se ao método explícito:

\begin{align}
U_{j}^{n+1} = \left( \mu + \frac{\nu}{2} \right) U_{j-1}^{n} + (1 - 2\mu) U_{j}^{n} + \left( \mu - \frac{\nu}{2} \right) U_{j+1}^{n},
\label{eq:centrado}
\end{align}

que é abreviado, em inglês, para FTCS (forward time-centered space).

Aplicação de estratégia Upwind
------------------------------
 
Mantendo a aproximação centrada para o termo difusivo $\text{Pe}^{-1} u_{xx}$, mas usando diferenças regressivas de primeira ordem para o termo advectivo $u_{x}$ (estratégia Upwind para $a = 1 > 0$), obtém-se

$$
\frac{U_{j}^{n+1} - U_{j}^{n}}{k} + \frac{U_{j}^{n} - U_{j-1}^{n}}{h} = \frac{1}{\text{Pe}} \frac{U_{j-1}^{n} - 2 U_{j}^{n} + U_{j+1}^{n}}{h^{2}},
$$

ou seja,

\begin{align}
U_{j}^{n+1} = (\nu + \mu) U_{j-1}^{n} + (1 - \nu - 2\mu) U_{j}^{n} + \mu\, U_{j+1}^{n}.
\label{eq:upwind}
\end{align}

# 3. Análise de Estabilidade de Von Neumann

Como temos condições de contorno periódicas, a análise de Von Neumann é aplicável. Substituindo $U_{j}^{n} = e^{\,i j h \xi}$ e $U_{j}^{n+1} = g(\xi)\, e^{\,i j h \xi}$ no método, ele será estável quando o fator de amplificação satisfaz $|g(\xi)| \le 1$. Aplicando à formulação Upwind \eqref{eq:upwind}:

Faça $\beta = \xi h$, queremos avaliar:

$$
g(\xi) = (1 - \nu - 2\mu) + (\nu + \mu) e^{-i\beta} + \mu\, e^{i\beta}.
$$

Agrupando as exponenciais por meio de $e^{i\beta} + e^{-i\beta} = 2\cos\beta$ e $e^{i\beta} - e^{-i\beta} = 2i\sin\beta$, separam-se as partes real e imaginária,

$$
g(\xi) = 1 - (\nu + 2\mu)(1 - \cos\beta) - i\, \nu \sin\beta.
$$

Use $1 - \cos\beta = 2\sin^{2}(\beta/2)$ e $\sin\beta = 2\sin(\beta/2)\cos(\beta/2)$, o módulo ao quadrado é

$$
|g(\xi)|^{2} = \Big[ 1 - 2(\nu + 2\mu)\sin^{2}(\beta/2) \Big]^{2} + 4\nu^{2} \sin^{2}(\beta/2)\cos^{2}(\beta/2).
$$

Definindo $s = \sin^{2}(\beta/2) \in [0,1]$ e $K = \nu + 2\mu$, e expandindo,

$$
|g(\xi)|^{2} - 1 = 4 s \Big[ s\,(K^{2} - \nu^{2}) - (K - \nu^{2}) \Big].
$$

Como $K = \nu + 2\mu \ge \nu \ge 0$, temos $K^{2} - \nu^{2} = 2\mu(2\nu + 2\mu) \ge 0$, sendo que o termo entre colchetes é crescente em $s$ com máximo em $s = 1$:

$$
\left. \big[ s(K^{2} - \nu^{2}) - (K - \nu^{2}) \big] \right|_{s=1} = K^{2} - K = K(K - 1).
$$

Como queremos $|g(\xi)|^{2} \le 1$ para todo $\xi$, então, devemos ter $K(K-1) \le 0$, isto é, $K = \nu + 2\mu \le 1$. Substituindo as definições de $\nu$ e $\mu$,

$$
\frac{k}{h} + \frac{2k}{\text{Pe}\, h^{2}} \le 1 \iff k \le \frac{h^{2}}{2 \text{Pe}^{-1} + h}.
$$

Recuperamos o primeiro termo de $k < \min\{ h^{2}/(2\text{Pe}^{-1} + h),\, h \}$ imposto no enunciado. Ainda, note que a condição $\nu + 2\mu \le 1$ implica $\nu \le 1$, ou seja, a condição CFL advectiva $k \le h$ é satisfeita. O método Upwind é, assim, condicionalmente estável sob a restrição $k \le h^{2}/(2 \text{Pe}^{-1} + h)$.

# 4. Resultados e Discussão

Apoio computacional
-------------------

A implementação foi desenvolvida em linguagem Python, utilizando `numpy` para auxiliar com os métodos e `matplotlib` para as visualizações. Em todos os experimentos fixou-se $h = 0.05$ e $k = 0.9 \cdot \min\{ h^{2}/(2\text{Pe}^{-1} + h),\, h \}$, respeitando a restrição estabelecida. O código fonte acompanha a entrega.

Visualizando diferentes $\text{Pe}$ (FTCS)
------------------------------------------

A Figura 1 apresenta as superfícies $u(x,t)$ obtidas pelo método centrado \eqref{eq:centrado} para três casos. Em (I), com $\text{Pe} = 0.23$, a difusão domina, com os dois pulsos gaussianos se espalhando rapidamente. Em (II), com $\text{Pe} = 1$, advecção e difusão atuam em escalas comparáveis, e os pulsos são simultaneamente transportados e atenuados. Já em (III), com $\text{Pe} = 50$, a advecção domina, com os pulsos deslocando-se com velocidade $a = 1$, preservando boa parte de sua amplitude e sendo visível que há condições de contorno periódicas.

\begin{figure}[H]
  \centering
  {\includegraphics[width=1\textwidth]{solucoes_3d.png}}
  \caption{Superfícies $u(x,t)$ obtidas pelo método centrado para os três valores de $\text{Pe}$.}
  \label{fig:3d}
\end{figure}

Comportamento de perfis temporais (Upwind)
------------------------------------------

A Figura 2 exibe a solução com a estratégia Upwind \eqref{eq:upwind} como função de $x$ em seis tempos igualmente espaçados ($t = 0,\ 1.4,\ 2.8,\ 4.2,\ 5.6$ e $7$) e para quatro valores de $\text{Pe}$. Para $\text{Pe} = 0.23$ a solução colapsa quase imediatamente para uma linha reta, prevalecendo a difusão. Para $\text{Pe} = 1$, os pulsos se espalham e decaem enquanto são lentamente transportados. Já nos casos de $\text{Pe} = 10$ e $\text{Pe} = 100$, a advecção prevalece, sendo os pulsos transportados para a direita com a perda de amplitude diminuindo à medida que $\text{Pe}$ cresce (isto é, conforme a difusão $\text{Pe}^{-1}$ enfraquece).

\begin{figure}[H]
  \centering
  {\includegraphics[width=1\textwidth]{perfis_upwind.png}}
  \caption{Perfis $u(x)$ pela estratégia Upwind em seis tempos igualmente espaçados, para diferentes valores de $\text{Pe}$.}
  \label{fig:perfis}
\end{figure}

Para $\text{Pe}$ pequeno, é mais fácil visualizar a evolução temporal com uma diferente discretização do tempo, conforme na Figura 3.

\begin{figure}[H]
  \centering
  {\includegraphics[width=1\textwidth]{perfis_upwind2.png}}
  \caption{Perfis $u(x)$ pela estratégia Upwind em seis tempos igualmente espaçados, para valores pequenos de $\text{Pe}$.}
  \label{fig:perfis2}
\end{figure}


Comparativo entre métodos
-------------------------

O método Upwind destaca-se pela sua estabilidade em cenários onde a advecção é predominante ($\text{Pe} > 1$). A sua formulação introduz um erro de truncamento (aproximando $u_t + a u_x = \frac{ ah  }{ 2 } u_{xx}$ para a equação de advecção) que permite uma solução livre de instabilidades. Essa característica, no entanto, suaviza os resultados de forma artificial e atenua os picos da solução, o que pode ser observado no painel esquerdo da Figura 4.

Por outro lado, o método centrado é vantajoso justamente por não gerar essa dissipação numérica extra, mas perde aplicabilidade conforme o número de Péclet aumenta. Para valores de $\text{Pe}$ na ordem das centenas, as restrições de estabilidade do método são violadas, tornando-o incondicionalmente instável: os erros numéricos se acumulam e a solução diverge de maneira exponencial, como mostrado no painel direito da Figura 4.

\begin{figure}[H]
  \centering
  {\includegraphics[width=1\textwidth]{comparacao_metodos.png}}
  \caption{Comparação entre os métodos. À esquerda, perfis em $t = 12$ para $\text{Pe} = 60$ (Upwind mais difusivo, centrado mais oscilatório). À direita, evolução de $\max_{x}|U^{n}|$ em escala logarítmica para $\text{Pe}$ na faixa das centenas, evidenciando a divergência do método centrado.}
  \label{fig:comp}
\end{figure}

Restrições do passo de tempo
----------------------------

A Figura 5 mostra, em escala logarítmica, os dois termos da restrição $k < \min\{h^2/(2\text{Pe}^{-1} + h), h\}$ em função de $\text{Pe}$, com $h$ fixo. 

\begin{figure}[H]
  \centering
  {\includegraphics[width=0.65\textwidth]{restricoes_dt.png}}
  \caption{Termos da restrição de $\Delta t$ em função de $\text{Pe}$ (escala logarítmica).}
  \label{fig:restr}
\end{figure}

Nota-se uma grande restrição de passo de tempo para $\text{Pe}$ pequeno, até o teto igual ao passo espacial na malha para $\text{Pe} \to \infty$, quando $\text{Pe}$ cruza a casa das centenas.

Como consequência, então, podemos abordar o problema de formas distintas: quando o comportamento difusivo é dominante ($\text{Pe} \ll 1$), a exigência de passo de tempo pequeno torna a resolução custosa computacionalmente, sendo sugestivo o estudo de uso de métodos incondicionalmente estáveis (geralmente implícitos). Já para um comportamento mais equilibrado, a modelagem depende de uma escolha entre tolerar a introdução de oscilações na onda transportada (centrado) ou a introdução de uma difusão numérica (Upwind), dependente da aplicação.

Por outro lado, quando predomina a advecção, o comportamento do método centrado é instável (vide Figura 4), sendo necessário aplicar a estratégia Upwind a fim de modelar o problema.

# 5. Conclusões

O trabalho discretizou e resolveu numericamente a equação de advecção-difusão unidimensional com contorno periódico por meio de dois métodos explícitos que diferem nas diferenças centradas e estratégia Upwind para o termo advectivo. A análise de estabilidade de Von Neumann do método Upwind forneceu a restrição $k \le h^{2}/(2\text{Pe}^{-1} + h)$, que reproduz o primeiro termo da condição imposta no enunciado.

Os experimentos confirmaram os comportamentos limite esperados: domínio da difusão para $\text{Pe} \ll 1$ e da advecção para $\text{Pe} \gg 1$. A comparação entre os métodos evidenciou a escolha entre a dissipação numérica do Upwind e o método centrado (FTCS), que introduz oscilações na solução para $\text{Pe}$ adequado e diverge para $\text{Pe}$ da ordem de centenas, motivando, por fim, a escolha de um método acima de outro. O código fonte em Python acompanha o envio do relatório.

\begin{thebibliography}{99}

\bibitem{sousa}
Sousa, F. S. \textit{Notas de Aula: SME0202 - Métodos Numéricos em Equações Diferenciais}. Instituto de Ciências Matemáticas e de Computação (ICMC-USP), São Carlos.
\end{thebibliography}
