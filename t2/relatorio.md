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
title: "Trabalho 2: Problemas de Valor Inicial"
author: "vrncff"
geometry: margin=2cm
output: pdf_document
abstract: Dados os problemas de valor inicial (PVI) do pêndulo simples e duplo, busca-se estudar e implementar em Python diferentes soluções numéricas. A partir dos métodos de Euler explícito, Euler implícito e Runge-Kutta de 4ª ordem (RK4), e de comparações com a solução exata, é feita uma breve discussão a respeito da formulação e características do problema numérico. Os resultados mostram graficamente propriedades de ordem de convergência temporal e (não) conservação de energia mecânica para o pêndulo simples, e de sensibilidade do modelo de pêndulo duplo em relação às condições iniciais, que induz comportamento caótico no sistema.
lang: pt-BR
#/[]
---

# 1. Introdução

O estudo de sistemas oscilantes é de fundamental importância para a Física, uma vez que fornece as bases matemáticas para a compreensão de fenômenos complexos em áreas como a mecânica clássica e eletromagnetismo. Caracterizados por forças restauradoras dependentes da posição, esses sistemas atuam como modelos simplificados essenciais para a investigação de dinâmicas não lineares, caos e transições de estabilidade. 

Nesse contexto, o pêndulo simples configura-se como um oscilador cuja modelagem resulta em uma equação diferencial ordinária de segunda ordem. Por outro lado, ao acoplar mais uma massa, é dada origem ao pêndulo duplo, um novo sistema regido por quatro EDOs de primeira ordem fortemente acopladas.

Diante disso, o presente trabalho tem como objetivo explorar soluções numéricas para os problemas de valor inicial (PVI) associados a estes dois modelos. Para o pêndulo simples, são implementados e comparados os métodos de Euler implícito e explícito e um método de Runge-Kutta de 4ª ordem (RK4) quanto às suas ordens de convergência temporal e propriedades de conservação de energia. Em seguida, o método RK4 é empregado para atestar os comportamentos caóticos do pêndulo duplo.

# 2. Formulação do Problema

Pêndulo simples
---------------

O modelo do pêndulo simples consiste em uma massa suspensa por uma haste rígida e inextensível, oscilando livremente em um plano vertical sob a ação exclusiva da gravidade. Desprezando forças dissipativas e adotando um sistema de unidades normalizado, o deslocamento angular $q(t)$ é dado pela seguinte EDO:

$$
q''(t) + \sin q(t) = 0.
$$

Para viabilizar a resolução por meio dos métodos numéricos escolhidos, é necessário reduzir a ordem da equação. Definindo $p(t) = q'(t)$ a velocidade angular, a EDO é reescrita como o sistema

$$
\begin{cases} q'(t) = p(t)\\ p'(t) = -\sin q(t)\end{cases},
$$

assim, é possível determinar uma formulação do tipo $u'(t) = f(u(t),t)$, onde $u(t) = [q(t)\ p(t)]^T$ com algum valor inicial $u(0)$ dado.


Pêndulo duplo
-------------

A extensão do modelo de pêndulo simples é o pêndulo duplo, caracterizado pela adição de uma segunda massa acoplada à primeira por meio de uma haste rígida e inextensível. Devido a esse acoplamento, o movimento de uma haste afeta diretamente a outra, havendo transferência de energia entre as partes. 

Sejam $q_1(t)$ e $q_2(t)$ as posições angulares de cada pêndulo individual e $p_1(t)$ e $p_2(t)$ as suas respectivas velocidades angulares. O movimento no espaço irá obedecer às seguintes equações:

$$
\begin{cases}
q_{1}'(t) = \frac{ p_{1} - p_{2} \cos (q_{1} - q_{2})  }{ 2 - \cos^2 (q_{1} - q_{2}) }\\
q_{2}'(t) = \frac{ 2p_{2} - p_{1} \cos(q_{1} - q_{2})  }{ 2 - \cos^2 (q_{1} - q_{2}) } \\ 
p_{1}'(t) = -A_{1} + A_{2} - 2 \sin q_{1}\\
p_{2}'(t) = A_{1} - A_{2} - \sin q_{2}  
\end{cases}
$$

em que os termos auxiliares $A_{1}$ e $A_{2}$ são dados por

$$
A_{1} = \frac{ p_{1} p_{2} \sin (q_{1} - q_{2})  }{ 1 + \sin^2 (q_{1} - q_{2}) }, \qquad A_{2} =\frac{ [p_{1}^2 + 2 p_{2}^2 - 2 p_{1} p_{2} \cos (q_{1} - q_{2})] \sin (q_{1} - q_{2}) \cos (q_{1} - q_{2})  }{ [1 + \sin^2 (q_{1} - q_{2})]^2 }.
$$

Defina, então, o vetor $u(t) = [q_{1}(t)\ q_{2}(t)\ p_{1}(t)\ p_{2}(t)]^T$ a fim de termos uma formulação do tipo $u'(t) = f(u(t), t)$ com algum valor inicial $u(0)$ dado.

Métodos numéricos utilizados
----------------------------

Para resolver numericamente os problemas de valor inicial (PVIs) descritos nas seções acima, cujo formato genérico é dado por $u'(t) = f(u(t), t)$, o domínio temporal é discretizado em passos de tamanho $h$. Assim, o objetivo é encontrar um conjunto de aproximações discretas $U^n$ tais que $U^n \approx u(t_{n})$, para cada $t_{n}$ da discretização escolhida. Os métodos a serem utilizados para os objetivos do trabalho são brevemente formulados a seguir.

### Método de Euler explícito

O método de passo único mais simples é o método de Euler explícito, derivado do truncamento da expansão em Série de Taylor de primeira ordem. Com esse método, obtém-se a equação

$$
U^{n+1} = U^{n} + h f(U^{n}, t_{n}),
$$

em que o estado futuro $U^{n+1}$ é calculado de maneira direta a partir do estado atual. É de simples implementação, mas possui ordem de convergência de apenas $\mathcal{O} (h)$ e, além disso, tem região de estabilidade bastante restrita, impondo maiores restrições no tamanho do passo $h$.

### Método de Euler implícito

Diferentemente da formulação explícita, o método de Euler implícito avalia $f$ no instante futuro $t_{n+1}$. Derivado também a partir da expansão em Série de Taylor, dessa vez em torno de $t_{n+1}$, é definido pela equação

$$
U^{n+1} = U^{n} + h f(U^{n+1}, t_{n+1}),
$$

em que $U^{n+1}$ encontra-se em ambos os lados da igualdade. Embora mantenha a mesma ordem de convergência de $\mathcal{O} (h)$, esta técnica apresenta uma região de estabilidade absoluta consideravelmente maior.

Devido à não linearidade de $f$, é preciso, no cálculo de cada passo, a resolução de um problema de busca de raízes da forma $G(U^{n+1}) = 0$, em que $G(x) = x - U^{n} - h f(x, t_{n+1})$. Para tanto, optou-se implementar e aplicar o método de Newton, dado pela relação

$$
x^{k+1} = x^{k} - J(x^{k})^{-1} G(x^{k}),
$$

sendo $J(x^{k})$ a matriz Jacobiana do sistema na iteração atual.


### Método de Runge-Kutta de 4ª ordem

Por último, foi utilizado também o método clássico de Runge-Kutta de 4ª ordem (RK4). Esta família de métodos atinge alta precisão calculando inclinações em estágios intermediários do passo de tempo, no caso, quatro estágios.

Temos as inclinações:

\begin{align*}
K^{1} &= f(U^{n}, t_{n})\\
K^{2} &= f \left( U^{n} + \frac{ h  }{ 2 } K^{1}, t_{n} + \frac{ h  }{ 2 }\right)\\
K^{3} &= f \left( U^{n} + \frac{ h  }{  2 } K^{2}, t_{n} + \frac{ h  }{ 2 } \right)\\
K^{4} &= f \left( U^{n} + h K^{3}, t_{n} + h \right),
\end{align*}

e o passo é dado por uma média ponderada dessas inclinações intermediárias

$$
U^{n+1} = U^{n} + \frac{ h  }{ 6 } (K^{1} + 2 K^{2} + 2 K^{3} + K^{4}).
$$

Trata-se de um método robusto que garante uma ordem de convergência teórica de $\mathcal{O} (h^{4})$.

# 3. Implementação e Resultados

Apoio computacional
-------------------

A implementação foi desenvolvida em Python, utilizando a biblioteca `numpy` para a manipulação vetorial e estruturação matemática, e `matplotlib` para a geração das visualizações gráficas. Adicionalmente, utilizou-se o script fornecido `RefSolution.py`, que utiliza as funções elípticas de Jacobi da biblioteca `scipy.special` para obter a solução analítica de referência do pêndulo simples. O código fonte completo acompanha este relatório.

Pêndulo simples
---------------

Conforme estabelecido pelo problema de valor inicial, os métodos foram aplicados partindo do repouso com uma amplitude inicial $q_{0} = \pi/4$. O comportamento temporal da posição angular $q(t)$, avaliado ao longo de $30$ segundos, é apresentado na Figura 1. Nota-se visualmente a degradação das soluções ao longo do tempo: o método de Euler Explícito apresenta um crescimento irreal da amplitude de oscilação, enquanto o Euler Implícito exibe um amortecimento artificial. O método RK4, por sua vez, consegue manter a amplitude inicial.

\begin{figure}[H]
    \centering
    {\includegraphics[width=.50\textwidth]{fig1_pendulo_simples.pdf}}
    \caption{Posição angular ao longo do tempo para cada método utilizado.}
\end{figure}

A fim de destacar o comportamento assintótico de cada algoritmo, foram escolhidas cinco malhas progressivamente mais finas ($h_{1} = 0.2, h_{2} = 0.1, \dots, h_{5} = 0.0125$) para avaliação da convergência temporal método a método. A Figura 2 ilustra o erro global máximo no plano log-log. Os dados se alinham satisfatoriamente com as retas de referência teóricas, constatando-se a ordem de $\mathcal{O} (h)$ para os métodos de Euler explícito e implícito e de $\mathcal{O} (h^{4})$ para o método de Runge-Kutta de quatro estágios.

\begin{figure}[H]
    \centering
    {\includegraphics[width=.60\textwidth]{fig2_pendulo_simples.pdf}}
    \caption{Comportamento do erro para diferentes malhas temporais.}
\end{figure}

Por fim, é também possível avaliar os retratos de fase para cada método no plano $p \times q$ (Figura 3). Em sistemas conservativos, o retrato de fase deve representar uma órbita fechada, no entanto, reitera-se os comportamentos induzidos pelos métodos de Euler implícito e explícito, que agem respectivamente diminuindo e aumentando a energia no sistema ao longo do tempo. Apenas o método de RK4 foi capaz de amenizar estes erros e preservar a conservação de energia do pêndulo. 

\begin{figure}[H]
    \centering
    {\includegraphics[width=1\textwidth]{fig3_pendulo_simples.pdf}}
    \caption{Retratos de fase para cada método aplicado.}
\end{figure}


Pêndulo duplo
-------------

Para a análise do pêndulo duplo, foi utilizado apenas o método RK4 e avaliado a massa inferior no plano cartesiano em dois cenários distintos.

Primeiramente, o sistema foi simulado a partir de um estado longe do repouso, sendo a trajetória apresentada na Figura 4 a partir dos ângulos iniciais $q_{1}(0) = q_{2}(0) = \pi/2$. O traçado faz uma varredura abrangente, difusa e aperiódica no plano, evidenciando a natureza complexa do sistema.

\begin{figure}[H]
    \centering
    {\includegraphics[width=.65\textwidth]{fig4_pendulo_duplo.pdf}}
    \caption{Trajetória da massa inferior do pêndulo duplo com $q_{1}(0)=q_{2}(0)=\pi/2$}
\end{figure}

A fim de explorar a sensibilidade do modelo físico, a Figura 5 consolida dois experimentos. No gráfico à esquerda, é tomado um estado inicial próximo ao equilíbrio com $q_{1} (0) = 0.2$ e $q_{2} (0) = 0.7$, ocorrendo um movimento mais estável, confinado espacialmente e quase-periódico. Já no gráfico à direita, são usadas as mesmas condições iniciais que na Figura 4, com a adição de uma segunda simulação levemente perturbado por $10^{-2}$ radianos em $q_{1}(0)$, evidenciando a partir da sobreposição das trajetórias o comportamento caótico do sistema e altamente sensível às condições iniciais ao longo do tempo.

\begin{figure}[H]
    \centering
    {\includegraphics[width=1\textwidth]{fig5_pendulo_duplo.pdf}}
    \caption{À esquerda, trajetória de um pêndulo duplo iniciado próximo ao equilíbrio. À direita, duas trajetórias iniciadas longe do equilíbrio, com leve perturbação de diferença. Note que as escalas são diferentes.}
\end{figure}

# 4. Conclusões
Foi validada satisfatoriamente a formulação e aplicação de métodos numéricos para os sistemas oscilantes explorados. Para o pêndulo simples, a análise gráfica confirmou a ordem de convergência teórica dos algoritmos empregados e evidenciou, no retrato de fase, que os métodos de Euler falham em conservar a energia mecânica do sistema ao longo do tempo. Em contrapartida, a precisão $\mathcal{O} (h^{4})$ do método de Runge-Kutta de 4ª ordem (RK4) garantiu a fidelidade ao sistema conservativo.

Já a respeito da modelagem do pêndulo duplo, o método de RK4 implementado foi capaz de simular a sensibilidade do modelo físico em relação às condições iniciais. Foi observado que ângulos iniciais pequenos resultam em movimento confinado e quase-periódico, enquanto o experimento de perturbação em ângulos maiores destacou visualmente o comportamento caótico das trajetórias do pêndulo.

\begin{thebibliography}{99}

\bibitem{simeoni}
Sousa, F. S. \textit{Notas de Aula: SME0202 - Métodos Numéricos em Equações Diferenciais}. Instituto de Ciências Matemáticas e de Computação (ICMC-USP), São Carlos.
\end{thebibliography}
