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
title: "Trabalho 1: Equações Elípticas"
author: "vrncff"
geometry: margin=2cm
output: pdf_document
abstract: Dada a EDP elíptica anisotrópica $u_{xx} + 3 u_{yy} - c u_{y} = 0$, busca-se estudar e implementar em Python uma solução numérica. A partir de métodos de diferenças finitas de segunda ordem e de comparações com a solução analítica, é feita uma discussão breve a respeito da formulação do problema numérico e seus resultados, mostrando graficamente a convergência alcançada de ordem $\mathcal{O} (h^2)$, sendo $h$ o tamanho do passo na malha. 
lang: pt-BR
#/[]
---

# 1. Introdução

A modelagem matemática de fenômenos físicos como transferência de calor e escoamento em meios porosos frequentemente recai em técnicas envolvendo equações diferenciais parciais. O modelo clássico da Equação de Laplace, $\nabla^2 u = 0$, descreve processos difusivos em meios isotrópicos, no entanto, em muitos problemas reais, as propriedades do meio variam de acordo com a direção (qualidade de anisotropia).

Neste trabalho, é feita uma investigação sobre o estado estacionário de uma região retangular sujeita a um modelo de convecção-difusão anisotrópico. Para o domínio $\Omega = [0,1] \times [-1, 1]$ temos a equação

\begin{align*}
u_{xx} + 3 u_{yy} = c u_{y},
\end{align*}

em que, nas fronteiras verticais são dadas as condições de contorno

$$
u(0,y) = u (1,y) = 0,\ \forall y \in [-1,1],
$$

e, nas fronteiras horizontais,

$$
(\nabla u \cdot \mathbf{n}) \mid_{(x, -1)} = e \sin(2\pi x), \quad (\nabla u \cdot \mathbf{n} + u) \mid_{(x, 1)} = 0,\  \forall x \in [0,1].
$$

O objetivo deste relatório é apresentar a discretização deste problema utilizando métodos de diferenças finitas de segunda ordem, contando com implementação e estudo computacional e comparação de resultados com a solução analítica do problema. Para fins de maior conveniência, fixamos a constante $c = 4\pi^{2} - 3$, com a qual podemos considerar a solução analítica $u(x,y) = e^{-y} \sin(2 \pi x)$. 

# 2. Discretização do Problema

O estêncil de diferenças finitas
--------------------------------

O problema a ser discretizado é descrito pela equação

$$
u_{xx} + 3 u_{yy} - c u_{y} = 0,
$$

como queremos chegar em uma precisão numérica de segunda ordem ($\mathcal{O} (h^{2})$), substituímos os operadores diferenciais por aproximações de diferenças finitas centradas. Para tal, consideramos uma malha cartesiana uniforme formada por pares $(x_{i}, y_{j})$.

$\pagebreak$

Tratando dos pontos internos da malha, termo a termo, temos:

\begin{align*}
u_{xx} (x_{i}, y_{j}) &\approx \frac{ U_{i-1,j} - 2U_{i,j} + U_{i+1,j}  }{ h^{2} },\\
u_{yy} (x_{i}, y_{j}) &\approx \frac{ U_{i,j-1} - 2 U_{i,j} + U_{i,j+1}  }{ h^{2} },\\
u_{y} (x_{i} , y_{j}) &\approx \frac{ U_{i,j+1} - U_{i,j-1}  }{ 2h }.\\
\end{align*}

Em seguida, substituindo os operadores na equação original e multiplicando por $h^{2}$, chegamos no estêncil de cinco pontos:

$$
\left(\frac{ U_{i-1,j} - 2U_{i,j} + U_{i+1,j}  }{ h^{2} }\right) + 3 \left(\frac{ U_{i,j-1} - 2 U_{i,j} + U_{i,j+1}  }{ h^{2} }\right) - c \left(\frac{ U_{i,j+1} - U_{i,j-1}  }{ 2h }\right) = 0,
$$

que é igual a 

\begin{align}
U_{i-1,j} + U_{i+1,j} + \left( 3 + \frac{ ch  }{ 2 } \right) U_{i,j-1} + \left( 3 - \frac{ ch  }{ 2 } \right) U_{i,j+1} - 8 U_{i,j} = 0.
\label{eq:1}
\end{align}

Tratamento das condições de contorno
------------------------------------

São dadas, nas bordas verticais ($x =0$ e $x = 1$), condições de Dirichlet e, nas bordas horizontais ($y = -1$ e $y = 1$), de Neumann e de Robin, respectivamente. A fim de manter a convergência do método de segunda ordem, é preciso esclarecer o tratamento dos pontos extremos da malha. Considere os índices $i = 0, 1, \dots, m_x$ e $j = 0 ,1, \dots, m_y$.

Não precisaremos nos preocupar com as fronteiras verticais, pois os valores já são conhecidos: $u(0,y) = u(1,y) = 0$, então, para nossa aproximação, já temos garantido que $U_{0,j} = 0$ e $U_{m_x, j} = 0$, sem necessidade de tratar de pontos externos à malha.

### Fronteira Inferior (Neumann)

Já na fronteira inferior, temos que o vetor $\mathbf{n} = (0, -1)$. Assim, podemos escrever a condição exigida como $u_{y} = -e \sin(2\pi x)$ e, considerando uma linha externa de índice $j = -1$, podemos aproximar a derivada parcial com diferenças finitas centradas sobre o ponto da borda ($j=0$):

$$
\frac{ U_{i,1} - U_{i, -1}  }{ 2h } = -e \sin (2\pi x_{i}).
$$

Isolando $U_{i, -1}$, temos

$$
U_{i, -1} = U_{i, 1} + 2 h e \sin (2\pi x_{i}),
$$

e, substituindo em $\eqref{eq:1}$ para a linha da borda inferior:

$$
U_{i-1, 0} + U_{i+1, 0} + \left( 3 + \frac{ ch  }{ 2 }\right) \left( U_{i,1} + 2 he \sin(2\pi x_{i})\right) + \left( 3 - \frac{ ch  }{ 2 } \right) U_{i,1} - 8 U_{i, 0} = 0
$$

que se simplifica para

$$
U_{i-1, 0} + U_{i+1, 0} - 8 U_{i, 0} + 6 U_{i, 1} = -(6h+ch^{2}) e \sin (2\pi x_{i}).
$$

### Fronteira superior (Robin)

De forma parecida, para a fronteira superior, $\mathbf{n} = (0,1)$, então, $u_{y} + u = 0$. Definimos uma linha externa de índice $j = m_y + 1$ e, aplicando diferenças finitas centradas no ponto da borda:

$$
\frac{ U_{i, m_y+1} - U_{i , m_y-1}  }{ 2h } + U_{i, m_y} = 0 \iff U_{i, m_y+1} = U_{i, m_y-1} - 2h U_{i, m_y}.
$$

Prosseguimos substituindo no estêncil de 5 pontos para $j = m_y$, note que os pesos dos vizinhos inferiores e superiores se alteram:

$$
U_{i-1, m_y} + U_{i+1, m_y} + \left( 3 + \frac{ ch  }{ 2 } \right) U_{i, m_y-1} + \left( 3 - \frac{ ch  }{ 2 } \right) \left( U_{i, m_y-1} - 2h U_{i, m_y} \right) - 8 U_{i, m_y} = 0,
$$

por fim, temos que

$$
U_{i-1, m_y} + U_{i+1,m_y} + 6 U_{i, m_y-1} - (8 + 6h -ch^{2}) U_{i, m_y} = 0.
$$

Feitos esses tratamentos, temos o sistema linear completamente definido, e podemos prosseguir para a exploração computacional. A estrutura da matriz $A$, para nosso sistema $AU = F$, ficou como a seguinte:

# 3. Implementação e Resultados

Apoio computacional
-------------------

A implementação foi desenvolvida em linguagem Python, utilizando a biblioteca `scipy` para a montagem e resolução do sistema linear esparso, e `numpy` para a manipulação das matrizes de coordenadas. As visualizações de superfície foram geradas por meio da biblioteca `matplotlib`. O arquivo fonte acompanha a entrega.

Testando diferentes malhas
--------------------------

Iniciando a avaliação com um passo de malha h=0.1 , as superfícies geradas para a solução numérica e para a analítica apresentam grande similaridade visual, como disposto na Figura 1. O método adequadamente satisfaz as características da superfície, como a oscilação senoidal e as condições de Dirichlet.

\begin{figure}[H]
  \centering
  {\includegraphics[width=1\textwidth]{comparacao_solucoes.png}}
  \caption{Superfícies geradas pela solução numérica ($h = 0.1$) e analítica }
  \label{fig:comp}
\end{figure}

A fim de entender melhor a aproximação, a Figura 2 mostra o erro absoluto ponto a ponto, observando-se que o erro não é uniforme, concentrando-se em duas faixas ($x \approx 0.25$ e $x \approx 0.75$), justamente correspondentes aos máximos e mínimos da superfície.

\begin{figure}[H]
  \centering
  {\includegraphics[width=0.65\textwidth]{erro_absoluto.png}}
  \caption{Erro absoluto ponto a ponto das soluções para $h=0.1$.}
  \label{fig:err}
\end{figure}

Essa amplificação do erro na fronteira inferior pode ser explicada pela dependência da solução de $\sin (2\pi x)$ naquela região. Como estamos tratando de aproximações de derivadas de segunda ordem da equação, o erro de truncamento da Série de Taylor é dominado pela quarta derivada da solução exata, isto é,$u_{xxxx} = 16 \pi^4 e^{-y} \sin(2\pi x)$, com um fator multiplicativo expressivo de $16 \pi^4$. Ao longo do eixo vertical, entretanto, esse erro é amortecido, o que é explicado pelo fator exponencial $e^{-y}$.

Considerações sobre convergência
--------------------------------
Considerando malhas progressivamente mais refinadas ($h = 0.2, 0.1, 0.05, ...$), é possível testar o comportamento assintótico do erro do método implementado. Representando graficamente o máximo do erro para cada $h$, percebe-se um bom alinhamento com a reta de referência de ordem $\mathcal{O} (h^{2})$, como pode ser feito na Figura 3. Essa sobreposição indica que, a cada redução do passo da malha, o erro numérico decai quadraticamente. O bom tratamento das condições de contorno permitiu que fosse preservada a acurácia de segunda ordem em todo domínio.

\begin{figure}[H]
  \centering
  {\includegraphics[width=0.65\textwidth]{convergencia_loglog.png}}
  \caption{Gráfico representando o máximo do erro absoluto para cada escolha de passo $h$.}
  \label{fig:conv}
\end{figure}


# 4. Conclusões

O trabalho conseguiu realizar con sucesso a discretização e resolução numérica da EDP elíptica anisotrópica proposta, aplicando um estêncil de 5 pontos no domínio e contando com o bom tratamento de condições de contorno (Neumann, Robin e Dirichlet) ao manipular pontos de fora da malha.

O método implementado foi capaz de atingir experimentalmente a convergência global de ordem $\mathcal{O} (h^{2})$ desejada, acompanhando o entendimento teórico das ferramentas aplicadas, verificado com testes de diferentes tamanhos de malha. O código fonte em Python acompanha o envio do relatório.

\begin{thebibliography}{99}

\bibitem{simeoni}
Sousa, F. S. \textit{Notas de Aula: SME0202 - Métodos Numéricos em Equações Diferenciais}. Instituto de Ciências Matemáticas e de Computação (ICMC-USP), São Carlos.
\end{thebibliography}
