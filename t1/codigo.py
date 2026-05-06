import numpy as np
import matplotlib.pyplot as plt
from scipy.sparse import lil_matrix, csr
from scipy.sparse.linalg import spsolve

def solve(h):
    """
    Controi a malha, monta a matriz, resolve o sistema
    """

    # parametro do problema
    c = 4 * np.pi**2 - 3

    x = np.arange(0, 1 + h/2, h)
    y = np.arange(-1, 1 + h/2, h)
    Nx = len(x); Ny = len(y)
    N = Nx * Ny

    # malha
    X, Y = np.meshgrid(x,y)

    # matrizes
    A = lil_matrix((N,N))
    F = np.zeros(N)

    for j in range(Ny):
        for i in range(Nx):
            k = i + j * Nx

            # Dirichlet
            if i == 0 or i == Nx - 1:
                A[k, k] = 1
                F[k] = 0
                
            # Neumann
            elif j == 0:               
                A[k, k] = -8           # coeficiente central
                A[k, k - 1] = 1        # vizinho da esquerda 
                A[k, k + 1] = 1        # " " direita
                A[k, k + Nx] = 6       # " " cima
                
                F[k] = -(6*h + c*h**2) * np.e * np.sin(2 * np.pi * x[i])
                
            # Robin
            elif j == Ny - 1:
                A[k, k] = -(8 + 6*h - c*h**2)
                A[k, k - 1] = 1
                A[k, k + 1] = 1
                A[k, k - Nx] = 6             
                
                F[k] = 0
                
            # Pontos internos
            else:
                A[k, k] = -8
                A[k, k - 1] = 1
                A[k, k + 1] = 1
                A[k, k - Nx] = 3 + (c*h)/2
                A[k, k + Nx] = 3 - (c*h)/2
    
    A = A.tocsr()
    U_1D = spsolve(A, F)
    U = U_1D.reshape((Ny,Nx))

    U_exato = np.exp(-Y) * np.sin(2 * np.pi * X)

    return U, U_exato, X, Y

U, U_exato, X, Y = solve(0.1)
erro_abs = np.abs(U - U_exato)

# graficos
fig1 = plt.figure(figsize=(14, 6))

# numerica
ax1 = fig1.add_subplot(121, projection='3d')
surf1 = ax1.plot_surface(X, Y, U, cmap='viridis', edgecolor='none')
ax1.set_title('Solução Numérica (h=0.1)')
ax1.set_xlabel('x')
ax1.set_ylabel('y')
ax1.set_zlabel('u(x,y)')
ax1.set_zticks([])
fig1.colorbar(surf1, ax=ax1, shrink=0.5, aspect=10)

# analitica
ax2 = fig1.add_subplot(122, projection='3d')
surf2 = ax2.plot_surface(X, Y, U_exato, cmap='viridis', edgecolor='none')
ax2.set_title('Solução Analítica')
ax2.set_xlabel('x')
ax2.set_ylabel('y')
ax2.set_zticks([])
fig1.colorbar(surf2, ax=ax2, shrink=0.5, aspect=10)

plt.savefig('comparacao_solucoes.png', dpi=300)
#plt.show()

# erro
fig2 = plt.figure(figsize=(8, 6))
ax3 = fig2.add_subplot(111, projection='3d')

surf3 = ax3.plot_surface(X, Y, erro_abs, cmap='inferno', edgecolor='none')
ax3.set_title('Erro Absoluto')
ax3.set_xlabel('x')
ax3.set_ylabel('y')
ax3.set_zticks([])
fig2.colorbar(surf3, ax=ax3, shrink=0.5, aspect=10)

plt.savefig('erro_absoluto.png', dpi=300)
#plt.show()

# definindo tamanhos de malhas
h_values = np.array([0.2, 0.1, 0.1/2, 0.1/(2*2), 0.1/(2*4), 0.1/(2*8), 0.1/(2*16)])
erros = []

for h in h_values:
    U, U_exato, _, _ = solve(h)
    erro_max = np.max(np.abs(U - U_exato))

    erros.append(erro_max)

    print(f"h = {h}; Erro maximo = {erro_max}")

# grafico
fig3 = plt.figure(figsize=(8, 6))

plt.loglog(h_values, erros, marker='o', linestyle='-', color='black', label='Erro Numérico')

# reta referencia, comeca no 1o ponto
referencia_O2 = (erros[0] / h_values[0]**2) * (h_values**2)
plt.loglog(h_values, referencia_O2, marker='', linestyle='--', color='red', label='Referência $\mathcal{O}(h^2)$')

plt.xlabel('Tamanho do passo (h)')
plt.ylabel('Erro Máximo')
plt.grid(True, which="both", ls="--", alpha=0.5)
plt.legend()

plt.savefig('convergencia_loglog.png', dpi=300, bbox_inches='tight')
#plt.show()
