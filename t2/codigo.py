import numpy as np
import matplotlib.pyplot as plt
from scipy.special import ellipj
from scipy.special import ellipk

"""
1. Definindo funções

Implementações dos métodos e funções auxiliares para os experimentos.
"""

# Métodos
def explicit_euler(f, u0, t0, tf, h):
    """
    f: funcao do sistema, na forma de f(u,t)
    u0: array de condicoes iniciais
    t0: tempo inicial
    tf: tempo final
    h: tamanho do passo de tempo
    """

    # malha temporal
    t = np.arange(t0, tf + h, h)
    n_step = len(t)

    u = np.zeros((n_step, len(u0)))

    u[0] = u0

    for n in range(n_step - 1):
        u[n+1] = u[n] + h * f(u[n], t[n])

    return u, t

def newton_system(G, J_G, x0, tol=1e-6, max_iter=100):
    """
    Resolve o problema de encontrar a raiz de G(x) = 0 usando o Método de Newton.

    Onde:
    G: Função que retorna o vetor residual
    J_G: Função que retorna a matriz Jacobiana do residual
    x0: Chute inicial (array do NumPy)
    tol: Tolerância
    max_iter: Número máximo de iterações
    """
    x = x0.copy()

    for k in range(max_iter):
        res = G(x)
        jac = J_G(x)

        delta = np.linalg.solve(jac, -res)
        x = x + delta

        if np.linalg.norm(delta) < tol:
            return x, True

    return x, False

def implicit_euler(f, J_f, u0, t0, tf, h, tol=1e-6, max_iter=100):
    t = np.arange(t0, tf + h, h)
    n_steps = len(t)

    u = np.zeros((n_steps, len(u0)))
    u[0] = u0
    I = np.eye(len(u0))

    for n in range(n_steps - 1):
        x0 = u[n]
        t_next = t[n+1]

        def G_step(x):
            return x - u[n] - h * f(x, t_next)

        def J_G_step(x):
            return I - h * J_f(x, t_next)

        xf, converged = newton_system(G_step, J_G_step, x0, tol, max_iter)
        if not converged:
            print(f"Newton não convergiu no passo t={t_next}")

        u[n+1] = xf

    return u, t

def rk4(f, u0, t0, tf, h):
    t = np.arange(t0, tf + h, h)
    n_steps = len(t)

    u = np.zeros((n_steps, len(u0)))
    u[0] = u0

    for n in range(n_steps - 1):
        tn = t[n]
        un = u[n]

        k1 = f(un, tn)
        k2 = f(un + (h / 2.0) * k1, tn + (h / 2.0))
        k3 = f(un + (h / 2.0) * k2, tn + (h / 2.0))
        k4 = f(un + h * k3, tn + h)

        u[n+1] = un + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    return u, t

# Auxiliares
def RefSolution(q_0, t): # Dada pelo professor - pêndulo simples

    # Auxiliary variable  
    k_0 = np.sin(0.5*q_0)  
 
    # Incomplete elliptic integral of the first kind 
    K = ellipk(k_0**2)
 
    # Jacobi elliptic functions: sn and cn  
    sn, cn, dn, ph = ellipj(K - t, k_0**2) 
 
    # Angular displacement  
    q = 2*np.arcsin(k_0*sn)
 
    # Angular velocity  
    p = -2*k_0*cn
    
    return q, p

def get_cartesian(q1, q2): # A ser usada nos experimetos de pêndulo duplo
    x1 = np.sin(q1)
    y1 = -np.cos(q1)
    
    x2 = x1 + np.sin(q2)
    y2 = y1 - np.cos(q2)
    
    return x1, y1, x2, y2

def J_pendulo(u, t): # Jacobiana a ser usada no método de Newton - pêndulo simples
    return np.array([
        [0.0, 1.0],
        [-np.cos(u[0]), 0.0]
    ])

# Pêndulo e pêndulo duplo
def f_pendulo(u, t):
    """
    Descreve u'(t) = f(u,t)

    Onde
    u[0] = q (pos. angular)
    u[1] = p (vel. angular)
    """
    dq_dt = u[1]
    dp_dt = -np.sin(u[0])

    return np.array([dq_dt, dp_dt])


def f_pendulo_duplo(u, t):
    """
    Sistema de 4 EDOs do pêndulo duplo.
    u[0] = q1, u[1] = q2, u[2] = p1, u[3] = p2
    """
    q1, q2, p1, p2 = u

    delta_q = q1 - q2
    sin_delta = np.sin(delta_q)
    cos_delta = np.cos(delta_q)
    den = 2.0 - cos_delta**2

    A1 = (p1 * p2 * sin_delta) / (1.0 + sin_delta**2)
    A2 = ((p1**2 + 2.0 * p2**2 - 2.0 * p1 * p2 * cos_delta) * sin_delta * cos_delta) / ((1.0 + sin_delta**2)**2)

    dq1_dt = (p1 - p2 * cos_delta) / den
    dq2_dt = (2.0 * p2 - p1 * cos_delta) / den
    dp1_dt = -A1 + A2 - 2.0 * np.sin(q1)
    dp2_dt = A1 - A2 - np.sin(q2)

    return np.array([dq1_dt, dq2_dt, dp1_dt, dp2_dt])


"""
2. Exploração do pêndulo simples

Resolução com os métodos implementados e geração de figuras (posição x tempo, análise de convergência, retrato de fase)
"""

q0 = np.pi / 4.0; p0 = 0.0; u0 = np.array([q0, p0]); t0 = 0; tf = 30; h = 0.05
u_exp, t_exp = explicit_euler(f_pendulo, u0, t0, tf, h)
u_imp, t_imp = implicit_euler(f_pendulo, J_pendulo, u0, t0, tf, h, max_iter = 1000)
u_rk4, t_rk4 = rk4(f_pendulo, u0, t0, tf, h)

# 1. Posição angular ao longo do tempo
# Tomando apenas q(t) - pos. angular
q_exp = u_exp[:, 0]
q_imp = u_imp[:, 0]
q_rk4 = u_rk4[:, 0]

# Plotando as curvas com estilos distintos para garantir a legibilidade
plt.plot(t_exp, q_exp, label='Euler Explícito', linestyle='--', color='red', alpha=0.8)
plt.plot(t_imp, q_imp, label='Euler Implícito', linestyle='-.', color='blue', alpha=0.8)
plt.plot(t_rk4, q_rk4, label='RK4', linestyle='-', color='black', linewidth=1.5)

# Formatação visual
plt.rcParams.update({'text.usetex': True, 'font.family': 'serif'})
plt.title('$q \\times t$', fontsize=14)
plt.xlabel('$t$ (s)', fontsize=12)
plt.ylabel('$q(t)$ (rad)', fontsize=12)

# Linha zero de referência
plt.axhline(0, color='gray', linewidth=0.8, linestyle=':')

plt.legend(loc='upper left', fontsize=11, framealpha=0.9)
plt.grid(True, linestyle=':', alpha=0.4)

plt.tight_layout()

plt.savefig('fig1_pendulo_simples.pdf', bbox_inches='tight')
plt.show()

# 2. Análise de convergência
h_values = np.array([0.2, 0.1, 0.05, 0.025, 0.0125])

erros_exp = []
erros_imp = []
erros_rk4 = []

for h in h_values:
    u_exp, t_num = explicit_euler(f_pendulo, u0, t0, tf, h)
    u_imp, _ = implicit_euler(f_pendulo, J_pendulo, u0, t0, tf, h)
    u_rk4, _ = rk4(f_pendulo, u0, t0, tf, h)

    q_exato, _ = RefSolution(q0, t_num)

    erro_max_exp = np.max(np.abs(u_exp[:, 0] - q_exato))
    erro_max_imp = np.max(np.abs(u_imp[:, 0] - q_exato))
    erro_max_rk4 = np.max(np.abs(u_rk4[:, 0] - q_exato))

    erros_exp.append(erro_max_exp)
    erros_imp.append(erro_max_imp)
    erros_rk4.append(erro_max_rk4)

plt.figure(figsize=(9, 6))

plt.loglog(h_values, erros_exp, marker='o', linestyle='-', color='red', label='Euler Explícito')
plt.loglog(h_values, erros_imp, marker='s', linestyle='-', color='blue', label='Euler Implícito')
plt.loglog(h_values, erros_rk4, marker='^', linestyle='-', color='black', label='RK4')

# Adicionando linhas de referência teóricas
ref_h = np.array([h_values[0], h_values[-1]])

ref_O1 = (erros_exp[-1] / h_values[-1]) * ref_h
plt.loglog(ref_h, ref_O1, linestyle='--', color='gray', alpha=0.7, label='Referência $\\mathcal{O}(h)$')

ref_O4 = (erros_rk4[-1] / (h_values[-1]**4)) * (ref_h**4)
plt.loglog(ref_h, ref_O4, linestyle=':', color='gray', alpha=0.9, label='Referência $\\mathcal{O}(h^4)$')

plt.title('Análise de Convergência Temporal', fontsize=14)
plt.xlabel('$h$', fontsize=12)
plt.ylabel('Erro', fontsize=12)
plt.grid(True, which="both", linestyle=':', alpha=0.4)
plt.legend(loc='lower right', fontsize=11)
plt.tight_layout()

plt.savefig('fig2_pendulo_simples.pdf', bbox_inches='tight')
plt.show()


# 3. Retrato de fase - aqui tf é 20s para melhorar a legibilidade
u_exp, t_num = explicit_euler(f_pendulo, u0, t0, 20.0, 0.05)
u_imp, _ = implicit_euler(f_pendulo, J_pendulo, u0, t0, 20.0, 0.05)
u_rk4, _ = rk4(f_pendulo, u0, t0, 20.0, 0.05)

t_dense = np.linspace(t0, 20.0, 1000)
q_exato_dense, p_exato_dense = RefSolution(q0, t_dense)

fig, axs = plt.subplots(1, 3, figsize=(15, 5))

# Euler explícito
axs[0].plot(q_exato_dense, p_exato_dense, color='lightgray', linewidth=3, label='Solução exata')
axs[0].plot(u_exp[:, 0], u_exp[:, 1], color='red', linestyle='-', linewidth=1.2, label='Euler Explícito')
axs[0].set_title('Euler Explícito', fontsize=12)
axs[0].set_ylabel('Velocidade Angular $p(t)$', fontsize=11)

# Euler implícito
axs[1].plot(q_exato_dense, p_exato_dense, color='lightgray', linewidth=3, label='Solução exata')
axs[1].plot(u_imp[:, 0], u_imp[:, 1], color='blue', linestyle='-', linewidth=1.2, label='Euler Implícito')
axs[1].set_title('Euler Implícito', fontsize=12)

# RK4
axs[2].plot(q_exato_dense, p_exato_dense, color='lightgray', linewidth=3, label='Solução exata')
axs[2].plot(u_rk4[:, 0], u_rk4[:, 1], color='black', linestyle='-', linewidth=1.2, label='RK4')
axs[2].set_title('Runge-Kutta 4', fontsize=12)


for ax in axs:
    ax.set_xlabel('Posição Angular $q(t)$', fontsize=11)
    ax.axhline(0, color='black', linewidth=0.5)
    ax.axvline(0, color='black', linewidth=0.5)
    ax.grid(True, linestyle=':', alpha=0.6)
    ax.legend(loc='upper right', fontsize=10)

plt.tight_layout()

plt.savefig('fig3_pendulo_simples.pdf', bbox_inches='tight')
plt.show()

"""
3. Exploração do pêndulo duplo

Experimentos e figuras de trajetória com uso do método RK4.
"""

# 1. Primeiro gráfico de trajetória
t0 = 0; tf = 50;

# Escolhendo ângulos no intervalo (0, pi) conforme o enunciado
q1_0 = np.pi / 2.0; q2_0 = np.pi / 2.0
p1_0 = 0.0; p2_0 = 0.0

u0_duplo = np.array([q1_0, q2_0, p1_0, p2_0])

h = 0.01   # Passo pequeno para suavidade

u_duplo, t_duplo = rk4(f_pendulo_duplo, u0_duplo, t0, tf, h)

q1_t = u_duplo[:, 0]
q2_t = u_duplo[:, 1]

_, _, x2_t, y2_t = get_cartesian(q1_t, q2_t)

plt.figure(figsize=(8, 8))
plt.plot(x2_t, y2_t, color='crimson', linewidth=0.8, alpha=0.6)

plt.title('Trajetória do Pêndulo Duplo', fontsize=14)
plt.xlabel('$x(t)$', fontsize=12)
plt.ylabel('$y(t)$', fontsize=12)

plt.gca().set_aspect('equal', adjustable='box')
plt.grid(True, linestyle=':', alpha=0.5)

plt.tight_layout()

plt.savefig('fig4_pendulo_duplo.pdf', bbox_inches='tight')
plt.show()

# 2.1. Trajetória iniciando perto do equilíbrio
u0_eq = np.array([0.2, 0.7, 0.0, 0.0])

u_eq, _ = rk4(f_pendulo_duplo, u0_eq, t0, tf, h)
_, _, x2_eq, y2_eq = get_cartesian(u_eq[:, 0], u_eq[:, 1])

# 2.2. Trajetória levemente perturbada - comparação com a primeira
u0_caos = np.array([np.pi/2, np.pi/2, 0.0, 0.0])
u0_pert = np.array([(np.pi/2) + 0.01, np.pi/2, 0.0, 0.0])

u_caos, _ = rk4(f_pendulo_duplo, u0_caos, t0, tf, h)
u_pert, _ = rk4(f_pendulo_duplo, u0_pert, t0, tf, h)

_, _, x2_caos, y2_caos = get_cartesian(u_caos[:, 0], u_caos[:, 1])
_, _, x2_pert, y2_pert = get_cartesian(u_pert[:, 0], u_pert[:, 1])

fig, axs = plt.subplots(1, 2, figsize=(14, 6))

axs[0].plot(x2_eq, y2_eq, color='teal', linewidth=1.0)
axs[0].set_title('Próximo ao Equilíbrio ($q_1 = 0.2,\\ q_2 = 0.7$)', fontsize=13)
axs[0].set_xlabel('$x(t)$', fontsize=12)
axs[0].set_ylabel('$y(t)$', fontsize=12)

axs[1].plot(x2_caos, y2_caos, color='red', linewidth=0.8, alpha=0.7, label='Trajetória Original')
axs[1].plot(x2_pert, y2_pert, color='blue', linewidth=0.8, alpha=0.7, label='Trajetória Perturbada (+0.01 rad)')
axs[1].set_title('Longe do Equilíbrio ($q_1 \\approx \\pi/2,\\ q_2 = \\pi/2$)', fontsize=13)
axs[1].set_xlabel('$x(t)$', fontsize=12)
axs[1].legend(loc='upper right', fontsize=10)


plt.savefig('fig5_pendulo_duplo.pdf', bbox_inches='tight')
plt.show()
