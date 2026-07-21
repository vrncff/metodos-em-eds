import numpy as np
import matplotlib.pyplot as plt

# Parâmetros fixos do problema
L = 15.0          # comprimento do dominio espacial
T = 12.0          # instante final
a = 1.0           # velocidade de adveccao

# Funções auxiliares
def cond_inicial(x):
    return np.exp(-20*(x - 2)**2) + np.exp(-(x - 5)**2)

def passo_maximo(Pe, h): # Enunciado: dt < min{ h^2/(2/Pe + h), h }
    return min(h**2 / (2/Pe + h), h)

# Função única para os métodos abordados
def solve(Pe, h, esquema, t_amostras, n_superf=0, seg=0.9):
    """
    Resolve u_t + u_x = (1/Pe) u_xx em [0,L]x[0,T] com contorno periodico.

    esquema:
    'centrado' para diferencas centradas no termo advectivo
    'upwind'   para diferencas regressivas (1a ordem) no termo advectivo

    Retorna os perfis nos instantes pedidos e, opcionalmente, a superficie (t,x).
    """
    x = np.arange(0, L, h)
    k = seg * passo_maximo(Pe, h)
    Nt = int(np.ceil(T / k))
    k = T / Nt                        # ajuste para cair exatamente em t=T

    nu = a * k / h                    # numero de Courant
    mu = k / (Pe * h**2)             # numero de difusao

    # instantes de amostragem
    alvos = [int(round(t / k)) for t in t_amostras]
    perfis = {}

    # subamostragem da superficie para o grafico
    guarda = []
    if n_superf:
        cada = max(1, Nt // n_superf)

    U = cond_inicial(x)
    if 0 in alvos:
        perfis[0] = U.copy()
    if n_superf:
        guarda.append((0.0, U.copy()))

    for n in range(1, Nt + 1):
        Ud = np.roll(U, -1)          # vizinho a direita  U_{i+1}
        Ue = np.roll(U,  1)          # vizinho a esquerda U_{i-1}

        difusao = mu * (Ud - 2*U + Ue)
        if esquema == 'centrado':
            adveccao = -0.5*nu * (Ud - Ue)
        else:                        # upwind (a>0 => diferenca para tras)
            adveccao = -nu * (U - Ue)

        U = U + adveccao + difusao

        if n in alvos:
            perfis[n] = U.copy()
        if n_superf and (n % cada == 0):
            guarda.append((n*k, U.copy()))

    lista = [perfis[al] for al in alvos]
    if n_superf:
        return x, lista, guarda, nu, mu
    return x, lista, nu, mu


# 1 - graficos 3d
casos_3d = [(0.23, r'$(I)\ \text{Pe} = 0.23$'),
            (1.0, r'$(II)\ \text{Pe} = 1$'),
            (50.0, r'$(III)\ \text{Pe} = 50$')]

fig1 = plt.figure(figsize=(16, 5))
for p, (Pe, titulo) in enumerate(casos_3d):
    x, _, superf, nu, mu = solve(Pe, h=0.05, esquema='centrado',
                                   t_amostras=[0], n_superf=80)
    tt = np.array([s[0] for s in superf])
    UU = np.array([s[1] for s in superf])
    Xg, Tg = np.meshgrid(x, tt)

    ax = fig1.add_subplot(1, 3, p+1, projection='3d')
    ax.plot_surface(Xg, Tg, UU, cmap='viridis', edgecolor='none',
                    rstride=1, cstride=2, antialiased=True)
    ax.set_title(titulo)
    ax.set_xlabel('x'); ax.set_ylabel('t'); ax.set_zlabel('u')
    ax.view_init(elev=22, azim=-60)

plt.tight_layout()
plt.savefig('solucoes_3d.png', dpi=200, bbox_inches='tight')
plt.close(fig1)


# 2(c) - perfis em 6 tempos igualmente espacados (Upwind)
tempos = [0, 1.4, 2.8, 4.2, 5.6, 7.0]

casos_perfis = [(0.23, r'$Pe = 0.23$'),
                (1.0, r'$Pe = 1$'),
                (10.0, r'$Pe = 10$'),
                (100.0, r'$Pe = 100$')]

fig2, eixos = plt.subplots(2, 2, figsize=(13, 8))
for ax, (Pe, titulo) in zip(eixos.ravel(), casos_perfis):
    x, perfis, nu, mu = solve(Pe, h=0.05, esquema='upwind', t_amostras=tempos)
    for t, p in zip(tempos, perfis):
        ax.plot(x, p, label=f't = {t:.1f}')
    ax.set_title(titulo)
    ax.set_xlabel('x'); ax.set_ylabel('u')
    ax.set_ylim(-0.05, 1.05)
    ax.legend(fontsize=8, ncol=2)
    ax.grid(True, ls='--', alpha=0.4)

plt.tight_layout()
plt.savefig('perfis_upwind.png', dpi=200, bbox_inches='tight')
plt.close(fig2)

# Melhor visualização para Pe pequeno
tempos = [0, .125, .25, .375, .5, .625]

casos_perfis = [(0.23, r'$Pe = 0.23$'),
                (1.0, r'$Pe = 1$')]

fig2, eixos = plt.subplots(1, 2, figsize=(13, 4))
for ax, (Pe, titulo) in zip(eixos.ravel(), casos_perfis):
    x, perfis, nu, mu = solve(Pe, h=0.05, esquema='upwind', t_amostras=tempos)
    for t, p in zip(tempos, perfis):
        ax.plot(x, p, label=f't = {t:.3f}')
    ax.set_title(titulo)
    ax.set_xlabel('x'); ax.set_ylabel('u')
    ax.set_ylim(-0.05, 1.05)
    ax.legend(fontsize=8, ncol=2)
    ax.grid(True, ls='--', alpha=0.4)

plt.tight_layout()
plt.savefig('perfis_upwind2.png', dpi=200, bbox_inches='tight')
plt.close(fig2)

# 2(a,b) - comparacao centrado x upwind, Pe alto
fig3, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))

# oscilacoes do metodo centrado para Pe nas dezenas
Pe_osc = 60.0
x, perfil_cen, _, _ = solve(Pe_osc, 0.05, 'centrado', [12.0])
x, perfil_upw, _, _ = solve(Pe_osc, 0.05, 'upwind', [12.0])
ax1.plot(x, cond_inicial(x), color='gray', ls=':', label='CI ($t=0$)')
ax1.plot(x, perfil_cen[0], color='tab:red', label='Centrado')
ax1.plot(x, perfil_upw[0], color='tab:blue', label='Upwind')
ax1.set_title(f'Perfis em $t=12$ para $Pe={Pe_osc:.0f}$')
ax1.set_xlabel('x'); ax1.set_ylabel('u')
ax1.legend(); ax1.grid(True, ls='--', alpha=0.4)

# crescimento de max|u| para Pe nas centenas
def historico_norma(Pe, h, esquema, seg=0.9):
    x = np.arange(0, L, h)
    k = seg*passo_maximo(Pe, h); Nt = int(np.ceil(T/k)); k = T/Nt
    nu = a*k/h; mu = k/(Pe*h**2)
    U = cond_inicial(x); ts = [0.0]; norm = [np.max(np.abs(U))]
    for n in range(1, Nt+1):
        Ud = np.roll(U, -1); Ue = np.roll(U, 1)
        dif = mu*(Ud-2*U+Ue)
        adv = -0.5*nu*(Ud-Ue) if esquema == 'centrado' else -nu*(U-Ue)
        U = U + adv + dif
        if n % max(1, Nt//200) == 0:
            ts.append(n*k); norm.append(np.max(np.abs(U)))
    return np.array(ts), np.array(norm)

for Pe, cor in [(50.0, 'tab:blue'), (500.0, 'tab:red')]:
    t_c, n_c = historico_norma(Pe, 0.05, 'centrado')
    t_u, n_u = historico_norma(Pe, 0.05, 'upwind')
    ax2.semilogy(t_c, n_c, color=cor, label=f'Centrado, $Pe={Pe:.0f}$')
    ax2.semilogy(t_u, n_u, color=cor, ls='--', label=f'Upwind, $Pe={Pe:.0f}$')
ax2.set_title(r'Comparativo de $\max |U^n_j|$ para $\text{Pe} \gg 1$ ')
ax2.set_xlabel('t'); ax2.set_ylabel(r'$\max |U^n_j|$')
ax2.legend(fontsize=8); ax2.grid(True, which='both', ls='--', alpha=0.4)

plt.tight_layout()
plt.savefig('comparacao_metodos.png', dpi=200, bbox_inches='tight')
plt.close(fig3)


# 3 - restricoes do passo de tempo em funcao de Pe (escala log)
h = 0.05
Pe_grade = np.logspace(-2, 4, 400)
R_parab = h**2 / (2/Pe_grade + h)      # condicao (von Neumann)
R_h = np.full_like(Pe_grade, h)      # condicao (CFL)

fig4 = plt.figure(figsize=(8, 6))
plt.loglog(Pe_grade, R_parab, color='tab:blue',
           label=r'$\frac{h^2}{2Pe^{-1}+h}$')
plt.loglog(Pe_grade, R_h, color='tab:red', ls='--',
           label=r'$h$')
plt.xlabel('Número de Péclet ($Pe$)')
plt.ylabel(r'Limite para $\Delta t$')
plt.legend()
#plt.grid(True, which='both', ls='--', alpha=0.5)
plt.savefig('restricoes_dt.png', dpi=200, bbox_inches='tight')
plt.close(fig4)
