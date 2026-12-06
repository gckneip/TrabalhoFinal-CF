# %% [markdown]
# # Notebook 00b — Critérios de pool com sensor melhor (σ = 0,10 m × 0,04 m) e auditoria (Net3)
#
# **Objetivo.** O notebook 00 constrói vários pools de candidatos (cada candidato vira um qubit):
#
# | pool | decisão | como é escolhido |
# |---|---|---|
# | adaptativo | D13/D20 | guloso que cobre cada par "duas vezes" (circularidade fraca: olha os nós já escolhidos) |
# | estático | D25 | ranking individual dos nós + prefixo com folga R |
# | coletivo | D27 | ranking por insubstituibilidade/Shapley dentro do estático + prefixo com folga R |
# | campeões | D28 | o melhor nó de cada par (na rede inteira, no estático ou no coletivo) |
#
# Este notebook compara esses pools nos dois cenários de sensor de D26: o principal ("bom", σ = 0,10 m) e o
# sensor de maior exatidão ("melhor", σ = 0,04 m). Um sensor mais preciso faz vazamentos menores virarem
# detectáveis (mais vazamentos, mais pares) e aumenta todas as notas `d` (elas crescem com 1/σ²).
#
# **Auditoria (D17).** Aqui também calculamos, com um solver exato (programação inteira), o menor número de
# sensores dentro de cada pool. Esse número é **gabarito**: ele não é usado para construir nenhum pool,
# só para julgar os pools depois de prontos. Por isso fica neste notebook, separado da construção.
#
# **Pré-requisito.** Rodar o notebook 00 nos dois cenários (`CENARIO_SENSOR = "bom"` e `"melhor"`), que
# gravam `saidas/base_net3.pkl` e `saidas_melhor/base_net3.pkl`.

# %% [markdown]
# ## 0. Configuração

# %%
import os, sys, pickle

import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from scipy.optimize import milp, LinearConstraint, Bounds

try:
    from IPython.display import display
except ImportError:          # execução fora do Jupyter
    display = print
    matplotlib.use("Agg")

EM_COLAB = "google.colab" in sys.modules
if EM_COLAB:
    from google.colab import drive
    drive.mount("/content/drive")
    PASTA_PROJETO = "/content/drive/MyDrive/trab_final_net3"   # <- ajuste se necessário
else:
    PASTA_PROJETO = os.path.abspath(os.path.join(os.getcwd(), "..")) if os.path.basename(os.getcwd()) == "notebooks" else os.getcwd()

# D26: cenários de sensor e a pasta de saída de cada um (mesma convenção do notebook 00)
PASTAS_CENARIO = {"bom": "saidas", "melhor": "saidas_melhor"}

BASES = {}
for cenario, pasta in PASTAS_CENARIO.items():
    with open(os.path.join(PASTA_PROJETO, pasta, "base_net3.pkl"), "rb") as f:
        BASES[cenario] = pickle.load(f)
    faltando = {"pool_estatico", "pool_coletivo", "campeoes"} - set(BASES[cenario])
    if faltando:
        raise KeyError(f"{pasta}/base_net3.pkl é antigo (faltam {faltando}): rode de novo o notebook 00 nesse cenário.")

# %% [markdown]
# ## 1. O que muda com o sensor melhor

# %%
linhas = []
for cenario, B in BASES.items():
    p = B["parametros"]
    linhas.append({"cenário": cenario, "σ (m)": p["SIGMA_SENSOR"], "vazamentos detectáveis": len(B["detectaveis"]),
                   "pares": B["d_total"].shape[1], "candidatos": len(B["candidatos"]),
                   "linha de base (guloso)": len(B["baseline_rede"])})
display(pd.DataFrame(linhas))

# %% [markdown]
# ## 2. Os pools nos dois cenários
#
# Para cada pool: tamanho (= qubits), se separa todos os pares, quantos nós são obrigatórios (sem eles
# algum par não se separa nem com o resto do pool; podem ser fixados fora do circuito, D28) e se cabe em
# `MAX_QUBITS` depois de tirar os obrigatórios.

# %%
TAU = BASES["bom"]["parametros"]["TAU"]

def pares_faltando(d, nos):
    return int((d.loc[list(nos)].values.sum(axis=0) < TAU - 1e-9).sum())

def obrigatorios(d, nos):
    X = d.loc[list(nos)].values
    total = X.sum(axis=0)
    return [n for n, linha in zip(nos, X) if np.any(total - linha < TAU - 1e-9)]

def pools_do_cenario(B):
    pools = {"adaptativo (D20)": list(B["pool"]), "estático (D25)": list(B["pool_estatico"]),
             "coletivo (D27)": list(B["pool_coletivo"])}
    for (escopo, empate), nos in B["campeoes"].items():
        pools[f"campeões em {escopo}, empate: {empate} (D28)"] = list(nos)
    return pools

POOLS = {cenario: pools_do_cenario(B) for cenario, B in BASES.items()}
linhas = []
for cenario, pools in POOLS.items():
    d, max_q = BASES[cenario]["d_total"], BASES[cenario]["parametros"]["MAX_QUBITS"]
    for nome, nos in pools.items():
        viavel = pares_faltando(d, nos) == 0
        obr = obrigatorios(d, nos) if viavel else []
        linhas.append({"cenário": cenario, "pool": nome, "nós": len(nos), "viável": viavel,
                       "obrigatórios": len(obr), "qubits": len(nos) - len(obr),
                       "cabe em MAX_QUBITS": viavel and len(nos) - len(obr) <= max_q})
TAB_POOLS = pd.DataFrame(linhas)
display(TAB_POOLS.pivot(index="pool", columns="cenário", values=["nós", "qubits", "viável"]))

# %% [markdown]
# ### Tabelas de construção do notebook 00, cenário "melhor"
#
# As mesmas tabelas que o notebook 00 mostra para σ = 0,10 m, agora com σ = 0,04 m.

# %%
for chave in ["tabela_pool_estatico", "tabela_pool_coletivo", "tabela_campeoes"]:
    print(chave)
    display(BASES["melhor"][chave])

# %% [markdown]
# ## 3. Auditoria: menor número de sensores dentro de cada pool (D17)
#
# Programação inteira: minimizar o número de sensores escolhidos dentro do pool, exigindo que todo par
# atinja o limiar τ. A linha "rede inteira" é o ótimo global (todos os candidatos). Um pool "perde
# qualidade" quando o seu mínimo fica acima do ótimo global.

# %%
def minimo_exato(d, nos):
    X = d.loc[list(nos)].values
    r = milp(c=np.ones(len(nos)), constraints=LinearConstraint(X.T, TAU, np.inf),
             integrality=np.ones(len(nos)), bounds=Bounds(0, 1))
    if not r.success:
        return None, []
    return int(round(r.fun)), sorted(np.array(nos)[r.x > 0.5].tolist())

linhas = []
for cenario, pools in POOLS.items():
    d = BASES[cenario]["d_total"]
    otimo, sol = minimo_exato(d, list(d.index))
    linhas.append({"cenário": cenario, "pool": "rede inteira (ótimo global)", "nós": len(d), "mínimo": otimo,
                   "uma solução": sol})
    for nome, nos in pools.items():
        m, s = minimo_exato(d, nos) if pares_faltando(d, nos) == 0 else (None, [])
        linhas.append({"cenário": cenario, "pool": nome, "nós": len(nos), "mínimo": m, "uma solução": s})
TAB_AUDITORIA = pd.DataFrame(linhas)
display(TAB_AUDITORIA)

# %% [markdown]
# ## 4. Onde ficam os melhores sensores no mapa (auditoria, D17)
#
# Um mapa por solução: em cada cenário, à esquerda a solução do guloso clássico (linha de base do
# notebook 00) e à direita uma solução ótima exata (seção 3). Os nós 217, 219 e 225 se comportam igual
# em todos os pares, então trocar um pelo outro dá uma solução equivalente. A solução ótima **não é única**: outras combinações com o mesmo número de
# sensores existem, e o solver devolve só uma. Esta figura é só para leitura; nada a usa para construir o
# problema.

# %%
def desenhar_solucao(ax, B, sensores, cor, titulo):
    """Mapa da rede com os sensores de uma solução destacados e numerados."""
    coord = B["coord"]
    for a, b, tipo in B["ligacoes"]:
        (x1, y1), (x2, y2) = coord[a], coord[b]
        ax.plot([x1, x2], [y1, y2], color="k" if tipo == "bomba" else "#bbb",
                lw=2.5 if tipo == "bomba" else 1, zorder=1)
    for n in ["River", "Lake", "1", "2", "3"]:
        ax.scatter(*coord[n], s=140, marker="s", c="navy", zorder=4)
        ax.annotate(("Tanque " + n) if n.isdigit() else n, coord[n], xytext=(6, -12),
                    textcoords="offset points", fontsize=9, weight="bold", color="navy")
    nos = [n for n in coord if n.isdigit() and n not in {"1", "2", "3"}]
    ax.scatter([coord[n][0] for n in nos], [coord[n][1] for n in nos], s=18, c="#ddd",
               edgecolors="#888", linewidths=0.4, zorder=2)
    P = np.array([coord[str(n)] for n in sensores], dtype=float)
    ax.scatter(P[:, 0], P[:, 1], s=180, c=cor, edgecolors="k", linewidths=0.8, zorder=5,
               label=f"{len(sensores)} sensores")
    escala = np.ptp(np.array([coord[n] for n in nos], dtype=float), axis=0).max()
    # Rótulos: para cada sensor, testa posições em volta dele e fica com a mais longe dos outros sensores e
    # dos rótulos já colocados (evita números sobrepostos nos grupos de sensores próximos).
    angulos = np.linspace(0, 2 * np.pi, 16, endpoint=False)
    colocados = []
    for k in np.argsort([np.sort(np.linalg.norm(P - q, axis=1))[1] if len(P) > 1 else 1 for q in P]):   # mais apertados primeiro
        x, y = P[k]
        melhor, melhor_folga = None, -1
        for raio in (0.035, 0.06, 0.09):
            for a in angulos:
                c = np.array([x, y]) + raio * escala * np.array([np.cos(a), np.sin(a)])
                obst = np.vstack([P] + ([np.array(colocados)] if colocados else []))
                folga = np.linalg.norm(obst - c, axis=1).min()
                if folga > melhor_folga + 1e-9:
                    melhor, melhor_folga = c, folga
            if melhor_folga > 0.03 * escala:
                break
        colocados.append(melhor)
        ax.annotate(str(sensores[k]), (x, y), xytext=tuple(melhor), textcoords="data", fontsize=10,
                    weight="bold", ha="center", va="center", zorder=6,
                    arrowprops=dict(arrowstyle="-", lw=0.6, color="#444", shrinkA=0, shrinkB=6))
    ax.legend(loc="lower left", fontsize=10)
    ax.set_aspect("equal"); ax.axis("off"); ax.set_title(titulo + "\nsensores: " + ", ".join(map(str, sensores)), fontsize=13)

fig, axs = plt.subplots(2, 2, figsize=(20, 20))
for linha_ax, (cenario, B) in zip(axs, BASES.items()):
    otimo = TAB_AUDITORIA[(TAB_AUDITORIA["cenário"] == cenario)
                          & (TAB_AUDITORIA["pool"] == "rede inteira (ótimo global)")].iloc[0]["uma solução"]
    sigma = B["parametros"]["SIGMA_SENSOR"]
    desenhar_solucao(linha_ax[0], B, sorted(B["baseline_rede"]), "tab:orange",
                     f"σ = {sigma} m — guloso clássico (notebook 00)")
    desenhar_solucao(linha_ax[1], B, sorted(otimo), "tab:blue",
                     f"σ = {sigma} m — uma solução ótima exata (auditoria)")
os.makedirs(os.path.join(PASTA_PROJETO, "saidas", "figuras"), exist_ok=True)
plt.savefig(os.path.join(PASTA_PROJETO, "saidas", "figuras", "40_melhores_nos.png"), dpi=90, bbox_inches="tight")
plt.show()

# %% [markdown]
# ## 5. Leitura
#
# (Preenchida após a execução; ver D28 em `DECISOES.md`.)

# %%
with open(os.path.join(PASTA_PROJETO, "saidas", "comparacao_pools_sensor.pkl"), "wb") as f:
    pickle.dump({"tabela_pools": TAB_POOLS, "auditoria": TAB_AUDITORIA, "pools": POOLS}, f)
print("Salvo em saidas/comparacao_pools_sensor.pkl")
