# %% [markdown]
# # Sensores de pressão na rede Net3 com QAOA: pipeline completa
#
# **Problema.** Escolher o **menor número de sensores de pressão** na rede EPANET Net3 (92 nós, 50 episódios
# de vazamento, 1 ano de dados horários) tal que todo vazamento detectável seja **detectado** e todo par de
# vazamentos seja **distinguível**. O problema é resolvido por otimização quântica (QUBO → Ising → QAOA),
# em simulação (Qiskit Aer).
#
# **Pipeline oficial (este notebook roda do começo ao fim, sem arquivos intermediários):**
#
# 1. **Dados.** Leitura, episódios de vazamento, remoção do ciclo diário, efeito de cada vazamento em cada
#    nó e matriz de sensibilidade.
# 2. **Algoritmo clássico.** Guloso de cobertura com busca local: a linha de base com que o QAOA é comparado.
# 3. **Pool de qubits sem circularidade.** Cada candidato a sensor vira um qubit, e o limite de simulação é
#    22 qubits. O pool é montado sem usar nenhuma solução do problema: ranking individual dos nós, ranking
#    pela contribuição ao grupo e poda por regressão até 22 nós.
# 4. **QUBO com k livre.** O número de sensores não é fixado: a função de custo é "nº de sensores + P ×
#    violação", com a violação aproximada por uma regressão quadrática.
# 5. **QAOA.** Mixer R_X (todos os números de sensores ao mesmo tempo), varredura do preço P, e cada
#    configuração medida é julgada pela violação **verdadeira**.
# 6. **Auditoria.** Só no fim, o mínimo exato (programação inteira) diz se o guloso, o pool e o QAOA
#    chegaram ao ótimo. Ele não entra em nenhuma etapa anterior (D17).
#
# **Decisões metodológicas.** Os códigos **Dxx** remetem ao arquivo `docs/DECISOES.md` do repositório
# (https://github.com/gckneip/TrabalhoFinal-CF), onde estão o contexto, as alternativas descartadas e a
# evidência de cada escolha.
#
# **Como rodar no Colab.** `Ambiente de execução → Executar tudo`. Os dados (CSV de 37 MB e `Net3.inp`) são
# baixados do GitHub e o Qiskit é instalado na primeira célula. Tempo estimado: etapas 1 a 4 em poucos
# minutos; o QAOA leva ≈ 22 min numa máquina de 12 núcleos e algumas horas no Colab gratuito. Para uma
# execução mais curta, use `MODO_RAPIDO = True` na célula de configuração (só P ∈ {2, 4, 8}, ≈ 60% do
# tempo; P = 1 e 16 não acharam a menor solução em nenhuma rodada registrada, D30/D31).

# %% [markdown]
# ## 0. Instalação, importações e configuração

# %%
import importlib.util, subprocess, sys

# Qiskit 2.x e o simulador Aer não vêm instalados no Colab.
if importlib.util.find_spec("qiskit_aer") is None:
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", "qiskit>=2,<3", "qiskit-aer"], check=True)

# %%
import os, time, pickle, urllib.request
from itertools import combinations

import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
try:
    from IPython.display import display
except ImportError:          # execução fora do Jupyter
    display = print
    matplotlib.use("Agg")

from qiskit import QuantumCircuit, transpile
from qiskit.circuit import ParameterVector
from qiskit_aer import AerSimulator
from scipy.optimize import minimize, milp, LinearConstraint, Bounds

pd.set_option("display.width", 200)
pd.set_option("display.max_colwidth", 200)
pd.set_option("display.max_columns", None)

# %% [markdown]
# Todos os parâmetros ficam na célula abaixo, cada um com a decisão que o justifica. Nenhum número
# "mágico" aparece depois no código.

# %%
# ---------------- Dados ----------------
URL_DADOS = "https://raw.githubusercontent.com/gckneip/TrabalhoFinal-CF/main/trabalho"
EM_COLAB = "google.colab" in sys.modules
_aqui = os.getcwd()
PASTA_TRABALHO = os.path.dirname(_aqui) if os.path.basename(_aqui) == "notebooks" else _aqui
CAMINHO_CSV = os.path.join(PASTA_TRABALHO, "datasets", "main_dataset.csv")
CAMINHO_INP = os.path.join(PASTA_TRABALHO, "net3_inp", "Net3.inp")
PASTA_SAIDA = os.path.join(PASTA_TRABALHO, "saidas", "pipeline")   # figuras e resultado final

# ---------------- Rede e sensor (D01–D09) ----------------
NOS_BOMBA = [10, 60, 61, 601]   # D04: pressão dominada por liga/desliga de bomba -> não recebem sensor
DIAS_AQUECIMENTO = 2            # D05: dias 0 e 1 = transiente inicial da simulação
JANELA_DIAS = 7                 # D06: referência = mesma hora, ±7 dias sem vazamento
MIN_HORAS_LIMPAS = 3            # D07: mínimo de horas com SÓ aquele vazamento ativo
SIGMA_SENSOR = 0.10             # D08/D26: precisão do sensor de pressão (m), cenário principal
SIGMAS_TESTE = [0.04, 0.05, 0.10, 0.20, 0.50]   # D08: sensibilidade da detectabilidade a σ
LIMIAR_DETECCAO = 3.0           # D09: sensor acusa se |ΔP| ≥ 3σ
TAU = LIMIAR_DETECCAO ** 2      # D09: par distinguível se Σ_i (A_ij − A_ik)² ≥ 9

# ---------------- Pool de qubits (D13, D17, D25, D27, D29) ----------------
MAX_QUBITS = 22                 # D13: limite de qubits da simulação de vetor de estado (12 GB de RAM)
QUANTIL_PARES_DIFICEIS = 0.25   # D25: "pares difíceis" = quartil inferior de D_jk com todos os candidatos
TOP_K_CAMPEAO = 3               # D25: nº de melhores separadores ("campeões") contados por par difícil
RS_POOL = [1.0, 1.1, 1.25, 1.5, 2.0, 2.5, 3.0]   # D25/D27: folgas R testadas para o tamanho do pool
N_ORDENS_DIAGNOSTICO = 150      # D27: ordens das linhas testadas no diagnóstico guloso (ele depende da ordem)
N_AMOSTRA_PODA = 30000          # D29: configurações aleatórias para a regressão da poda
K_FAIXA_PODA = (6, 20)          # D29: nº de sensores de cada configuração sorteada na poda
POTENCIA_PESO_F2 = 4            # D16/D29: peso (1 − V/V_max)^4 da regressão F2

# ---------------- QUBO com k livre (D16, D18-B, D22) ----------------
TAM_AMOSTRA = 3000              # D17: configurações aleatórias para ajustar a regressão F2
TAM_TESTE = 3000                # configurações novas, só para medir a qualidade da QUBO
K_FAIXA_B = (6, 20)             # D18-B: nº de sensores das configurações sorteadas (k livre)

# ---------------- QAOA (D21, D23, D30) ----------------
MODO_RAPIDO = False             # D31: True -> só P ∈ {2, 4, 8} (≈ 60% do tempo); False -> varredura completa
PRECOS = [2.0, 4.0, 8.0] if MODO_RAPIDO else [1.0, 2.0, 4.0, 8.0, 16.0]   # D23/D30: preços P varridos
P_MAX = 2                       # D23: nº máximo de camadas do QAOA
SHOTS = 2000                    # D23: medições por execução (P, p)
GRADE = 8                       # D23: grade GRADE × GRADE de (γ, β) para iniciar p = 1
MAXITER = 80                    # D23: iterações do COBYLA por camada
SEMENTE = 42

# ---------------- Figuras ----------------
DPI_FIGURAS = 200               # resolução das figuras gravadas (usadas no artigo)
FOLGA_K_FREQUENCIA = 1          # figura 08: frequência de cada nó nos shots viáveis com k ≤ (menor k viável) + 1

os.makedirs(PASTA_SAIDA, exist_ok=True)
for caminho, relativo in [(CAMINHO_CSV, "datasets/main_dataset.csv"), (CAMINHO_INP, "net3_inp/Net3.inp")]:
    if not os.path.exists(caminho):
        os.makedirs(os.path.dirname(caminho), exist_ok=True)
        print(f"Baixando {relativo} ...")
        urllib.request.urlretrieve(f"{URL_DADOS}/{relativo}", caminho)
print("Colab:", EM_COLAB, "| CSV:", CAMINHO_CSV, "| INP:", CAMINHO_INP)
print(f"σ = {SIGMA_SENSOR} m | τ = {TAU} | MAX_QUBITS = {MAX_QUBITS} | preços P = {PRECOS}")

def salvar_figura(nome):
    plt.savefig(os.path.join(PASTA_SAIDA, nome), dpi=DPI_FIGURAS, bbox_inches="tight")

# %% [markdown]
# ## 1. Dados
#
# ### 1.1 Leitura (D01)
#
# Cada linha do CSV diz: "na hora `tempo_seg`, o nó `node` estava com pressão `pressao`". As outras colunas
# descrevem o vazamento **daquele nó naquela hora** (`leak_demand`, `vazamento_ativo`, `severidade`). Quando o
# nó *j* vaza, só as linhas de *j* ficam `True`, mas a pressão dos outros nós também muda: é essa mudança que
# os sensores medem. O arquivo é convertido em duas tabelas de horas × nós: pressão `P` e vazamento ativo
# `ATIVO`.

# %%
dados = pd.read_csv(CAMINHO_CSV)
assert dados["node"].nunique() * dados["tempo_seg"].nunique() == len(dados), "esperado 1 linha por (hora, nó)"
P = dados.pivot(index="tempo_seg", columns="node", values="pressao")
ATIVO = dados.pivot(index="tempo_seg", columns="node", values="vazamento_ativo").astype(bool)
NOS = list(P.columns)
t = P.index.values
hora_do_dia = (t // 3600) % 24
dia = t // 86400
print(f"{len(dados)} linhas | {len(NOS)} nós | {len(t)} horas ({t.max() / 86400:.0f} dias)")
display(dados.head())

# %% [markdown]
# ### 1.2 Episódios de vazamento
#
# Um episódio começa quando `vazamento_ativo` passa de False para True num nó. Alguns episódios se sobrepõem
# no tempo; durante a sobreposição, a pressão reflete dois vazamentos ao mesmo tempo (tratado em 1.5).

# %%
inicio_ep = ATIVO & ~ATIVO.shift(fill_value=False)
id_ep = inicio_ep.cumsum()
linhas = []
for no in NOS:
    on = ATIVO[no].values
    for ep in np.unique(id_ep[no].values[on]):
        mask = on & (id_ep[no].values == ep)
        sub = dados[(dados.node == no) & dados.tempo_seg.isin(t[mask])]
        linhas.append({"no": no, "inicio_dia": t[mask].min() / 86400, "fim_dia": t[mask].max() / 86400,
                       "horas": int(mask.sum()), "severidade": sub["severidade"].iloc[0]})
episodios = pd.DataFrame(linhas).sort_values("inicio_dia").reset_index(drop=True)
VAZAMENTOS = episodios["no"].tolist()
SEVERIDADE = episodios.set_index("no")["severidade"]
n_simult = ATIVO[VAZAMENTOS].sum(axis=1).values
print(f"{len(episodios)} episódios em {episodios.no.nunique()} nós | severidade: {SEVERIDADE.value_counts().to_dict()}")
print("Horas com 0/1/2/3 vazamentos ativos:", {k: int((n_simult == k).sum()) for k in range(4)})

cores_sev = {"Pequeno": "tab:green", "Médio": "tab:orange", "Grande": "tab:red"}
fig, ax = plt.subplots(figsize=(13, 8))
for i, r in episodios.iterrows():
    ax.barh(i, r.fim_dia - r.inicio_dia + 1 / 24, left=r.inicio_dia, color=cores_sev[r.severidade])
for s, c in cores_sev.items():
    ax.barh([], [], color=c, label=s)
ax.set_yticks(range(len(episodios))); ax.set_yticklabels(episodios.no, fontsize=7)
ax.set_xlabel("dia do ano"); ax.set_ylabel("nó com vazamento"); ax.legend()
ax.set_title("Linha do tempo dos episódios de vazamento (cor = severidade)")
plt.tight_layout(); salvar_figura("01_linha_do_tempo.png"); plt.show()

# %% [markdown]
# ### 1.3 Mapa da rede (D02)
#
# O CSV não tem coordenadas; o arquivo oficial `Net3.inp` tem coordenadas, canos, bombas e tanques. Os nós do
# CSV são exatamente as junções do `.inp`. Os nós de bomba (vermelho) não recebem sensor (D04): a pressão
# deles é dominada pelo liga/desliga das bombas.

# %%
def ler_inp(caminho):
    """Lê as seções de um arquivo .inp do EPANET em {seção: [linhas divididas]}."""
    secoes, atual = {}, None
    with open(caminho) as f:
        for linha in f:
            linha = linha.split(";")[0].strip()
            if not linha:
                continue
            if linha.startswith("["):
                atual = linha.strip("[]"); secoes.setdefault(atual, [])
                continue
            secoes[atual].append(linha.split())
    return secoes

inp = ler_inp(CAMINHO_INP)
COORD = {r[0]: (float(r[1]), float(r[2])) for r in inp["COORDINATES"]}
LIGACOES = [(r[1], r[2], "cano") for r in inp["PIPES"]] + [(r[1], r[2], "bomba") for r in inp["PUMPS"]]
assert set(map(str, NOS)) == {r[0] for r in inp["JUNCTIONS"]}, "nós do CSV != junções do .inp"

def desenhar_rede(ax, cor_no, tamanho_no=30, destacar=None, titulo="", legenda=None, rotular=None,
                  cmap=None, vmin=None, vmax=None):
    """Canos em cinza, bombas em preto, tanques/reservatórios como quadrados; `destacar` = anéis ciano.

    `legenda`: lista de (rótulo, cor, tamanho) para os tipos de nó (tanques e bombas entram sozinhos).
    `rotular`: nós com número escrito (None = todos). `cmap`: `cor_no` numérico pintado por esse mapa de cores.
    Devolve o scatter dos nós (para uma barra de cores)."""
    for a, b, tipo in LIGACOES:
        (x1, y1), (x2, y2) = COORD[a], COORD[b]
        ax.plot([x1, x2], [y1, y2], color="k" if tipo == "bomba" else "#aaa", lw=2.5 if tipo == "bomba" else 1, zorder=1)
    for n in ["River", "Lake", "1", "2", "3"]:
        x, y = COORD[n]
        ax.scatter(x, y, s=140, marker="s", c="navy", zorder=2)        # abaixo dos nós (o nó 50 fica junto ao Tanque 2)
        ax.annotate(("Tanque " + n) if n.isdigit() else n, (x, y), xytext=(-8, 9), textcoords="offset points",
                    ha="right", fontsize=9, weight="bold", color="navy")
    xs, ys = np.array([COORD[str(n)][0] for n in NOS]), np.array([COORD[str(n)][1] for n in NOS])
    tam = np.broadcast_to(np.asarray(tamanho_no, dtype=float), (len(NOS),))
    if cmap is None:
        pontos = ax.scatter(xs, ys, c=cor_no, s=tam, edgecolors="k", linewidths=0.4, zorder=3)
    else:                                                             # NaN = nó sem valor, em cinza
        valor = np.asarray(cor_no, dtype=float)
        vazio = np.isnan(valor)
        ax.scatter(xs[vazio], ys[vazio], c="#ccc", s=tam[vazio], edgecolors="k", linewidths=0.4, zorder=3)
        pontos = ax.scatter(xs[~vazio], ys[~vazio], c=valor[~vazio], s=tam[~vazio], edgecolors="k", linewidths=0.4,
                            zorder=3, cmap=cmap, vmin=vmin, vmax=vmax)
    if destacar is not None:
        ax.scatter([COORD[str(n)][0] for n in destacar], [COORD[str(n)][1] for n in destacar],
                   s=260, facecolors="none", edgecolors="cyan", linewidths=2.5, zorder=5)
    rotulados = [i for i, n in enumerate(NOS) if rotular is None or n in rotular]
    perto = 0.03 * (xs.max() - xs.min())
    for i in rotulados:
        # rótulo à esquerda quando há outro nó rotulado logo à direita (evita números sobrepostos)
        vizinho_dir = any(0 < xs[j] - xs[i] < perto and abs(ys[j] - ys[i]) < perto for j in rotulados)
        ax.annotate(str(NOS[i]), (xs[i], ys[i]), xytext=(-4, 4) if vizinho_dir else (4, 4), textcoords="offset points",
                    ha="right" if vizinho_dir else "left",
                    fontsize=6 if rotular is None else 9, weight="normal" if rotular is None else "bold", zorder=6)
    if legenda is not None:
        for rotulo, cor, tam in legenda:
            ax.scatter([], [], c=cor, s=tam, edgecolors="k", linewidths=0.4, label=rotulo)
        ax.scatter([], [], s=90, marker="s", c="navy", label="tanque / reservatório")
        ax.plot([], [], color="k", lw=2.5, label="bomba")
        ax.legend(loc="lower left", fontsize=9, framealpha=0.9)
    ax.set_aspect("equal"); ax.axis("off"); ax.set_title(titulo)
    return pontos

fig, ax = plt.subplots(figsize=(10, 10))
desenhar_rede(ax, ["tab:red" if n in NOS_BOMBA else ("tab:orange" if n in VAZAMENTOS else "tab:green") for n in NOS],
              titulo="Rede-exemplo 3 do EPANET (92 nós)",
              legenda=[("nó com episódio de vazamento", "tab:orange", 30), ("nó sem vazamento", "tab:green", 30),
                       ("nó de bomba (sem sensor, D04)", "tab:red", 30)])
salvar_figura("02_mapa.png"); plt.show()

# %% [markdown]
# ### 1.4 O ciclo diário e a referência de "pressão normal" (D05, D06)
#
# A pressão de cada nó sobe e desce todo dia (consumo de dia × noite, tanques enchendo e esvaziando), e esse
# ciclo é muito maior que o efeito da maioria dos vazamentos. Comparar com a média anual faria uma hora de
# pico parecer vazamento. Mas o ciclo **se repete quase exatamente** de um dia para o outro (os dados são uma
# simulação sem ruído), então cada hora é comparada com **a mesma hora em dias vizinhos sem vazamento**:
# mediana da pressão na mesma hora, até ±7 dias, excluindo o próprio dia e os dias de aquecimento.
# O **resíduo** = medida − referência isola o efeito dos vazamentos.

# %%
normal = (n_simult == 0) & (dia >= DIAS_AQUECIMENTO)
Pv = P.values
dif_dias = []
for d0 in range(DIAS_AQUECIMENTO, int(dia.max())):
    a, b = (dia == d0) & normal, (dia == d0 + 1) & normal
    if a.sum() == 24 and b.sum() == 24:
        dif_dias.append(np.abs(Pv[a] - Pv[b]))
amplitude = pd.DataFrame(Pv[normal]).groupby(hora_do_dia[normal]).mean().agg(lambda c: c.max() - c.min())
print(f"Amplitude do ciclo diário (mediana entre nós): {amplitude.median():.2f} m | "
      f"diferença entre dois dias seguidos sem vazamento: mediana {np.median(dif_dias):.5f} m")

REF = np.empty_like(Pv)
for d0 in np.unique(dia):
    for h in range(24):
        linhas_t = np.where((dia == d0) & (hora_do_dia == h))[0]
        if len(linhas_t):
            vizinhos = normal & (hora_do_dia == h) & (np.abs(dia - d0) <= JANELA_DIAS) & (dia != d0)
            REF[linhas_t] = np.median(Pv[vizinhos], axis=0)
RESIDUO = Pv - REF

no_ex, janela = 166, (dia < 9)
col, x = NOS.index(no_ex), t[janela] / 86400
on = ATIVO[no_ex].values[janela]
fig, ax = plt.subplots(2, 1, figsize=(13, 6), sharex=True)
ax[0].plot(x, Pv[janela, col], color="k", label=f"pressão medida no nó {no_ex}")
ax[0].plot(x, REF[janela, col], "--", color="tab:blue", label="referência (mesma hora, dias vizinhos)")
ax[0].fill_between(x, Pv[janela, col].min(), Pv[janela, col].max(), where=on, color="red", alpha=0.15,
                   label=f"vazamento no nó {no_ex}")
ax[0].set_ylabel("pressão (m)"); ax[0].legend(loc="lower left", fontsize=8)
ax[0].set_title("Pressão bruta: o ciclo diário esconde o vazamento")
ax[1].plot(x, RESIDUO[janela, col], color="tab:purple"); ax[1].axhline(0, color="gray", lw=0.8)
ax[1].fill_between(x, RESIDUO[janela, col].min(), RESIDUO[janela, col].max(), where=on, color="red", alpha=0.15)
ax[1].set_ylabel("medida − referência (m)"); ax[1].set_xlabel("dia do ano")
ax[1].set_title("Resíduo: o ciclo some e o vazamento aparece como um degrau")
plt.tight_layout(); salvar_figura("03_ciclo_diario.png"); plt.show()

# %% [markdown]
# ### 1.5 Efeito de cada vazamento em cada nó, ΔP (D07)
#
# ΔP_ij = **mediana** do resíduo do nó *i* nas horas em que **só** o vazamento *j* está ativo. A mediana
# ignora os picos de liga/desliga das bombas; as horas "limpas" evitam atribuir a *j* o efeito de um
# vazamento simultâneo. Com menos de `MIN_HORAS_LIMPAS` horas limpas, usam-se todas as horas do episódio.
#
# **Verificação.** Se os efeitos se somam, resíduo(t) ≈ Σ_j a_j·[j ativo em t]; resolvendo por mínimos
# quadrados (sem descartar horas sobrepostas) e comparando com ΔP, os dois métodos devem concordar.

# %%
DP, CONTAMINADO = {}, []
for j in VAZAMENTOS:
    on = ATIVO[j].values
    limpas = on & (n_simult == 1)
    if limpas.sum() >= MIN_HORAS_LIMPAS:
        DP[j] = np.median(RESIDUO[limpas], axis=0)
    else:
        DP[j] = np.median(RESIDUO[on], axis=0); CONTAMINADO.append(j)
DP = pd.DataFrame(DP, index=NOS)          # linhas = nó sensor i, colunas = vazamento j (metros)

com_vaz = n_simult > 0
coef, *_ = np.linalg.lstsq(ATIVO[VAZAMENTOS].values[com_vaz].astype(float), RESIDUO[com_vaz], rcond=None)
corr = pd.Series({j: np.corrcoef(DP[j], coef[c])[0, 1] for c, j in enumerate(VAZAMENTOS)})
print("Vazamentos sem horas limpas suficientes:", CONTAMINADO)
print(f"Concordância com o método da superposição: correlação mediana {corr.median():.3f}, mínima {corr.min():.3f}")

# %% [markdown]
# ### 1.6 Sensibilidade A = ΔP/σ e detectabilidade (D08, D09, D10)
#
# Os dados não têm ruído, então o desvio-padrão "natural" de cada nó não representa um sensor. Adotamos uma
# precisão de sensor uniforme σ = 0,10 m e **A_ij = ΔP_ij / σ**: A_ij = 5 significa "o vazamento j desloca a
# pressão do nó i em 5 vezes a precisão do sensor". Um sensor **acusa** o vazamento j se |A_ij| ≥ 3; um
# vazamento é **detectável** se algum candidato o acusa. Os indetectáveis não podem ser localizados por
# nenhuma escolha de sensores: são uma limitação física e saem da otimização (D10). Como σ é uma suposição,
# a tabela mostra a detectabilidade para outros valores.

# %%
A = DP / SIGMA_SENSOR
CANDIDATOS = [n for n in NOS if n not in NOS_BOMBA]                     # D03, D04
for s in SIGMAS_TESTE:
    det = [j for j in VAZAMENTOS if (DP.loc[CANDIDATOS, j].abs() / s).max() >= LIMIAR_DETECCAO]
    print(f"σ = {s:.2f} m: {len(det):2d}/{len(VAZAMENTOS)} detectáveis "
          f"{SEVERIDADE[det].value_counts().reindex(['Grande', 'Médio', 'Pequeno']).fillna(0).astype(int).to_dict()}")
DETECTAVEIS = [j for j in VAZAMENTOS if A.loc[CANDIDATOS, j].abs().max() >= LIMIAR_DETECCAO]
INDETECTAVEIS = [j for j in VAZAMENTOS if j not in DETECTAVEIS]
print(f"\nσ = {SIGMA_SENSOR} m: {len(DETECTAVEIS)} detectáveis | {len(CANDIDATOS)} candidatos a sensor | "
      f"indetectáveis: {dict(SEVERIDADE[INDETECTAVEIS])}")

fig, ax = plt.subplots(figsize=(14, 6))
im = ax.imshow(np.clip(A.loc[CANDIDATOS].abs().values, 0, 30), aspect="auto", cmap="magma_r")
ax.set_xticks(range(len(VAZAMENTOS))); ax.set_xticklabels(VAZAMENTOS, rotation=90, fontsize=6)
ax.set_yticks(range(len(CANDIDATOS))); ax.set_yticklabels(CANDIDATOS, fontsize=4)
ax.set_xlabel("vazamento j"); ax.set_ylabel("nó sensor i"); ax.set_title("Matriz de sensibilidade |A|")
plt.colorbar(im, label="|A_ij| (em σ; saturado em 30)")
plt.tight_layout(); salvar_figura("04_matriz_A.png"); plt.show()

# %% [markdown]
# ## 2. O problema: o mínimo de sensores que detecta e distingue todos os vazamentos (D20)
#
# Com um conjunto S de sensores, o vazamento j produz a "impressão digital" (A_ij, i ∈ S). A distância entre
# dois vazamentos é
#
# $$d_{i,jk} = (A_{ij} - A_{ik})^2, \qquad D_{jk}(S) = \sum_{i \in S} d_{i,jk},$$
#
# e o par é **distinguível** se D_jk ≥ τ = 9 (as impressões diferem por pelo menos 3σ). Um cenário fictício
# **"nulo"** (sem vazamento, impressão zero) transforma a detecção num caso particular: distinguir j do nulo
# é detectá-lo. Com x_i = 1 se o nó i recebe sensor:
#
# $$\min_x \sum_i x_i \quad \text{sujeito a} \quad \sum_i d_{i,jk}\, x_i \ge \tau \;\; \text{para todo par } (j,k).$$
#
# É um problema de cobertura NP-difícil. A **violação** mede o quanto uma configuração está longe de ser
# aceitável, e é a régua usada para julgar qualquer resposta, clássica ou quântica:
#
# $$V(x) = \sum_{(j,k)} \max\big(0,\; \tau - D_{jk}(x)\big), \qquad V(x) = 0 \iff x \text{ é viável}.$$

# %%
def matriz_d(A_sub, cenarios):
    """d[i, (j,k)] = (A_ij − A_ik)²; o cenário "nulo" tem impressão digital zero."""
    X = A_sub.copy()
    X["nulo"] = 0.0
    pares = list(combinations(cenarios, 2))
    M = np.stack([(X[a].values - X[b].values) ** 2 for a, b in pares], axis=1)
    return pd.DataFrame(M, index=A_sub.index, columns=pd.MultiIndex.from_tuples(pares))

def violacao(d, sensores):
    D = d.loc[list(sensores)].values.sum(axis=0) if len(sensores) else np.zeros(d.shape[1])
    return float(np.maximum(0.0, TAU - D).sum())

def pares_faltando(d, sensores, meta=TAU):
    """Pares com D_jk abaixo de `meta` (τ por padrão)."""
    D = d.loc[list(sensores)].values.sum(axis=0) if len(sensores) else np.zeros(d.shape[1])
    return int((D < meta - 1e-9).sum())

CENARIOS = DETECTAVEIS + ["nulo"]
d_total = matriz_d(A.loc[CANDIDATOS, DETECTAVEIS], CENARIOS)
print(f"{len(CENARIOS)} cenários ({len(DETECTAVEIS)} vazamentos + nulo) -> {d_total.shape[1]} pares")
print(f"Com todos os {len(CANDIDATOS)} candidatos: {(d_total.sum(axis=0) >= TAU).mean():.0%} dos pares distinguíveis "
      f"(o problema é viável). Pares que um sensor sozinho separa: {(d_total.max(axis=0) >= TAU).mean():.0%}")

# %% [markdown]
# ## 3. Algoritmo clássico: guloso de cobertura + busca local (D14, D19)
#
# A função F(S) = Σ_pares min(D_jk(S), τ) ("quanto de cada par já está coberto, até τ") é monótona e
# submodular: o guloso (acrescentar o sensor que mais aumenta F até cobrir todos os pares) tem garantia de
# aproximação logarítmica. Uma busca local depois remove sensores redundantes e tenta trocar dois por um.
#
# É uma heurística barata, sem garantia de ótimo, e serve **só para comparação** com o QAOA: nada desta
# seção entra na construção do problema quântico (D17).

# %%
def guloso_cobertura(d, meta=TAU, limite=None):
    """Acrescenta sensores maximizando Σ min(D, meta) até cobrir todos os pares (ou atingir `limite`)."""
    M, nomes = d.values, list(d.index)
    escolhidos, D, trajetoria = [], np.zeros(M.shape[1]), []
    while (D < meta - 1e-9).any() and (limite is None or len(escolhidos) < limite):
        ganho = np.minimum(D + M, meta).sum(axis=1)
        ganho[[nomes.index(n) for n in escolhidos]] = -1
        i = int(np.argmax(ganho))
        if ganho[i] <= np.minimum(D, meta).sum() + 1e-9:
            break                                           # nenhum sensor ajuda mais
        escolhidos.append(nomes[i]); D += M[i]
        trajetoria.append({"k": len(escolhidos), "sensor": nomes[i], "pares_faltando": int((D < TAU - 1e-9).sum())})
    return escolhidos, pd.DataFrame(trajetoria)

def enxugar(d, sensores):
    """Busca local: remove sensores redundantes; depois tenta trocar 2 sensores por 1."""
    atual, melhorou = list(sensores), True
    while melhorou:
        melhorou = False
        for s in list(atual):
            teste = [x for x in atual if x != s]
            if pares_faltando(d, teste) == 0:
                atual, melhorou = teste, True
                break
        if melhorou:
            continue
        for a, b in combinations(list(atual), 2):
            base = [x for x in atual if x not in (a, b)]
            for n in d.index:
                if n not in atual and pares_faltando(d, base + [n]) == 0:
                    atual, melhorou = base + [n], True
                    break
            if melhorou:
                break
    return atual

t0 = time.time()
sel_guloso, traj_guloso = guloso_cobertura(d_total)
SOLUCAO_CLASSICA = sorted(enxugar(d_total, sel_guloso))
K_CLASSICO = len(SOLUCAO_CLASSICA)
T_GULOSO = time.time() - t0
print(f"Guloso: {len(sel_guloso)} sensores -> após a busca local: {K_CLASSICO} sensores ({T_GULOSO:.1f} s)")
print("Solução clássica:", SOLUCAO_CLASSICA, "| viável:", pares_faltando(d_total, SOLUCAO_CLASSICA) == 0)

fig, ax = plt.subplots(figsize=(8, 4))
ax.plot(traj_guloso.k, traj_guloso.pares_faltando, marker="o")
ax.set_xlabel("nº de sensores (ordem gulosa)"); ax.set_ylabel(f"pares indistinguíveis (de {d_total.shape[1]})")
ax.set_title("Guloso clássico: pares que faltam × nº de sensores"); ax.grid(alpha=0.3)
plt.tight_layout(); salvar_figura("05_guloso.png"); plt.show()

# %% [markdown]
# ## 4. Pool de qubits sem circularidade (D13, D17, D25, D27, D29)
#
# Cada candidato a sensor é um qubit, e a simulação de vetor de estado comporta `MAX_QUBITS` = 22
# (2²² amplitudes). É preciso escolher 22 dos 88 candidatos **sem usar nenhuma solução do problema** (D17):
# se o pool fosse montado a partir da resposta, o QAOA só a redescobriria. Três passos, nenhum deles monta
# uma solução:
#
# 1. **Ranking individual (D25).** Uma nota fixa por nó, calculada uma única vez.
# 2. **Ranking pela contribuição ao grupo (D27).** Reordena o pool do passo 1 pela parte de cada par que só
#    aquele nó segura.
# 3. **Poda por regressão (D29).** Corta os nós redundantes até sobrarem 22.
#
# **Sobre a folga R.** Nos passos 1 e 2, o tamanho do pool é o menor prefixo do ranking que cobre todos os
# pares com folga R·τ, e R é o menor valor da grade cujo pool ainda contém uma solução tão boa quanto a do
# guloso clássico. Isso **não é circularidade**: a nota de cada nó mede o mérito **individual**, e bons nós
# individuais não são necessariamente bons coletivamente. Nós medianos sozinhos, mas complementares ao
# grupo, ficam no fim da lista, e a folga é o que permite alcançá-los. A regra usa só o **tamanho** da
# solução clássica como referência de qualidade, nunca os nós dela.
#
# **Diagnóstico.** A qualidade de cada pool é medida pelo guloso + busca local rodando só dentro dele. Esse
# guloso desempata pelo primeiro nó da tabela, então o mesmo pool pode dar 13 ou 14 sensores conforme a ordem
# das linhas: por isso ele roda em `N_ORDENS_DIAGNOSTICO` ordens aleatórias.

# %%
def diagnostico_ordens(d, nos, n_ordens, semente):
    """Guloso + busca local em várias ordens das linhas: (menor nº de sensores, fração das ordens que o atinge)."""
    rng = np.random.default_rng(semente)
    tamanhos = np.array([len(enxugar(dp, guloso_cobertura(dp)[0]))
                         for dp in (d.loc[list(rng.permutation(nos))] for _ in range(n_ordens))])
    return int(tamanhos.min()), float((tamanhos == tamanhos.min()).mean())

def tamanho_natural(d, ranking, R):
    """Menor prefixo do ranking que cobre todos os pares com folga R·τ."""
    for n in range(1, len(ranking) + 1):
        if pares_faltando(d, ranking[:n], R * TAU) == 0:
            return n
    return None

# %% [markdown]
# ### 4.1 Ranking individual e pool estático (D25)
#
# Nota de cada nó, calculada uma vez sobre os 88 candidatos, sem olhar o que já foi escolhido:
# **(a)** quanto o nó contribui somado sobre todos os pares e **(b)** quantas vezes ele está entre os
# `TOP_K_CAMPEAO` melhores separadores dos pares mais difíceis (quartil inferior de D_jk). As duas notas são
# normalizadas e somadas. Os parâmetros foram fixados antes de rodar.

# %%
def ranking_individual(d):
    """Tabela das notas de cada nó, do melhor para o pior: (a) soma, (b) campeão e a nota final normalizada."""
    D_todos = d.sum(axis=0)
    dificeis = D_todos.index[D_todos <= D_todos.quantile(QUANTIL_PARES_DIFICEIS)]
    soma = d.sum(axis=1)
    campeao = pd.Series(0, index=d.index)
    for par in dificeis:
        campeao[d[par].nlargest(TOP_K_CAMPEAO).index] += 1
    norm = lambda s: (s - s.min()) / (s.max() - s.min() + 1e-12)
    notas = pd.DataFrame({"soma (a)": soma, "campeão (b)": campeao, "nota": norm(soma) + norm(campeao)})
    return notas.sort_values("nota", ascending=False), len(dificeis)

NOTAS_INDIVIDUAIS, N_DIFICEIS = ranking_individual(d_total)
RANKING_INDIVIDUAL = NOTAS_INDIVIDUAIS.index.tolist()
print(f"Pares difíceis (quartil inferior): {N_DIFICEIS} de {d_total.shape[1]}")
print("Top 10 pela nota (a), contribuição somada sobre os pares:")
display(NOTAS_INDIVIDUAIS.sort_values("soma (a)", ascending=False).head(10).round(3))
print(f"Top 10 pela nota (b), vezes entre os {TOP_K_CAMPEAO} melhores separadores de um par difícil:")
display(NOTAS_INDIVIDUAIS.sort_values("campeão (b)", ascending=False, kind="stable").head(10).round(3))
linhas = []
for R in RS_POOL:
    n = tamanho_natural(d_total, RANKING_INDIVIDUAL, R)
    d_pref = d_total.loc[RANKING_INDIVIDUAL[:n]]
    linhas.append({"R": R, "tamanho": n, "sensores dentro do pool": len(enxugar(d_pref, guloso_cobertura(d_pref)[0]))})
TAB_ESTATICO = pd.DataFrame(linhas)
display(TAB_ESTATICO)
R_ESTATICO = TAB_ESTATICO[TAB_ESTATICO["sensores dentro do pool"] <= K_CLASSICO].R.min()
POOL_ESTATICO = RANKING_INDIVIDUAL[:tamanho_natural(d_total, RANKING_INDIVIDUAL, R_ESTATICO)]
print(f"Pool estático: R = {R_ESTATICO} -> {len(POOL_ESTATICO)} nós (ainda acima de {MAX_QUBITS})")
print("Pool estático = prefixo do ranking individual:")
display(NOTAS_INDIVIDUAIS.loc[POOL_ESTATICO].round(3))

# %% [markdown]
# ### 4.2 Ranking pela contribuição ao grupo e pool coletivo (D27)
#
# Dentro do pool estático, cada nó recebe a nota de **insubstituibilidade**: para cada par, a fatia da
# separação (até τ) que aquele nó segura dentre todos os nós do pool, somada sobre os pares. Um nó que repete
# o trabalho de outros tem nota baixa; um nó que fecha um buraco tem nota alta. A nota é determinística, sem
# parâmetros, e de todos os nós de uma vez (não depende de uma escolha anterior, ao contrário do guloso).
# O pool coletivo é o prefixo desse ranking, com o tamanho pela mesma regra de folga, agora exigindo que o
# diagnóstico atinja o tamanho da solução clássica em **todas** as ordens testadas. (D27 também testou o
# valor de Shapley, que não passou nessa exigência.)

# %%
d_estatico = d_total.loc[POOL_ESTATICO]
C = np.minimum(d_estatico.values, TAU)
INSUBST = pd.Series((C / C.sum(axis=0, keepdims=True)).sum(axis=1), index=POOL_ESTATICO)
RANKING_COLETIVO = INSUBST.sort_values(ascending=False, kind="stable").index.tolist()

linhas, POOL_COLETIVO = [], None
for R in RS_POOL:
    n = tamanho_natural(d_estatico, RANKING_COLETIVO, R)
    if n is None:
        break                                   # nem o pool estático inteiro atinge essa folga
    menor, frac = diagnostico_ordens(d_total, RANKING_COLETIVO[:n], N_ORDENS_DIAGNOSTICO, SEMENTE)
    linhas.append({"R": R, "tamanho": n, "sensores (melhor ordem)": menor, "fração das ordens": round(frac, 2)})
    if menor <= K_CLASSICO and frac == 1.0:
        POOL_COLETIVO = RANKING_COLETIVO[:n]
        break                                   # menor R que passa: os maiores só aumentam o pool
display(pd.DataFrame(linhas))
if POOL_COLETIVO is None:
    POOL_COLETIVO = POOL_ESTATICO
print(f"Pool coletivo: {len(POOL_COLETIVO)} nós; saíram do estático: {sorted(set(POOL_ESTATICO) - set(POOL_COLETIVO))}")
display(INSUBST.loc[RANKING_COLETIVO].round(3).to_frame("insubstituibilidade").T)

# %% [markdown]
# ### 4.3 Poda por regressão: do pool coletivo para `MAX_QUBITS` nós (D29)
#
# Nenhuma lista fixa de "melhores nós" fica viável com 22 nós, então o pool coletivo é **podado**. A ideia é
# aproximar a violação por uma fórmula quadrática (a mesma regressão F2 usada na QUBO, seção 5):
#
# $$\hat V(x) = c + \sum_i a_i x_i + \sum_{i<j} b_{ij}\, x_i x_j .$$
#
# - a_i: quanto a violação cai quando o nó i recebe sensor (mais negativo = mais útil).
# - b_ij > 0: i e j juntos ajudam **menos** que a soma dos dois separados, porque fazem o mesmo trabalho.
#
# A nota de cada nó é o seu efeito numa configuração típica, em que cada outro nó tem chance p de estar
# ligado (p = fração média de sensores ligados na amostra): **g_i = a_i + p·Σ_j b_ij**. Nó com g muito
# negativo é útil e insubstituível; g perto de zero ou positivo é útil, mas os outros já fazem o trabalho dele.
#
# **Passos.**
# 1. Separar os nós **obrigatórios**: sem eles, algum par não se separa nem com todo o resto do pool. Nunca
#    são cortados e ficam fora da regressão.
# 2. Sortear `N_AMOSTRA_PODA` configurações aleatórias dos nós livres (k sorteado em `K_FAIXA_PODA`) e
#    calcular a V verdadeira de cada uma.
# 3. Ajustar a regressão por mínimos quadrados com peso (1 − V/V_max)⁴, que concentra a precisão nas
#    configurações boas.
# 4. Cortar os `len(pool) − MAX_QUBITS` nós livres de **maior** g. O tamanho do corte vem só do limite de
#    qubits.
#
# A amostra é aleatória, a regressão é ajustada uma vez e nenhuma solução é montada.

# %%
def obrigatorios(d, nos):
    """Nós sem os quais algum par não se separa nem com todo o resto de `nos`."""
    X = d.loc[list(nos)].values
    total = X.sum(axis=0)
    return [n for n, linha in zip(nos, X) if np.any(total - linha < TAU - 1e-9)]

def nota_marginal_F2(d, nos, semente):
    """Ajusta a F2 em configurações aleatórias de `nos` e devolve g_i = a_i + p·Σ_j b_ij."""
    rng = np.random.default_rng(semente)
    n, M = len(nos), d.loc[list(nos)].values
    k_min, k_max = K_FAIXA_PODA[0], min(K_FAIXA_PODA[1], n)
    X = np.zeros((N_AMOSTRA_PODA, n))
    for linha, k in enumerate(rng.integers(k_min, k_max + 1, size=N_AMOSTRA_PODA)):
        X[linha, rng.choice(n, k, replace=False)] = 1
    v = np.maximum(0.0, TAU - X @ M).sum(axis=1)                       # V verdadeira de cada configuração
    raiz_w = np.sqrt(np.maximum(1.0 - v / v.max(), 1e-3) ** POTENCIA_PESO_F2)
    iu, ju = np.triu_indices(n, k=1)
    F = np.hstack([np.ones((N_AMOSTRA_PODA, 1)), X, X[:, iu] * X[:, ju]])   # colunas: 1, x_i, x_i x_j
    coef, *_ = np.linalg.lstsq(F * raiz_w[:, None], v * raiz_w, rcond=None)
    a = coef[1:n + 1]
    Bm = np.zeros((n, n)); Bm[iu, ju] = Bm[ju, iu] = coef[n + 1:]
    return pd.Series(a + X.mean() * Bm.sum(axis=1), index=list(nos))

OBRIGATORIOS = obrigatorios(d_total, POOL_COLETIVO)
LIVRES = [n for n in POOL_COLETIVO if n not in OBRIGATORIOS]
NOTA_G = nota_marginal_F2(d_total, LIVRES, SEMENTE)
CORTADOS = NOTA_G.sort_values(ascending=False, kind="stable").index[:max(0, len(POOL_COLETIVO) - MAX_QUBITS)].tolist()
POOL = [n for n in POOL_COLETIVO if n not in CORTADOS]
N = len(POOL)
menor, frac = diagnostico_ordens(d_total, POOL, N_ORDENS_DIAGNOSTICO, SEMENTE)
print(f"Obrigatórios: {OBRIGATORIOS} | cortados: {sorted(CORTADOS)}")
print("Nota g dos nós livres (maior = mais redundante; os primeiros são cortados):")
display(NOTA_G.sort_values(ascending=False).round(3).to_frame("g").T)
print(f"Pool final: {N} qubits -> {sorted(POOL)}")
print(f"Viável usando só o pool: {pares_faltando(d_total, POOL) == 0} | diagnóstico guloso: {menor} sensores "
      f"em {frac:.0%} das ordens (solução clássica na rede inteira: {K_CLASSICO})")

fig, ax = plt.subplots(figsize=(10, 10))
desenhar_rede(ax, ["tab:orange" if n in POOL else ("tab:purple" if n in CORTADOS else ("black" if n in NOS_BOMBA else "#ccc"))
                   for n in NOS],
              tamanho_no=[90 if n in POOL or n in CORTADOS else 25 for n in NOS],
              titulo=f"Pool de {N} qubits e nós cortados pela regressão",
              legenda=[(f"pool ({N} qubits)", "tab:orange", 90), (f"cortado pela regressão ({len(CORTADOS)})", "tab:purple", 90),
                       ("fora do pool", "#ccc", 25), ("nó de bomba", "black", 25)])
salvar_figura("06_pool.png"); plt.show()

# %% [markdown]
# ## 5. QUBO com k livre (D16, D18-B, D22)
#
# O número mínimo de sensores não é conhecido, então ele **não é fixado**: o QAOA minimiza
#
# $$H_P(x) = \sum_i x_i + P\cdot\frac{\hat V(x)}{\tau}.$$
#
# - Σx_i: cada sensor custa 1.
# - V̂: aproximação quadrática da violação. A V verdadeira tem max(0, ·) e não é uma QUBO; a versão exata
#   com variáveis de folga exigiria milhares de qubits.
# - **P**: o "preço" de deixar faltar τ de distância, em unidades de sensor. P faz parte da definição do
#   problema e é escolhido por nós (seção 6); o QAOA otimiza só os ângulos do circuito. Um sensor a mais
#   compensa quando reduz a violação em mais de τ/P.
#
# **Regressão F2 com k variável.** Sorteiam-se `TAM_AMOSTRA` configurações do pool com k uniforme em
# `K_FAIXA_B` e ajusta-se V ≈ c + Σ a_i x_i + Σ b_ij x_i x_j por mínimos quadrados com peso (1 − V/V_max)⁴.
# Como k varia, os termos lineares são identificáveis. Uma calibração linear V ≈ α·V̂ + β na mesma amostra
# põe V̂ na escala da violação, para que P tenha o significado acima.
#
# **Qualidade, sem gabarito.** Numa amostra nova (`TAM_TESTE`), medimos se V̂ ordena as configurações como a
# V verdadeira (Spearman) e quantas das 5% melhores por V̂ estão entre as 5% melhores de verdade (o acaso
# daria 5%).

# %%
M = d_total.loc[POOL].values.astype(np.float64)          # (qubits × pares)
IU = list(combinations(range(N), 2))
rng_qubo = np.random.default_rng(SEMENTE)

def V_verdadeira(X):
    return np.maximum(0.0, TAU - X @ M).sum(axis=1)

def amostrar_k_livre(m):
    X = np.zeros((m, N))
    for linha, k in enumerate(rng_qubo.integers(K_FAIXA_B[0], K_FAIXA_B[1] + 1, size=m)):
        X[linha, rng_qubo.choice(N, k, replace=False)] = 1
    return X

def features(X):
    return np.hstack([np.ones((len(X), 1)), X, np.stack([X[:, i] * X[:, j] for i, j in IU], axis=1)])

def avaliar_qubo(X):
    return C_Q + X @ A_Q + np.einsum("ni,ij,nj->n", X, B_Q, X)

Xa, Xt = amostrar_k_livre(TAM_AMOSTRA), amostrar_k_livre(TAM_TESTE)
va, vt = V_verdadeira(Xa), V_verdadeira(Xt)
raiz_w = np.sqrt(np.maximum(1.0 - va / va.max(), 1e-3) ** POTENCIA_PESO_F2)
coef, *_ = np.linalg.lstsq(features(Xa) * raiz_w[:, None], va * raiz_w, rcond=None)
C_Q, A_Q = coef[0], coef[1:N + 1]
B_Q = np.zeros((N, N))
for (i, j), b in zip(IU, coef[N + 1:]):
    B_Q[i, j] = b
ALFA, BETA = np.polyfit(avaliar_qubo(Xa), va, 1)          # calibração V ≈ α·V̂ + β

vhat_t = ALFA * avaliar_qubo(Xt) + BETA
top = max(1, TAM_TESTE // 20)
print(f"QUBO: {N} variáveis, {len(IU)} termos de par | calibração α = {ALFA:.3f}, β = {BETA:.2f}")
print(f"Amostra de teste: Spearman {pd.Series(vhat_t).rank().corr(pd.Series(vt).rank()):.3f} | precisão no top 5%: "
      f"{len(set(np.argsort(vhat_t)[:top]) & set(np.argsort(vt)[:top])) / top:.0%} (acaso: 5%) | "
      f"viáveis na amostra: {(vt <= 1e-9).sum()} de {TAM_TESTE}")

# %% [markdown]
# **O que cada P deve preferir.** Na amostra de teste, as 1% configurações de menor H_P mostram o k típico
# que cada P favorece e quantas delas são viáveis de verdade. P baixo: sensores "caros", soluções com poucos
# sensores e inviáveis. P alto: a viabilidade domina, com sensores sobrando. Uma regra fixada antes de rodar
# (menor P com ≥ 50% de viáveis nesse topo) não selecionou nenhum P neste pool (D30), por isso o QAOA roda
# uma **varredura** de P e a resposta é escolhida pela violação verdadeira.

# %%
k_t = Xt.sum(axis=1)
linhas = []
for P_ in [1.0, 2.0, 4.0, 8.0, 16.0]:
    top1 = np.argsort(k_t + P_ * vhat_t / TAU)[: max(1, TAM_TESTE // 100)]
    linhas.append({"P": P_, "k mediano (top 1%)": float(np.median(k_t[top1])),
                   "fração viável (top 1%)": round(float((vt[top1] <= 1e-9).mean()), 2)})
display(pd.DataFrame(linhas))

# %% [markdown]
# ## 6. QAOA com k livre (D18-B, D23, D30)
#
# ### 6.1 Hamiltoniano de custo
#
# Com V̂ = c + Σ a_i x_i + Σ B_ij x_i x_j calibrada, H_P tem termo linear 1 + (Pα/τ)·a_i e termo quadrático
# (Pα/τ)·B_ij (as constantes não mudam o mínimo). Trocando x_i = (1 − z_i)/2 obtém-se o Ising
# Σ h_i Z_i + Σ J_ij Z_i Z_j, normalizado pelo maior coeficiente para que os ângulos tenham a mesma escala
# para qualquer P (D21). Como o problema tem 22 qubits, a energia de **todas** as 2²² configurações cabe na
# memória (vetor `E`), e o valor esperado ⟨H⟩ sai exato do vetor de estado.

# %%
SIM = AerSimulator(method="statevector")
IDX = np.arange(2 ** N, dtype=np.uint32)
BITS = [((IDX >> i) & 1).astype(np.int8) for i in range(N)]   # bit i = qubit i = POOL[i] (little-endian)
PESO = np.sum(BITS, axis=0)                                   # nº de sensores de cada configuração

def ising_de_P(P):
    Q = (P * ALFA / TAU) * np.triu(B_Q, k=1)
    Q[np.diag_indices(N)] = 1.0 + (P * ALFA / TAU) * A_Q
    h, J = np.zeros(N), np.zeros((N, N))
    for i in range(N):
        for j in range(i + 1, N):
            J[i, j] = Q[i, j] / 4
            h[i] -= Q[i, j] / 4; h[j] -= Q[i, j] / 4
        h[i] -= Q[i, i] / 2
    escala = max(np.abs(h).max(), np.abs(J).max())
    return h / escala, J / escala

def diagonal_energia(h, J):
    E = np.zeros(2 ** N)
    for i in range(N):
        E += h[i] * (1 - 2 * BITS[i])
    for i in range(N):
        for j in range(i + 1, N):
            if J[i, j] != 0:
                E += J[i, j] * (1 - 2 * BITS[i]) * (1 - 2 * BITS[j])
    return E

# %% [markdown]
# ### 6.2 Circuito
#
# Estado inicial |+⟩^⊗22 (todas as configurações, com qualquer número de sensores), p camadas de custo
# (R_Z e R_ZZ) e mixer **R_X**, que troca bits livremente e deixa o número de sensores variar.

# %%
def circuito_qaoa(h, J, p):
    gam, bet = ParameterVector("γ", p), ParameterVector("β", p)
    qc = QuantumCircuit(N)
    qc.h(range(N))
    for camada in range(p):
        for i in range(N):
            qc.rz(2 * gam[camada] * h[i], i)
        for i in range(N):
            for j in range(i + 1, N):
                if J[i, j] != 0:
                    qc.rzz(2 * gam[camada] * J[i, j], i, j)
        for i in range(N):
            qc.rx(2 * bet[camada], i)
    qc.save_statevector()
    return transpile(qc, SIM), list(gam) + list(bet)

def probabilidades(circ, params, valores):
    psi = np.asarray(SIM.run(circ.assign_parameters(dict(zip(params, valores)))).result().get_statevector())
    return np.abs(psi) ** 2

def interp(angulos):
    """Inicialização da camada p+1 a partir dos ângulos ótimos da camada p (interpolação linear)."""
    p, novo = len(angulos), np.zeros(len(angulos) + 1)
    for i in range(p + 1):
        esq = angulos[i - 1] if i >= 1 else 0.0
        dir_ = angulos[i] if i < p else 0.0
        novo[i] = (i / p) * esq + ((p - i) / p) * dir_
    return novo

# %% [markdown]
# ### 6.3 Otimização dos ângulos e medição
#
# Para cada P: os ângulos de p = 1 partem do melhor ponto de uma grade `GRADE` × `GRADE` de (γ, β) e são
# refinados pelo COBYLA minimizando ⟨H_P⟩; p = 2 parte da interpolação dos ângulos de p = 1. Com os ângulos
# ótimos, o circuito é medido `SHOTS` vezes.
#
# **O que sai do circuito.** Cada medição devolve uma sequência de 22 bits: o bit i diz se o nó `POOL[i]`
# recebe sensor. O QAOA não devolve "a" resposta: ele inclina a distribuição de probabilidade a favor das
# configurações de H baixo, e cada medição sorteia uma configuração dessa distribuição.
#
# **Quem julga.** A parte clássica usa duas réguas. Durante a otimização dos ângulos, usa ⟨H_P⟩ com a
# aproximação V̂. Depois da medição, julga **cada** configuração medida com a **violação verdadeira** V (D19):
# o erro da aproximação não contamina a resposta.

# %%
def otimizar_e_medir(P):
    """Otimiza os ângulos para p = 1..P_MAX e mede SHOTS configurações de cada p (índices inteiros de 22 bits)."""
    h, J = ising_de_P(P)
    E = diagonal_energia(h, J)
    t0, angulos, amostras = time.time(), None, {}
    for p in range(1, P_MAX + 1):
        circ, params = circuito_qaoa(h, J, p)
        energia = lambda v: float(probabilidades(circ, params, v) @ E)
        if p == 1:
            grade = np.linspace(np.pi / GRADE, np.pi, GRADE)
            x0 = np.array(min(((energia([g, b]), g, b) for g in grade for b in grade))[1:])
        else:
            x0 = np.concatenate([interp(angulos[: p - 1]), interp(angulos[p - 1:])])
        r = minimize(energia, x0, method="COBYLA", options={"maxiter": MAXITER, "rhobeg": 0.2})
        angulos = r.x
        prob = probabilidades(circ, params, angulos)
        rng = np.random.default_rng([SEMENTE, int(round(100 * P)), p])   # sorteio reprodutível por (P, p)
        amostras[p] = rng.choice(2 ** N, SHOTS, p=prob / prob.sum()).astype(np.uint32)
        print(f"   P = {P:>4}, p = {p}: ⟨H⟩ = {r.fun:+.4f} (uniforme {E.mean():+.4f}) | "
              f"k esperado {prob @ PESO:.2f} | {time.time() - t0:.0f} s")
    return amostras

def avaliar(indices):
    """Nº de sensores e violação VERDADEIRA de cada configuração medida."""
    X = np.stack([(indices >> i) & 1 for i in range(N)], axis=1).astype(float)
    return PESO[indices], V_verdadeira(X)

AMOSTRAS = {}
t_qaoa = time.time()
for P_ in PRECOS:
    for p, idx in otimizar_e_medir(P_).items():
        AMOSTRAS[(P_, p)] = idx
T_QAOA = time.time() - t_qaoa
print(f"QAOA: {len(AMOSTRAS)} execuções em {T_QAOA / 60:.1f} min")

# %% [markdown]
# ### 6.4 Resultados por preço P
#
# Para cada execução (P, p): o k mediano medido, quantos dos `SHOTS` são viáveis (V = 0) e o menor k entre os
# viáveis. A última linha é o acaso: `SHOTS` configurações sorteadas uniformemente (equivale a p = 0).

# %%
def resumo(nome, p, indices):
    k, V = avaliar(indices)
    viav = V <= 1e-9
    return {"P": nome, "p": p, "k mediano": float(np.median(k)), "shots viáveis": int(viav.sum()),
            "menor k viável": int(k[viav].min()) if viav.any() else None, "V mediana": round(float(np.median(V)), 1)}

UNIFORME = np.random.default_rng(SEMENTE + 1).integers(0, 2 ** N, SHOTS).astype(np.uint32)
TAB_QAOA = pd.DataFrame([resumo(P_, p, idx) for (P_, p), idx in AMOSTRAS.items()] + [resumo("uniforme", 0, UNIFORME)])
display(TAB_QAOA)

rng_fig = np.random.default_rng(SEMENTE)
fig, ax = plt.subplots(figsize=(9, 5))
for (P_, p), idx in AMOSTRAS.items():
    if p == P_MAX:
        k, V = avaliar(idx)
        ax.scatter(k + rng_fig.uniform(-0.2, 0.2, len(k)), V, s=6, alpha=0.4, label=f"QAOA P = {P_:g}")
k, V = avaliar(UNIFORME)
ax.scatter(k + rng_fig.uniform(-0.2, 0.2, len(k)), V, s=6, alpha=0.2, c="gray", label="uniforme")
ax.axvline(K_CLASSICO, ls="--", c="k", label=f"guloso clássico ({K_CLASSICO})")
ax.set_xlabel("nº de sensores na configuração medida"); ax.set_ylabel("violação verdadeira V")
ax.set_yscale("symlog"); ax.legend(fontsize=8); ax.grid(alpha=0.3)
ax.set_title(f"Medições do QAOA (p = {P_MAX}): sensores × violação")
plt.tight_layout(); salvar_figura("07_qaoa_medicoes.png"); plt.show()

# %% [markdown]
# ### 6.5 Quais nós o QAOA escolheu
#
# A resposta do QAOA é a configuração **viável de menos sensores** medida em qualquer execução da varredura
# (o critério é a violação verdadeira, então varrer P é válido, D30). A tabela lista as configurações viáveis
# distintas com esse k e com k + 1, quantos shots caíram em cada uma e em quantas execuções apareceram.

# %%
def nos_da_config(indice):
    return tuple(sorted(POOL[i] for i in range(N) if (int(indice) >> i) & 1))

linhas = []
for (P_, p), idx in AMOSTRAS.items():
    k, V = avaliar(idx)
    unicos, contagem = np.unique(idx[V <= 1e-9], return_counts=True)
    linhas += [{"P": P_, "p": p, "k": int(PESO[u]), "shots": int(c), "nós": nos_da_config(u)} for u, c in zip(unicos, contagem)]
VIAVEIS = pd.DataFrame(linhas, columns=["P", "p", "k", "shots", "nós"])
if VIAVEIS.empty:
    K_QAOA, MELHOR_QAOA = None, None
    print("Nenhuma configuração viável medida.")
else:
    por_config = (VIAVEIS.groupby(["k", "nós"]).agg(shots=("shots", "sum"), execucoes=("P", "size"),
                                                    precos=("P", lambda s: sorted(set(s))))
                  .reset_index().sort_values(["k", "shots"], ascending=[True, False]))
    K_QAOA = int(por_config.k.min())
    MELHOR_QAOA = list(por_config.iloc[0]["nós"])
    print(f"Configurações viáveis distintas medidas: {len(por_config)} | menor k viável: {K_QAOA}")
    display(por_config[por_config.k <= K_QAOA + 1].head(20))

    nucleo = set.intersection(*[set(c) for c in por_config[por_config.k == K_QAOA]["nós"]])
    print(f"Nós presentes em todas as soluções com {K_QAOA} sensores: {sorted(nucleo)}")

# %% [markdown]
# **Os nós na rede (D32).** À esquerda, a melhor configuração medida (a de menos sensores; em empate, a mais
# medida). À direita, quantas vezes cada nó do pool aparece nas medições viáveis com até
# k_min + `FOLGA_K_FREQUENCIA` sensores, contando cada shot: é a "preferência" do QAOA entre as respostas
# boas, e não depende de uma única medição.

# %%
if MELHOR_QAOA is not None:
    boas = VIAVEIS[VIAVEIS.k <= K_QAOA + FOLGA_K_FREQUENCIA]
    FREQ_QAOA = pd.Series({n: boas.loc[boas["nós"].apply(lambda c: n in c), "shots"].sum() / boas.shots.sum()
                           for n in POOL})
    print(f"Frequência de cada nó em {boas.shots.sum()} shots viáveis com k ≤ {K_QAOA + FOLGA_K_FREQUENCIA}:")
    display(FREQ_QAOA.sort_values(ascending=False).round(2).to_frame("frequência").T)

    fig, ax = plt.subplots(1, 2, figsize=(20, 10))
    desenhar_rede(ax[0], ["tab:orange" if n in MELHOR_QAOA else ("black" if n in NOS_BOMBA else "#ccc") for n in NOS],
                  tamanho_no=[140 if n in MELHOR_QAOA else 20 for n in NOS], rotular=MELHOR_QAOA,
                  titulo=f"(a) Melhor configuração medida pelo QAOA: {K_QAOA} sensores",
                  legenda=[(f"sensor ({K_QAOA})", "tab:orange", 140), ("sem sensor", "#ccc", 20), ("nó de bomba", "black", 20)])
    em_pool = [n in POOL for n in NOS]
    pontos = desenhar_rede(ax[1], [FREQ_QAOA[n] if n in POOL else np.nan for n in NOS],
                           tamanho_no=[160 if p else 20 for p in em_pool], rotular=POOL, cmap="viridis_r", vmin=0, vmax=1,
                           titulo=f"(b) Frequência nos {boas.shots.sum()} shots viáveis com k ≤ {K_QAOA + FOLGA_K_FREQUENCIA}")
    plt.colorbar(pontos, ax=ax[1], shrink=0.6, label="fração dos shots em que o nó tem sensor")
    plt.tight_layout(); salvar_figura("08_solucao_qaoa.png"); plt.show()

# %% [markdown]
# ### 6.6 Comparação com o acaso usando o mesmo orçamento (D30)
#
# A varredura soma várias execuções, então a comparação justa é com um sorteio uniforme do **mesmo número
# total** de configurações. O QAOA só é útil se encontrar mais configurações viáveis, e com menos sensores,
# do que esse sorteio. As duas últimas colunas contam os shots viáveis com o menor k encontrado por qualquer
# uma das duas amostras e com esse k + 1, para comparar as duas no mesmo número de sensores.

# %%
total = SHOTS * len(AMOSTRAS)
ORC_AMOSTRAS = {f"QAOA, {len(AMOSTRAS)} execuções somadas": np.concatenate(list(AMOSTRAS.values())),
                "sorteio uniforme, mesmo total": np.random.default_rng(SEMENTE + 2).integers(0, 2 ** N, total).astype(np.uint32)}
ORC_AVAL = {nome: avaliar(idx) for nome, idx in ORC_AMOSTRAS.items()}
k_ref = min((int(k[V <= 1e-9].min()) for k, V in ORC_AVAL.values() if (V <= 1e-9).any()), default=None)
linhas = []
for nome, (k, V) in ORC_AVAL.items():
    viav = V <= 1e-9
    linha = {"amostra": nome, "shots": len(k), "shots viáveis": int(viav.sum()),
             "menor k viável": int(k[viav].min()) if viav.any() else None}
    if k_ref is not None:
        linha.update({f"viáveis com k = {kk}": int((viav & (k == kk)).sum()) for kk in (k_ref, k_ref + 1)})
    linhas.append(linha)
ORCAMENTO = pd.DataFrame(linhas)
display(ORCAMENTO)

# %% [markdown]
# ## 7. Auditoria: o mínimo exato (D17, D32)
#
# Só agora, com o pool, a QUBO e o QAOA prontos, calculamos o **mínimo exato** de sensores. O problema da
# seção 2 é uma programação linear inteira (minimizar Σx_i com Σ_i d_i,jk x_i ≥ τ para cada par e x binário),
# que um solver exato (HiGHS, via `scipy.optimize.milp`) resolve em segundos para 88 variáveis. Pela regra de
# circularidade (D17), esse gabarito **só avalia**: nenhuma etapa anterior o usou. Ele responde a duas
# perguntas:
#
# 1. **Rede inteira (88 candidatos):** o guloso clássico achou o mínimo, ou só um limite superior?
# 2. **Dentro do pool de 22:** a compressão para 22 qubits perdeu o ótimo? Esse é o melhor que o QAOA pode
#    alcançar, porque ele só escolhe entre os nós do pool.
#
# O ótimo raramente é único: o solver devolve **uma** solução de tamanho mínimo, e outras configurações com o
# mesmo número de sensores (como as do guloso e do QAOA) também são ótimas.

# %%
def minimo_exato(d, nos):
    """Menor nº de sensores entre `nos` que separa todos os pares (programação linear inteira exata)."""
    X = d.loc[list(nos)].values
    t0 = time.time()
    r = milp(c=np.ones(len(nos)), constraints=LinearConstraint(X.T, TAU, np.inf),
             integrality=np.ones(len(nos)), bounds=Bounds(0, 1))
    assert r.success, r.message
    sol = sorted(n for n, v in zip(nos, r.x) if v > 0.5)
    return sol, time.time() - t0

SOLUCAO_EXATA, T_EXATO = minimo_exato(d_total, CANDIDATOS)
SOLUCAO_EXATA_POOL, T_EXATO_POOL = minimo_exato(d_total, POOL)
K_EXATO, K_EXATO_POOL = len(SOLUCAO_EXATA), len(SOLUCAO_EXATA_POOL)
print(f"Mínimo exato, rede inteira ({len(CANDIDATOS)} candidatos): {K_EXATO} sensores ({T_EXATO:.1f} s) -> {SOLUCAO_EXATA}")
print(f"Mínimo exato dentro do pool ({N} qubits): {K_EXATO_POOL} sensores ({T_EXATO_POOL:.1f} s) -> {SOLUCAO_EXATA_POOL}")
print(f"Guloso ótimo? {K_CLASSICO == K_EXATO} | pool preserva o ótimo? {K_EXATO_POOL == K_EXATO} | "
      f"QAOA atingiu o ótimo? {K_QAOA == K_EXATO}")
assert violacao(d_total, SOLUCAO_EXATA) == 0 and violacao(d_total, SOLUCAO_EXATA_POOL) == 0

fig, ax = plt.subplots(figsize=(10, 10))
desenhar_rede(ax, ["tab:blue" if n in SOLUCAO_EXATA else ("black" if n in NOS_BOMBA else "#ccc") for n in NOS],
              tamanho_no=[140 if n in SOLUCAO_EXATA else 20 for n in NOS], rotular=SOLUCAO_EXATA,
              titulo=f"Solução clássica exata (programação inteira): {K_EXATO} sensores",
              legenda=[(f"sensor ({K_EXATO})", "tab:blue", 140), ("sem sensor", "#ccc", 20), ("nó de bomba", "black", 20)])
salvar_figura("09_solucao_exata.png"); plt.show()

# %% [markdown]
# ## 8. Resumo
#
# A tabela compara o **menor número de sensores** que cada método encontrou. As colunas dizem entre quantos
# candidatos o método escolhe, o tempo de execução nesta máquina e quantas configurações ele examinou para
# chegar à resposta (no QAOA e no sorteio, quantas medições tinham esse número de sensores e eram viáveis).

# %%
k_orc, V_orc = ORC_AVAL["sorteio uniforme, mesmo total"]
viav_orc = V_orc <= 1e-9
K_SORTEIO = int(k_orc[viav_orc].min()) if viav_orc.any() else None
k_q, V_q = ORC_AVAL[f"QAOA, {len(AMOSTRAS)} execuções somadas"]
RESUMO = pd.DataFrame([
    {"método": "guloso + busca local", "candidatos": len(CANDIDATOS), "sensores": K_CLASSICO,
     "tempo (s)": round(T_GULOSO, 1), "observação": "heurística, sem garantia de ótimo", "nós": SOLUCAO_CLASSICA},
    {"método": "exato (programação inteira), rede inteira", "candidatos": len(CANDIDATOS), "sensores": K_EXATO,
     "tempo (s)": round(T_EXATO, 1), "observação": "ótimo global (auditoria, D17)", "nós": SOLUCAO_EXATA},
    {"método": "exato (programação inteira), dentro do pool", "candidatos": N, "sensores": K_EXATO_POOL,
     "tempo (s)": round(T_EXATO_POOL, 1), "observação": "melhor possível para o QAOA", "nós": SOLUCAO_EXATA_POOL},
    {"método": f"QAOA, k livre (p ≤ {P_MAX}, {len(PRECOS)} preços P)", "candidatos": N, "sensores": K_QAOA,
     "tempo (s)": round(T_QAOA), "observação": f"{int(((k_q == K_QAOA) & (V_q <= 1e-9)).sum()) if K_QAOA else 0} "
                                                f"de {len(k_q)} shots viáveis com {K_QAOA} sensores", "nós": MELHOR_QAOA},
    {"método": "sorteio uniforme, mesmo nº de configurações", "candidatos": N, "sensores": K_SORTEIO,
     "tempo (s)": None, "observação": f"{int((viav_orc & (k_orc == K_SORTEIO)).sum()) if K_SORTEIO else 0} "
                                      f"de {len(k_orc)} configurações viáveis com {K_SORTEIO} sensores", "nós": None},
])
display(RESUMO.drop(columns="nós"))
print(f"Vazamentos: {len(VAZAMENTOS)} | detectáveis com σ = {SIGMA_SENSOR} m: {len(DETECTAVEIS)} | "
      f"pares: {d_total.shape[1]} | pool: {len(CANDIDATOS)} -> {len(POOL_ESTATICO)} -> {len(POOL_COLETIVO)} -> {N} qubits")
if MELHOR_QAOA is not None:
    print(f"Solução do QAOA viável pela violação verdadeira: {violacao(d_total, MELHOR_QAOA) == 0}")

with open(os.path.join(PASTA_SAIDA, "resultado_pipeline.pkl"), "wb") as f:
    pickle.dump({"solucao_classica": SOLUCAO_CLASSICA, "solucao_exata": SOLUCAO_EXATA,
                 "solucao_exata_pool": SOLUCAO_EXATA_POOL, "pool_estatico": POOL_ESTATICO, "pool_coletivo": POOL_COLETIVO,
                 "obrigatorios": OBRIGATORIOS, "notas_individuais": NOTAS_INDIVIDUAIS, "insubst": INSUBST, "pool": POOL, "cortados": CORTADOS, "nota_g": NOTA_G,
                 "tab_estatico": TAB_ESTATICO, "qubo": (C_Q, A_Q, B_Q, ALFA, BETA), "precos": PRECOS,
                 "amostras": AMOSTRAS, "tabela_qaoa": TAB_QAOA, "viaveis": VIAVEIS, "orcamento": ORCAMENTO,
                 "freq_qaoa": FREQ_QAOA if MELHOR_QAOA is not None else None, "resumo": RESUMO}, f)
print("Resultados e figuras em", PASTA_SAIDA)
