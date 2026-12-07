# %% [markdown]
# # Notebook 00 — Base: dos dados à matriz de sensibilidade, poda e gabarito clássico (Net3)
#
# **Objetivo deste notebook.** Preparar tudo o que é comum aos notebooks de otimização quântica
# (Opção A: k crescente; Opção B: preço por sensor):
#
# 1. Ler o dataset e identificar os episódios de vazamento.
# 2. Remover o ciclo diário de pressão, construindo uma referência de "operação normal".
# 3. Medir o efeito de cada vazamento em cada nó (ΔP) e padronizá-lo (matriz de sensibilidade **A**).
# 4. Definir quais vazamentos são detectáveis e quando dois vazamentos são distinguíveis.
# 5. Formular o problema: o **mínimo de sensores** que detecta e distingue todos os vazamentos (D20).
# 6. Setorizar a rede e avaliar se vale resolver por setores.
# 7. Calcular uma linha de base clássica barata (só para comparação final, nunca para construir).
# 8. Reduzir o número de candidatos a sensor (cada candidato será um qubit), sem usar a solução.
# 9. Salvar os resultados para os notebooks do QAOA.
#
# **Como ler.** Cada decisão metodológica tem um código **Dxx** que remete ao arquivo `DECISOES.md`,
# onde estão o contexto, as alternativas descartadas e a evidência. As células de markdown explicam
# o *porquê*; os comentários no código explicam o *como*.
#
# **Diferença em relação ao exemplo do Net1.** O método segue a mesma linha de raciocínio do exemplo
# (sensibilidade → discriminação → maximin), mas com correções exigidas pelo Net3: ciclo diário,
# vazamentos simultâneos, picos de bomba, ausência de ruído nos dados simulados e 92 nós.
#
# **Cenários de sensor (D26).** Toda a cadeia 00 → 03 roda em dois cenários, escolhidos por `CENARIO_SENSOR`
# na célula de configuração (ou pela variável de ambiente de mesmo nome): **"bom"** (principal, σ = 0,10 m,
# saídas em `saidas/`) e **"melhor"** (σ = 0,04 m, melhor exatidão de mercado encontrada, saídas em
# `saidas_melhor/`). Os quatro notebooks precisam usar o mesmo cenário.

# %% [markdown]
# ## 0. Configuração
#
# Todos os parâmetros ficam nesta célula, com a decisão que os justifica. Nenhum número "mágico"
# aparece depois no código.
#
# **Arquivos necessários:** `datasets/main_dataset.csv` e `Net3.inp`.
# - **No Colab:** monte o Google Drive e coloque os dois arquivos em `PASTA_PROJETO`. As saídas também
#   ficam no Drive, para que os notebooks das estratégias (abertos em outras sessões) consigam lê-las.
# - **Local:** os caminhos relativos à pasta `trabalho/` são usados automaticamente.

# %%
import os, sys, json, pickle, time
from itertools import combinations
from math import comb

import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt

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
    CAMINHO_CSV = f"{PASTA_PROJETO}/datasets/main_dataset.csv"
    CAMINHO_INP = f"{PASTA_PROJETO}/Net3.inp"
else:
    PASTA_PROJETO = os.path.abspath(os.path.join(os.getcwd(), "..")) if os.path.basename(os.getcwd()) == "notebooks" else os.getcwd()
    CAMINHO_CSV = os.path.join(PASTA_PROJETO, "datasets", "main_dataset.csv")
    CAMINHO_INP = os.path.join(PASTA_PROJETO, "net3_inp", "Net3.inp")

# ---------------- Cenário de sensor (ver DECISOES.md, D26) ----------------
# "bom" (principal): σ = 0,10 m, saídas em saidas/. "melhor": σ = 0,04 m (melhor exatidão de mercado
# encontrada, ±0,04% FS em 0–10 bar), saídas em saidas_melhor/. Pode ser trocado aqui ou pela variável de
# ambiente CENARIO_SENSOR. Os notebooks 00–03 precisam usar o mesmo cenário.
CENARIOS_SENSOR = {"bom": 0.10, "melhor": 0.04}
CENARIO_SENSOR = os.environ.get("CENARIO_SENSOR", "bom")
if CENARIO_SENSOR not in CENARIOS_SENSOR:
    raise ValueError(f"CENARIO_SENSOR desconhecido: {CENARIO_SENSOR!r}")
PASTA_SAIDAS = os.path.join(PASTA_PROJETO, "saidas" if CENARIO_SENSOR == "bom" else f"saidas_{CENARIO_SENSOR}")
PASTA_FIGURAS = os.path.join(PASTA_SAIDAS, "figuras")
os.makedirs(PASTA_FIGURAS, exist_ok=True)

# ---------------- Parâmetros metodológicos (ver DECISOES.md) ----------------
NOS_BOMBA = [10, 60, 61, 601]   # D04: pressão dominada por liga/desliga de bomba -> não recebem sensor
DIAS_AQUECIMENTO = 2            # D05: dias 0 e 1 = transiente inicial da simulação
JANELA_DIAS = 7                 # D06: referência = mesma hora, +-7 dias sem vazamento
MIN_HORAS_LIMPAS = 3            # D07: mínimo de horas com SÓ aquele vazamento ativo
SIGMA_SENSOR = CENARIOS_SENSOR[CENARIO_SENSOR]  # D08/D26: ruído/precisão do sensor de pressão (m)
LIMIAR_DETECCAO = 3.0           # D09: sensor acusa se |ΔP| >= 3σ
TAU = LIMIAR_DETECCAO ** 2      # D09: par distinguível se distância euclidiana >= 3σ  (D_jk >= 9)
SIGMAS_TESTE = [0.04, 0.05, 0.10, 0.20, 0.50]  # D08: sensibilidade a σ (0,04 = melhor sensor; 0,50 = sensor comum / literatura)
LIMIAR_FRONTEIRA = 0.20         # D12: vazamento entra no setor que concentra >= 20% do seu sinal
MAX_QUBITS = 22                 # D13: limite de candidatos (qubits) por problema quântico
REDUNDANCIA_POOL = 2            # D20: pool = cobertura gulosa com meta 2τ por par (cada par coberto "duas vezes")
QUANTIL_PARES_DIFICEIS = 0.25   # D25: "pares difíceis" = quartil inferior de D_jk com os 88 candidatos inteiros
TOP_K_CAMPEAO = 3               # D25: nº de "campeões" (melhores separadores) considerados por par difícil
RS_POOL_ESTATICO = [1.0, 1.1, 1.25, 1.5, 2.0, 2.5, 3.0]  # D25: folgas testadas para o critério estático de pool
N_PERMUTACOES_SHAPLEY = 50000   # D27: ordens aleatórias no Shapley Monte Carlo (2000 não convergiu)
N_ORDENS_DIAGNOSTICO = 150      # D27: ordens das linhas testadas no diagnóstico guloso (ele depende da ordem)
TOL_EMPATE = 1e-9               # D28: notas de um par que diferem menos que isso (relativo) contam como empate
N_AMOSTRA_PODA = 30000          # D29: configurações aleatórias para a regressão da poda (3000 deixava o corte instável)
K_FAIXA_PODA = (6, 20)          # D29: nº de sensores de cada configuração sorteada (mesma faixa da Opção B no notebook 01)
POTENCIA_PESO_F2 = 4            # D16/D29: peso (1 − V/V_max)^4 da regressão F2
N_SEMENTES_PODA = 5             # D29: sementes testadas só para medir a estabilidade do corte (a oficial é SEMENTE)
SEMENTE = 42

print("Executando no Colab:", EM_COLAB)
print("CSV:", CAMINHO_CSV)
print("INP:", CAMINHO_INP)
print(f"Cenário de sensor: {CENARIO_SENSOR} (σ = {SIGMA_SENSOR} m)")
print("Saídas em:", PASTA_SAIDAS)

# %% [markdown]
# ## 1. Leitura do dataset (D01)
#
# Cada linha do CSV diz: **"na hora `tempo_seg`, o nó `node` estava com pressão `pressao`"**.
# As outras colunas descrevem o vazamento **daquele nó naquela hora**:
# `leak_demand` (vazão perdida, m³/s), `vazamento_ativo` (True/False) e `severidade`.
#
# Atenção: quando o nó *j* vaza, só as linhas de *j* ficam `True`, mas a pressão dos outros nós
# também muda. É essa mudança que vamos medir.

# %%
dados = pd.read_csv(CAMINHO_CSV)
print("Dimensão:", dados.shape)
display(dados.head())
print("\nTipos:\n", dados.dtypes)
print("\nValores ausentes por coluna:\n", dados.isna().sum())

# %%
n_nos = dados["node"].nunique()
n_instantes = dados["tempo_seg"].nunique()
passo = np.unique(np.diff(np.sort(dados["tempo_seg"].unique())))
linhas_por_instante = dados.groupby("tempo_seg").size().unique()

print(f"Nós: {n_nos} | instantes: {n_instantes} | passo de tempo (s): {passo} | "
      f"duração: {dados['tempo_seg'].max() / 86400:.0f} dias")
print("Linhas por instante:", linhas_por_instante)
assert n_nos * n_instantes == len(dados), "Esperado: exatamente 1 linha por (instante, nó)"
print("Severidades (linhas):", dados["severidade"].value_counts().to_dict())

# %% [markdown]
# **Formato largo.** Convertemos o arquivo em duas tabelas de 8641 horas × 92 nós:
# `P` (pressão) e `ATIVO` (vazamento ativo naquele nó). Assim fica fácil comparar todos os nós
# no mesmo instante.

# %%
P = dados.pivot(index="tempo_seg", columns="node", values="pressao")
ATIVO = dados.pivot(index="tempo_seg", columns="node", values="vazamento_ativo").astype(bool)
NOS = list(P.columns)
t = P.index.values
hora_do_dia = (t // 3600) % 24
dia = t // 86400
print("P:", P.shape, "| ATIVO:", ATIVO.shape)

# %% [markdown]
# ## 2. Episódios de vazamento
#
# Mesma lógica do exemplo do Net1: um episódio começa quando `vazamento_ativo` passa de False para
# True em um nó. Correção em relação ao exemplo: o exemplo filtrava a janela com `>` e `<` estritos e
# perdia a primeira e a última hora. Aqui usamos a própria máscara `vazamento_ativo`, que é exata.

# %%
inicio_ep = ATIVO & ~ATIVO.shift(fill_value=False)
id_ep = inicio_ep.cumsum()
linhas = []
for no in NOS:
    on = ATIVO[no].values
    if not on.any():
        continue
    for ep in np.unique(id_ep[no].values[on]):
        mask = on & (id_ep[no].values == ep)
        sub = dados[(dados.node == no) & dados.tempo_seg.isin(t[mask])]
        linhas.append({
            "no": no, "episodio": int(ep),
            "inicio_dia": t[mask].min() / 86400, "fim_dia": t[mask].max() / 86400,
            "horas": int(mask.sum()),
            "severidade": sub["severidade"].iloc[0],
            "leak_demand_medio": sub["leak_demand"].mean(),
        })
episodios = pd.DataFrame(linhas).sort_values("inicio_dia").reset_index(drop=True)
VAZAMENTOS = episodios["no"].tolist()
SEVERIDADE = episodios.set_index("no")["severidade"]
print("Episódios:", len(episodios), "| nós que vazaram:", episodios.no.nunique(),
      "| episódios por nó:", episodios.groupby("no").size().unique())
print(SEVERIDADE.value_counts().to_dict())
display(episodios)

# %% [markdown]
# **Vazamentos simultâneos.** Diferente do Net1, no Net3 alguns episódios se sobrepõem no tempo.
# Isso importa: durante uma sobreposição, a pressão de um nó reflete **dois** vazamentos ao mesmo
# tempo (ver D07).

# %%
n_simult = ATIVO[VAZAMENTOS].sum(axis=1).values
print("Horas com 0/1/2/3 vazamentos ativos:", {k: int((n_simult == k).sum()) for k in range(4)})
horas_limpas = {j: int((ATIVO[j].values & (n_simult == 1)).sum()) for j in VAZAMENTOS}
episodios["horas_limpas"] = episodios["no"].map(horas_limpas)
display(episodios[episodios.horas != episodios.horas_limpas][["no", "severidade", "horas", "horas_limpas"]])

# %%
cores_sev = {"Pequeno": "tab:green", "Médio": "tab:orange", "Grande": "tab:red"}
fig, ax = plt.subplots(figsize=(13, 9))
for i, r in episodios.iterrows():
    ax.barh(i, r.fim_dia - r.inicio_dia + 1 / 24, left=r.inicio_dia, color=cores_sev[r.severidade])
ax.set_yticks(range(len(episodios)))
ax.set_yticklabels(episodios.no, fontsize=7)
ax.set_xlabel("dia do ano")
ax.set_ylabel("nó com vazamento")
ax.set_title("Linha do tempo dos 50 episódios de vazamento (cor = severidade)")
for s, c in cores_sev.items():
    ax.barh([], [], color=c, label=s)
ax.legend()
plt.tight_layout()
plt.savefig(f"{PASTA_FIGURAS}/00_linha_do_tempo.png", dpi=100)
plt.show()

# %% [markdown]
# ## 3. Mapa da rede (D02)
#
# O CSV não tem coordenadas. O arquivo oficial do EPANET `Net3.inp` tem: coordenadas, canos,
# bombas, tanques e regras de operação. Verificamos que os nós do CSV são exatamente as junções do
# `.inp`; assim, cada número do dataset pode ser localizado na imagem da rede.

# %%
def ler_inp(caminho):
    """Lê as seções de um arquivo .inp do EPANET em um dicionário {seção: [linhas divididas]}."""
    secoes, atual = {}, None
    with open(caminho) as f:
        for linha in f:
            linha = linha.split(";")[0].strip()
            if not linha:
                continue
            if linha.startswith("["):
                atual = linha.strip("[]")
                secoes.setdefault(atual, [])
                continue
            secoes[atual].append(linha.split())
    return secoes

inp = ler_inp(CAMINHO_INP)
COORD = {r[0]: (float(r[1]), float(r[2])) for r in inp["COORDINATES"]}
LIGACOES = [(r[1], r[2], "cano") for r in inp["PIPES"]] + [(r[1], r[2], "bomba") for r in inp["PUMPS"]]
JUNCOES = [r[0] for r in inp["JUNCTIONS"]]
print("Junções no .inp:", len(JUNCOES), "| reservatórios:", [r[0] for r in inp["RESERVOIRS"]],
      "| tanques:", [r[0] for r in inp["TANKS"]])
print("Nós do CSV == junções do .inp?", set(map(str, NOS)) == set(JUNCOES))
print("Regras das bombas (seção CONTROLS):")
for r in inp["CONTROLS"]:
    print("   ", " ".join(r))

def desenhar_rede(ax, cor_no=None, tamanho_no=30, rotulos=True, destacar=None, titulo=""):
    """Desenha a rede: canos em cinza, bombas em preto, tanques/reservatórios como quadrados."""
    for a, b, tipo in LIGACOES:
        (x1, y1), (x2, y2) = COORD[a], COORD[b]
        ax.plot([x1, x2], [y1, y2], color="k" if tipo == "bomba" else "#aaa",
                lw=2.5 if tipo == "bomba" else 1, zorder=1)
    for n in ["River", "Lake", "1", "2", "3"]:
        x, y = COORD[n]
        ax.scatter(x, y, s=140, marker="s", c="navy", zorder=4)
        ax.annotate(("Tanque " + n) if n.isdigit() else n, (x, y), xytext=(6, -12),
                    textcoords="offset points", fontsize=9, weight="bold", color="navy")
    xs = [COORD[str(n)][0] for n in NOS]
    ys = [COORD[str(n)][1] for n in NOS]
    sc = ax.scatter(xs, ys, c=cor_no if cor_no is not None else "tab:green", s=tamanho_no,
                    edgecolors="k", linewidths=0.4, zorder=3)
    if destacar is not None:
        ax.scatter([COORD[str(n)][0] for n in destacar], [COORD[str(n)][1] for n in destacar],
                   s=260, facecolors="none", edgecolors="cyan", linewidths=2.5, zorder=5)
    if rotulos:
        for n, x, y in zip(NOS, xs, ys):
            ax.annotate(str(n), (x, y), xytext=(3, 3), textcoords="offset points", fontsize=6)
    ax.set_aspect("equal"); ax.axis("off"); ax.set_title(titulo)
    return sc

fig, ax = plt.subplots(figsize=(10, 10))
cor = ["tab:red" if n in NOS_BOMBA else ("tab:orange" if n in VAZAMENTOS else "tab:green") for n in NOS]
desenhar_rede(ax, cor_no=cor, titulo="Net3: laranja = nó que vazou; vermelho = nó de bomba (D04)")
plt.savefig(f"{PASTA_FIGURAS}/01_mapa.png", dpi=100, bbox_inches="tight")
plt.show()

# %% [markdown]
# ## 4. O ciclo diário e a referência de "pressão normal" (D05, D06)
#
# **O problema.** A pressão de cada nó sobe e desce todo dia (consumo de dia × noite, tanques
# enchendo e esvaziando). Esse ciclo é muito maior que o efeito da maioria dos vazamentos. Se
# compararmos a pressão com a **média anual**, como no exemplo, uma hora de pico de consumo parece
# "vazamento".
#
# **A ideia.** Comparar cada hora com **a mesma hora do dia em dias normais vizinhos**. Analogia:
# 30 °C ao meio-dia é normal; 30 °C às 3 h da manhã é anormal.
#
# **Primeiro, uma verificação:** o quanto o ciclo se repete de um dia para o outro?

# %%
normal = (n_simult == 0) & (dia >= DIAS_AQUECIMENTO)
Pv = P.values

dif_dias = []
for d0 in range(DIAS_AQUECIMENTO, int(dia.max())):
    a = (dia == d0) & normal
    b = (dia == d0 + 1) & normal
    if a.sum() == 24 and b.sum() == 24:
        dif_dias.append(np.abs(Pv[a] - Pv[b]))
dif_dias = np.array(dif_dias)
amplitude = pd.DataFrame(Pv[normal]).groupby(hora_do_dia[normal]).mean().agg(lambda c: c.max() - c.min())

print(f"Amplitude do ciclo diário (mediana entre nós): {amplitude.median():.2f} m")
print(f"Diferença entre dois dias consecutivos sem vazamento: mediana {np.median(dif_dias):.5f} m, "
      f"percentil 99 {np.percentile(dif_dias, 99):.3f} m")

# %% [markdown]
# **Resultado.** O ciclo diário varia vários metros, mas **se repete quase exatamente** de um dia para
# o outro: os dados são uma simulação **sem ruído de medição**. Isso tem duas consequências:
#
# 1. A referência "mesma hora em dias vizinhos" remove o ciclo quase perfeitamente.
# 2. O desvio-padrão "natural" medido nos dados não representa ruído de sensor (ver D08).
#
# **Referência adotada (D06).** Para cada hora *t* e nó *i*: mediana da pressão do nó *i* na mesma hora
# do dia, em dias a até ±7 dias de distância, sem vazamento ativo, excluindo o próprio dia e os dias de
# aquecimento (D05). A mediana é preferida à média por ignorar picos isolados.

# %%
inicio = time.time()
REF = np.empty_like(Pv)
for d0 in np.unique(dia):
    for h in range(24):
        linhas_t = np.where((dia == d0) & (hora_do_dia == h))[0]
        if len(linhas_t) == 0:
            continue
        vizinhos = normal & (hora_do_dia == h) & (np.abs(dia - d0) <= JANELA_DIAS) & (dia != d0)
        REF[linhas_t] = np.median(Pv[vizinhos], axis=0)
RESIDUO = Pv - REF            # "medida − esperada" (m)
print(f"Referência calculada em {time.time() - inicio:.1f} s")

# %% [markdown]
# **Evidência visual.** O nó 166 durante o próprio vazamento (Grande). Em cima, a pressão medida e a
# esperada; embaixo, o resíduo. O ciclo some e o vazamento vira um degrau. Os picos que aparecem são
# mudanças no horário de liga/desliga das bombas, provocadas pelo vazamento ou pelo transiente inicial.

# %%
no_ex = 166
janela = (dia >= 0) & (dia < 9)
on = ATIVO[no_ex].values[janela]
x = t[janela] / 86400
col = NOS.index(no_ex)
fig, ax = plt.subplots(2, 1, figsize=(13, 7), sharex=True)
ax[0].plot(x, Pv[janela, col], color="k", label=f"pressão medida no nó {no_ex}")
ax[0].plot(x, REF[janela, col], "--", color="tab:blue", label="pressão esperada (mesma hora, dias vizinhos)")
ax[0].fill_between(x, Pv[janela, col].min(), Pv[janela, col].max(), where=on, color="red", alpha=0.15,
                   label="vazamento no nó 166")
ax[0].set_ylabel("pressão (m)"); ax[0].legend(loc="lower left", fontsize=8)
ax[0].set_title("Pressão bruta: o ciclo diário esconde o vazamento")
ax[1].plot(x, RESIDUO[janela, col], color="tab:purple")
ax[1].axhline(0, color="gray", lw=0.8)
ax[1].fill_between(x, RESIDUO[janela, col].min(), RESIDUO[janela, col].max(), where=on, color="red", alpha=0.15)
ax[1].set_ylabel("medida − esperada (m)"); ax[1].set_xlabel("dia do ano")
ax[1].set_title("Resíduo: o ciclo some; o vazamento aparece como deslocamento")
plt.tight_layout()
plt.savefig(f"{PASTA_FIGURAS}/02_ciclo_diario.png", dpi=100)
plt.show()

# %% [markdown]
# **Teste quantitativo: outliers na pressão bruta × no resíduo.** Uma ideia natural é procurar
# vazamentos como valores atípicos de pressão. Contamos quantos dos valores atípicos (|z| > 3)
# acontecem em horas com vazamento. Se o método não servisse para nada, a fração seria igual à
# fração de horas com vazamento (o acaso).

# %%
com_vaz = n_simult > 0
z_bruto = (Pv - Pv.mean(0)) / Pv.std(0)
desvio_res = RESIDUO[normal].std(0)
z_res = RESIDUO / np.where(desvio_res > 0, desvio_res, np.nan)
for nome, z in [("pressão bruta", z_bruto), ("resíduo", z_res)]:
    out = np.abs(np.nan_to_num(z)) > 3
    print(f"{nome:15s}: {out.sum():6d} outliers | fração em horas com vazamento: "
          f"{out[com_vaz].sum() / out.sum():.3f}  (acaso = {com_vaz.mean():.3f})")

hora_min = P.idxmin()
vaz_na_hora = ATIVO[VAZAMENTOS].apply(lambda r: tuple(np.array(VAZAMENTOS)[r.values]), axis=1)
print("\nVazamento ativo na hora do mínimo anual de cada nó (contagem de nós):")
print(hora_min.map(lambda h: vaz_na_hora.loc[h] if len(vaz_na_hora.loc[h]) else "nenhum").value_counts().head(10))

# %% [markdown]
# **Leitura.**
# - Na pressão bruta, os outliers caem em horas de vazamento quase na mesma proporção do acaso: o
#   ciclo diário domina.
# - No resíduo, a fração sobe muito: o resíduo isola o efeito do vazamento.
# - O mínimo anual de pressão cai durante um vazamento para quase todos os nós, mas concentrado em
#   poucos vazamentos grandes. Ele dá uma relação nó → (um) vazamento, não a matriz completa.

# %% [markdown]
# ## 5. Efeito de cada vazamento em cada nó, ΔP (D07)
#
# **Definição.** ΔP_ij = **mediana** do resíduo do nó *i* nas horas em que **só** o vazamento *j* está
# ativo ("horas limpas").
# - *Mediana*: ignora os picos de liga/desliga das bombas.
# - *Horas limpas*: evita atribuir a *j* o efeito de um vazamento simultâneo.
# - Se houver menos de `MIN_HORAS_LIMPAS` horas limpas, usamos todas as horas do episódio e marcamos o
#   cenário como **contaminado**.

# %%
DP = {}
CONTAMINADO = []
for j in VAZAMENTOS:
    on = ATIVO[j].values
    limpas = on & (n_simult == 1)
    if limpas.sum() >= MIN_HORAS_LIMPAS:
        DP[j] = np.median(RESIDUO[limpas], axis=0)
    else:
        DP[j] = np.median(RESIDUO[on], axis=0)
        CONTAMINADO.append(j)
DP = pd.DataFrame(DP, index=NOS)        # linhas = nó sensor i, colunas = vazamento j  (metros)
print("Cenários contaminados por sobreposição:", CONTAMINADO)

efeito_proprio = pd.Series({j: DP.loc[j, j] for j in VAZAMENTOS})
print("\nEfeito no próprio nó (m), mediana por severidade:")
print(efeito_proprio.abs().groupby(SEVERIDADE).median().round(3))
print("\nMaior efeito em qualquer nó (m), mediana por severidade:")
print(DP.abs().max().groupby(SEVERIDADE).median().round(3))

# %% [markdown]
# **Verificação com um método alternativo: superposição.** Se os efeitos dos vazamentos se somam,
# então `resíduo(t) ≈ Σ_j a_j · [j ativo em t]`. Resolvendo por mínimos quadrados nas horas com
# vazamento, obtemos a_ij sem descartar horas sobrepostas. Se os dois métodos concordarem, a escolha da
# mediana em horas limpas não está distorcendo o resultado.

# %%
X = ATIVO[VAZAMENTOS].values[com_vaz].astype(float)
coef, *_ = np.linalg.lstsq(X, RESIDUO[com_vaz], rcond=None)
DP_sup = pd.DataFrame(coef.T, index=NOS, columns=VAZAMENTOS)
corr_metodos = pd.Series({j: np.corrcoef(DP[j], DP_sup[j])[0, 1] for j in VAZAMENTOS})
print("Correlação entre os dois métodos, por vazamento: mediana "
      f"{corr_metodos.median():.3f}, mínimo {corr_metodos.min():.3f}")
print("Menores concordâncias:", corr_metodos.sort_values().head(5).round(2).to_dict())

# %% [markdown]
# ## 6. Sensibilidade padronizada A = ΔP / σ (D08)
#
# No exemplo, a sensibilidade é dividida pelo desvio-padrão "natural" de cada nó. Aqui isso não faz
# sentido: os dados não têm ruído, e esse desvio é ≈ 0 ou dominado pelos picos de bomba. Adotamos uma
# **precisão de sensor uniforme σ** (0,10 m no cenário principal; 0,04 m no cenário "melhor", D26) e
#
# $$A_{ij} = \frac{\Delta P_{ij}}{\sigma}$$
#
# Assim, A_ij = 5 significa "o vazamento j desloca a pressão do nó i em 5 vezes a precisão do sensor".
# O sinal é mantido: quedas e aumentos de pressão são informações diferentes.

# %%
A = DP / SIGMA_SENSOR
CANDIDATOS = [n for n in NOS if n not in NOS_BOMBA]          # D03, D04
print(f"Candidatos a sensor: {len(CANDIDATOS)} (92 junções − {len(NOS_BOMBA)} nós de bomba)")

fig, ax = plt.subplots(figsize=(14, 6))
im = ax.imshow(np.clip(A.loc[CANDIDATOS].abs().values, 0, 30), aspect="auto", cmap="magma_r")
ax.set_xticks(range(len(VAZAMENTOS))); ax.set_xticklabels(VAZAMENTOS, rotation=90, fontsize=6)
ax.set_yticks(range(len(CANDIDATOS))); ax.set_yticklabels(CANDIDATOS, fontsize=4)
ax.set_xlabel("vazamento j"); ax.set_ylabel("nó sensor i")
plt.colorbar(im, label="|A_ij| (em σ; saturado em 30)")
ax.set_title("Matriz de sensibilidade |A|")
plt.tight_layout(); plt.savefig(f"{PASTA_FIGURAS}/03_matriz_A.png", dpi=100); plt.show()

# %% [markdown]
# ## 7. Detectabilidade (D09) e análise de sensibilidade a σ
#
# Um sensor **acusa** o vazamento *j* se |A_ij| ≥ 3 (desvio ≥ 3σ). Um vazamento é **detectável** se
# algum candidato o acusa. Vazamentos indetectáveis não podem ser localizados por nenhuma escolha de
# sensores: eles são relatados como limitação física e saem da otimização (D10).
#
# Como σ é uma suposição, mostramos como a detectabilidade muda com σ.

# %%
for s in SIGMAS_TESTE:
    detect = [j for j in VAZAMENTOS if (DP.loc[CANDIDATOS, j].abs() / s).max() >= LIMIAR_DETECCAO]
    print(f"σ = {s:.2f} m: {len(detect):2d}/50 detectáveis | por severidade: "
          f"{SEVERIDADE[detect].value_counts().reindex(['Grande', 'Médio', 'Pequeno']).fillna(0).astype(int).to_dict()}")

DETECTAVEIS = [j for j in VAZAMENTOS if A.loc[CANDIDATOS, j].abs().max() >= LIMIAR_DETECCAO]
INDETECTAVEIS = [j for j in VAZAMENTOS if j not in DETECTAVEIS]
print(f"\nAdotado σ = {SIGMA_SENSOR} m -> {len(DETECTAVEIS)} vazamentos detectáveis.")
print("Indetectáveis:", {j: SEVERIDADE[j] for j in INDETECTAVEIS})

# %% [markdown]
# ## 8. O problema: o mínimo de sensores que detecta e distingue todos os vazamentos (D20)
#
# **Impressão digital.** Com um conjunto S de sensores, o vazamento *j* produz o vetor
# (A_ij, i ∈ S): o quanto cada sensor marca. Dois vazamentos só podem ser diferenciados se as
# impressões digitais forem suficientemente diferentes.
#
# **Distância entre dois vazamentos** (como no exemplo do Net1):
#
# $$d_{i,jk} = (A_{ij} - A_{ik})^2 \qquad D_{jk}(S) = \sum_{i \in S} d_{i,jk}$$
#
# Dizemos que o par é **distinguível** se D_jk ≥ τ = 3² = 9, isto é, se as impressões digitais diferem
# por pelo menos 3σ (D09).
#
# **Detecção como caso particular.** Acrescentamos um cenário fictício **"nulo"** (sem vazamento),
# cuja impressão digital é zero em todos os sensores. Distinguir o vazamento j do nulo é exatamente
# **detectá-lo**: D_j,nulo = Σ_{i∈S} A_ij² ≥ τ, ou seja, a resposta conjunta dos sensores passa de 3σ.
# Assim, uma única regra cobre as duas exigências.
#
# **O problema** (D20):
#
# $$\min_x \sum_i x_i \quad \text{sujeito a} \quad D_{jk}(x) = \sum_i d_{i,jk}\, x_i \;\ge\; \tau \quad \text{para todo par } (j,k)$$
#
# com x_i = 1 se o nó i recebe sensor. Os pares são todos os pares entre os vazamentos detectáveis e o
# nulo. É um problema de "cobertura de testes", da família NP-difícil: o número de combinações cresce
# exponencialmente com o número de candidatos.
#
# **Violação.** Para medir o quanto uma configuração está longe de ser aceitável:
#
# $$V(x) = \sum_{(j,k)} \max\big(0,\; \tau - D_{jk}(x)\big)$$
#
# V(x) = 0 exatamente quando todos os pares são distinguíveis (configuração **viável**).
#
# **Por que só os vazamentos detectáveis (D10).** Vazamentos que nenhum nó enxerga acima de 3σ não podem
# ser distinguidos de nada por nenhuma escolha de sensores; incluí-los tornaria o problema inviável.
# Eles são relatados como limitação física.

# %%
def matriz_d(A_sub, cenarios):
    """Contribuição de cada sensor para separar cada par: d[i, (j,k)] = (A_ij − A_ik)².
    `cenarios` pode incluir "nulo" (impressão digital zero)."""
    X = A_sub.copy()
    if "nulo" in cenarios:
        X["nulo"] = 0.0
    pares = list(combinations(cenarios, 2))
    M = np.stack([(X[a].values - X[b].values) ** 2 for a, b in pares], axis=1)
    return pd.DataFrame(M, index=A_sub.index, columns=pd.MultiIndex.from_tuples(pares))

CENARIOS = DETECTAVEIS + ["nulo"]
d_total = matriz_d(A.loc[CANDIDATOS, DETECTAVEIS], CENARIOS)
D_todos = d_total.sum(axis=0)
print(f"Cenários: {len(CENARIOS)} ({len(DETECTAVEIS)} vazamentos detectáveis + nulo) -> {d_total.shape[1]} pares")
print(f"Com TODOS os {len(CANDIDATOS)} candidatos: {(D_todos >= TAU).mean():.1%} dos pares distinguíveis "
      f"(o problema é viável); par mais difícil: {D_todos.idxmin()} com D = {D_todos.min():.1f}")
print(f"Pares que pelo menos UM sensor sozinho separa (d_i >= τ): {(d_total.max(axis=0) >= TAU).mean():.1%}. "
      "Os demais exigem a soma de vários sensores.")

def violacao(d, sensores):
    """V(x) = Σ_pares max(0, τ − D_jk): zero se e somente se a configuração é viável."""
    if len(sensores) == 0:
        return float(np.maximum(0, TAU - np.zeros(d.shape[1])).sum())
    D = d.loc[list(sensores)].values.sum(axis=0)
    return float(np.maximum(0.0, TAU - D).sum())

def pares_faltando(d, sensores):
    D = d.loc[list(sensores)].values.sum(axis=0) if len(sensores) else np.zeros(d.shape[1])
    return int((D < TAU - 1e-9).sum())

# %% [markdown]
# ## 9. Setorização (D12)
#
# **Ideia.** A rede é longa; sensores longe de um vazamento contribuem pouco. Dividir em setores
# reduz o problema de cada otimização.
#
# **Como.** Agrupamos os nós pelo **padrão de resposta aos vazamentos**: dois nós ficam no mesmo
# setor se "veem" os mesmos vazamentos com intensidades proporcionais. A distância é
# 1 − |cos(ângulo)| entre as linhas normalizadas de A, e o agrupamento é hierárquico por ligação média.
# Implementamos o agrupamento em numpy para deixar o algoritmo explícito.
#
# **Por que não agrupar pela geografia ou pela correlação das pressões normais?** Testes
# exploratórios (D12): a correlação das pressões normais junta 79 nós num bloco só (os tanques acoplam a
# rede), e a distância de tubulação a partir dos tanques gera setores com pior pureza de sinal.

# %%
def agrupamento_hierarquico(Dist, n_grupos):
    """Agrupamento aglomerativo por ligação média (average linkage) sobre uma matriz de distâncias."""
    grupos = [[i] for i in range(len(Dist))]
    while len(grupos) > n_grupos:
        melhor = None
        for a in range(len(grupos)):
            for b in range(a + 1, len(grupos)):
                v = Dist[np.ix_(grupos[a], grupos[b])].mean()
                if melhor is None or v < melhor[0]:
                    melhor = (v, a, b)
        _, a, b = melhor
        grupos[a] += grupos[b]
        del grupos[b]
    rotulo = np.empty(len(Dist), dtype=int)
    for g, membros in enumerate(grupos):
        rotulo[membros] = g
    return rotulo

# Só os candidatos entram no agrupamento: os nós de bomba (D04) têm resposta dominada pelo
# liga/desliga e formariam um grupo próprio artificial.
A_det = A.loc[CANDIDATOS, DETECTAVEIS]
linhas_norm = A_det.div(np.linalg.norm(A_det, axis=1) + 1e-12, axis=0).values
Dist = 1 - np.abs(linhas_norm @ linhas_norm.T)

for n_g in [2, 3, 4, 5]:
    r = pd.Series(agrupamento_hierarquico(Dist, n_g), index=CANDIDATOS)
    print(f"{n_g} grupos -> tamanhos {sorted(r.value_counts().tolist(), reverse=True)}")
GRUPOS4 = pd.Series(agrupamento_hierarquico(Dist, 4), index=CANDIDATOS)
for g in sorted(GRUPOS4.unique()):
    print(f"   grupo {g}: {sorted(GRUPOS4.index[GRUPOS4 == g])}")

# %% [markdown]
# **Leitura da hierarquia.** A divisão estável tem 4 grupos: centro/noroeste (Lake, Tanque 1), sul
# (Tanque 2), zona do Tanque 3 e o ramal do extremo nordeste (nós 15 e 139–149). Os dois últimos são
# **vizinhos na tubulação** (o ramal 139–149 sai do nó 129, na zona do Tanque 3) e, juntos, formam o
# nordeste da rede. O ramal sozinho tem apenas 7 nós e pouquíssimos vazamentos, o que geraria um
# subproblema trivial. Por isso **unimos os dois grupos do nordeste no setor B** (D12). Os setores ficam:
#
# - **A**: centro/noroeste, grupo do nó 40 (Tanque 1);
# - **B**: nordeste, grupos dos nós 20 (Tanque 3) e 15;
# - **C**: sul, grupo do nó 50 (Tanque 2).
#
# Os nós de bomba não recebem sensor e ficam fora dos setores (rótulo "bomba").

# %%
nome = {GRUPOS4[40]: "A", GRUPOS4[20]: "B", GRUPOS4[15]: "B", GRUPOS4[50]: "C"}
assert len(set(nome)) == 4 and set(nome.values()) == {"A", "B", "C"}, "Grupos inesperados — revisar a hierarquia."
SETOR3 = pd.Series({n: nome[GRUPOS4[n]] if n in GRUPOS4.index else "bomba" for n in NOS})
SETOR2 = SETOR3.map(lambda s: s if s == "bomba" else ("B" if s == "B" else "R"))
print("3 setores:", SETOR3.value_counts().to_dict())
print("B / resto:", SETOR2.value_counts().to_dict())

# %% [markdown]
# **Pertença dos vazamentos aos setores (fronteira).** Um vazamento grande afeta muitos nós, inclusive
# de outros setores. Medimos a fração da "energia" do sinal (Σ A_ij²) de cada vazamento que cai em cada
# setor. O vazamento entra em **todo** setor que concentra ≥ 20% do seu sinal. Os vazamentos de
# fronteira aparecem em mais de um setor.
#
# **Pureza** = fração do sinal no setor principal do vazamento: mede o quanto a setorização
# "corta" a rede em partes realmente independentes.

# %%
def pertenca(setor):
    E = A.loc[CANDIDATOS, DETECTAVEIS] ** 2
    frac = pd.DataFrame({s: E.loc[[n for n in CANDIDATOS if setor[n] == s]].sum()
                         for s in sorted(setor.unique()) if s != "bomba"})
    return frac.div(frac.sum(axis=1), axis=0)

FRAC3, FRAC2 = pertenca(SETOR3), pertenca(SETOR2)
for nome_esq, frac in [("3 setores", FRAC3), ("B / resto", FRAC2)]:
    pureza = frac.max(axis=1)
    print(f"{nome_esq}: pureza mediana {pureza.median():.2f} | vazamentos com pureza < 0,7: "
          f"{(pureza < 0.7).sum()}/{len(pureza)} | na fronteira (>=2 setores): "
          f"{((frac >= LIMIAR_FRONTEIRA).sum(axis=1) >= 2).sum()}")
display(FRAC3.round(2).assign(severidade=SEVERIDADE[FRAC3.index]))

# %%
cores_setor = {"A": "#1f77b4", "B": "#2ca02c", "C": "#d62728", "bomba": "black"}
fig, axs = plt.subplots(1, 2, figsize=(20, 10))
desenhar_rede(axs[0], cor_no=[cores_setor[SETOR3[n]] for n in NOS],
              titulo="3 setores (azul A, verde B, vermelho C; preto = bomba)")
desenhar_rede(axs[1], cor_no=[{"B": "#2ca02c", "R": "#999", "bomba": "black"}[SETOR2[n]] for n in NOS],
              titulo="B (verde) / resto (cinza)")
plt.savefig(f"{PASTA_FIGURAS}/04_setores.png", dpi=90, bbox_inches="tight")
plt.show()

# %% [markdown]
# ## 10. Linha de base clássica (D14, D19)
#
# Para saber se o QAOA é útil, precisamos compará-lo com o que um método clássico **barato** consegue.
# Não é um gabarito: é uma heurística sem garantia de ótimo. Ela é usada **só na comparação final**;
# nada aqui alimenta a construção do problema quântico (D17).
#
# **Guloso de cobertura.** A função `F(S) = Σ_pares min(D_jk(S), τ)` ("quanto de cada par já está coberto,
# até o limite τ") é **monótona e submodular**: cada sensor acrescentado ajuda menos quanto mais sensores
# já existem. Para esse tipo de função, o algoritmo guloso (acrescentar sempre o sensor que mais aumenta
# F, até todos os pares atingirem τ) tem garantia de aproximação logarítmica (Wolsey, 1982).
#
# **Enxugamento.** Depois, uma busca local tenta (1) remover sensores sem perder a viabilidade e (2) trocar
# dois sensores por um.

# %%
def guloso_cobertura(d, meta=None, limite=None):
    """Acrescenta sensores maximizando Σ min(D, meta) até cobrir todos os pares (ou atingir `limite`)."""
    meta = TAU if meta is None else meta
    M, nomes = d.values, list(d.index)
    escolhidos, D, trajetoria = [], np.zeros(M.shape[1]), []
    while (D < meta - 1e-9).any() and (limite is None or len(escolhidos) < limite):
        ganho = np.minimum(D + M, meta).sum(axis=1)
        ganho[[nomes.index(n) for n in escolhidos]] = -1
        i = int(np.argmax(ganho))
        if ganho[i] <= np.minimum(D, meta).sum() + 1e-9:
            break                                   # nenhum sensor ajuda mais: inviável
        escolhidos.append(nomes[i]); D += M[i]
        trajetoria.append({"k": len(escolhidos), "sensor": nomes[i],
                           "violacao": float(np.maximum(0, TAU - D).sum()),
                           "pares_faltando": int((D < TAU - 1e-9).sum())})
    return escolhidos, pd.DataFrame(trajetoria)

def enxugar(d, sensores):
    """Busca local: remove sensores redundantes; depois tenta trocar 2 sensores por 1."""
    atual = list(sensores)
    melhorou = True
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
BASELINE_REDE = enxugar(d_total, sel_guloso)
print(f"Guloso: {len(sel_guloso)} sensores -> enxugado: {len(BASELINE_REDE)} sensores "
      f"{sorted(BASELINE_REDE)} ({time.time() - t0:.1f} s)")
print("Viável?", pares_faltando(d_total, BASELINE_REDE) == 0)

fig, ax = plt.subplots(figsize=(8, 4))
ax.plot(traj_guloso.k, traj_guloso.pares_faltando, marker="o")
ax.set_xlabel("nº de sensores (ordem gulosa)"); ax.set_ylabel(f"pares ainda indistinguíveis (de {d_total.shape[1]})")
ax.set_title("Linha de base gulosa: pares que faltam × nº de sensores"); ax.grid(alpha=0.3)
plt.tight_layout(); plt.savefig(f"{PASTA_FIGURAS}/05_guloso.png", dpi=100); plt.show()

# %% [markdown]
# ## 11. Redução do número de candidatos: pool por cobertura redundante (D13, D17, D20)
#
# Cada candidato a sensor será **um qubit**. Com 12 GB de RAM, a simulação de vetor de estado é
# confortável até cerca de `MAX_QUBITS` = 22 qubits (2²² × 16 bytes = 67 MB por vetor, com folga para as
# cópias do Qiskit e para o tempo de otimização). Precisamos escolher 22 dos 88 candidatos.
#
# **Requisito:** a escolha não pode usar a solução do problema (D17). Se o pool fosse montado com a
# resposta, o QAOA só a redescobriria.
#
# **Critério adotado: cobertura redundante.** Rodamos o mesmo guloso da seção 10, mas com uma meta
# **mais exigente**: cada par precisa ser coberto com folga, `D_jk ≥ R · τ` (R = `REDUNDANCIA_POOL` = 2).
# O guloso para quando atinge 22 nós. Interpretação: o pool reúne os nós que, juntos, cobrem cada par
# "duas vezes". Ele contém **várias** formas diferentes de cobrir cada par, e o QAOA escolhe a combinação
# mínima. Diferente do guloso da seção 10, aqui não se procura uma solução mínima, só um conjunto rico de
# candidatos.
#
# **Alternativas testadas (exploração, D17/D20):** "campeões" (os nós que mais vezes estão entre os 3
# melhores separadores de um par) gera um pool viável, mas cuja melhor solução tem 17 sensores; com R = 2,
# o pool contém solução com 13. O pool por cobertura redundante é um **pré-processamento clássico
# heurístico** (método híbrido), e isso é declarado.
#
# **Diagnóstico do pool:** verificamos (1) que o problema continua viável usando só o pool e (2) quantos
# sensores a heurística gulosa precisa dentro do pool. Isso mede a qualidade do pool; não é dado ao QAOA.

# %%
def pool_cobertura_redundante(d, n_max=MAX_QUBITS, R=None):
    R = REDUNDANCIA_POOL if R is None else R
    pool, _ = guloso_cobertura(d, meta=R * TAU, limite=n_max)
    return pool

POOL_REDE = pool_cobertura_redundante(d_total)
d_pool = d_total.loc[POOL_REDE]
print(f"Pool ({len(POOL_REDE)} qubits): {sorted(POOL_REDE)}")
print("Problema viável usando só o pool?", pares_faltando(d_pool, POOL_REDE) == 0)
diag_pool = enxugar(d_pool, guloso_cobertura(d_pool)[0])
print(f"Diagnóstico: a heurística gulosa precisa de {len(diag_pool)} sensores dentro do pool "
      f"(na rede inteira: {len(BASELINE_REDE)}).")

fig, ax = plt.subplots(figsize=(10, 10))
desenhar_rede(ax, cor_no=["tab:orange" if n in POOL_REDE else ("black" if n in NOS_BOMBA else "#ccc") for n in NOS],
              tamanho_no=[90 if n in POOL_REDE else 25 for n in NOS],
              titulo=f"Pool de {len(POOL_REDE)} candidatos (laranja) = qubits do QAOA")
plt.savefig(f"{PASTA_FIGURAS}/06_pool.png", dpi=100, bbox_inches="tight"); plt.show()

# %% [markdown]
# ## 11.1 O pool precisa ser adaptativo? Critério estático, sem gabarito nem adaptação (D24, D25)
#
# O pool da seção 11 é construído pelo **mesmo guloso adaptativo** que resolve o problema final (só com
# meta mais folgada). Isso é uma circularidade fraca (D23, item 5): não usa a resposta, mas usa a mesma
# família de algoritmo que a encontra. A pergunta de D24 é se dá para montar o pool por uma **estatística
# por nó, calculada uma única vez**, sem nenhuma etapa que já "raciocine" sobre cobertura.
#
# **Critério.** Para cada nó *i*, combinamos duas estatísticas calculadas sobre os 88 candidatos inteiros,
# sem olhar o que já foi escolhido:
#
# - **(a) soma**: Σ_pares d_i,jk (quanto o nó contribui, somado sobre os 325 pares);
# - **(b) campeão dos pares difíceis**: frequência com que o nó está entre os `TOP_K_CAMPEAO` melhores
#   separadores (maior d_i,jk) nos pares mais difíceis de separar — o quartil inferior (`QUANTIL_PARES_DIFICEIS`)
#   de D_jk somado sobre os 88 candidatos.
#
# As duas pontuações são normalizadas (min-max) e somadas com peso igual. O **ranking** resultante é fixo;
# o pool é o **prefixo** desse ranking, e o **tamanho** também vem dos dados: o menor prefixo que, usado
# por inteiro, já cobre todos os 325 pares com folga `R · τ` (mesma ideia de folga do pool adaptativo,
# D20). Testamos R ∈ `RS_POOL_ESTATICO` para ver a sensibilidade ao parâmetro.
#
# **Parâmetros do ranking fixados *a priori***: `QUANTIL_PARES_DIFICEIS = 0.25`, `TOP_K_CAMPEAO = 3`.
# Reportamos a tabela inteira para todos os R, não só o melhor caso.
#
# **Qual R usar?** A primeira versão deste experimento escolhia o **menor R da lista testada** — uma
# escolha de conveniência (menor pool), sem checar se esse pool continuava "bom". Testando R mais baixos
# (1,0–1,25) ficou claro que isso falha: o pool fica menor, mas **deixa de conter** a solução de 13
# sensores conhecida (R=1,0–1,25 só acham 14 na ordem padrão das linhas; ver ressalva na seção 11.2).
#
# **O ranking avalia cada nó isoladamente.** A nota de um nó não olha quais outros já estão no pool: mede
# o mérito **individual**, não o quanto ele **completa** os outros. Por isso nós medianos sozinhos, mas
# complementares ao grupo, ficam no fim da lista, e o pool precisa de folga (R) para alcançá-los (D25). Por isso o critério de escolha do R "oficial" aqui é outro: **o menor R, dentro da grade
# testada, cujo diagnóstico (guloso + busca local dentro do pool, sem truncar) recupera o mesmo número de
# sensores da linha de base da rede inteira** (`len(BASELINE_REDE)`, seção 10) — ou seja, o menor R que não
# sacrifica qualidade pelo tamanho.

# %%
def pares_faltando_meta(d, sensores, meta):
    """Como `pares_faltando`, mas com folga `meta` arbitrária (em vez de fixar em TAU)."""
    D = d.loc[list(sensores)].values.sum(axis=0) if len(sensores) else np.zeros(d.shape[1])
    return int((D < meta - 1e-9).sum())

def ranking_estatico_candidatos(d, quantil_dificeis=QUANTIL_PARES_DIFICEIS, top_k=TOP_K_CAMPEAO):
    """Ranking estático por nó: soma da contribuição a todos os pares + frequência como campeão
    (um dos `top_k` melhores separadores) entre os pares mais difíceis (quartil inferior de D_jk)."""
    D_todos_88 = d.sum(axis=0)
    pares_dificeis = D_todos_88.index[D_todos_88 <= D_todos_88.quantile(quantil_dificeis)]
    soma = d.sum(axis=1)
    campeao = pd.Series(0, index=d.index)
    for par in pares_dificeis:
        campeao[d[par].nlargest(top_k).index] += 1
    soma_norm = (soma - soma.min()) / (soma.max() - soma.min())
    campeao_norm = (campeao - campeao.min()) / (campeao.max() - campeao.min() + 1e-12)
    return (soma_norm + campeao_norm).sort_values(ascending=False).index.tolist()

def tamanho_natural_pool(d, ranking, R):
    """Menor prefixo do ranking que cobre todos os pares com folga R*TAU, sem nenhum corte de hardware."""
    for n in range(1, len(ranking) + 1):
        if pares_faltando_meta(d, ranking[:n], R * TAU) == 0:
            return n
    return len(ranking)

RANKING_ESTATICO = ranking_estatico_candidatos(d_total)
print("Top 15 do ranking estático (sem adaptação):", RANKING_ESTATICO[:15])

linhas_pool_estatico = []
for R in RS_POOL_ESTATICO:
    n = tamanho_natural_pool(d_total, RANKING_ESTATICO, R)
    prefixo = RANKING_ESTATICO[:n]
    d_pref = d_total.loc[prefixo]
    sel_estatico = enxugar(d_pref, guloso_cobertura(d_pref, meta=TAU)[0])
    linhas_pool_estatico.append({
        "R": R, "tamanho_natural": n,
        "viavel_truncado_em_22": pares_faltando_meta(d_total, RANKING_ESTATICO[:MAX_QUBITS], TAU) == 0,
        "sensores_dentro_do_pool": len(sel_estatico),
    })
TAB_POOL_ESTATICO = pd.DataFrame(linhas_pool_estatico)
display(TAB_POOL_ESTATICO)

# R "oficial": o menor R, na grade testada, cujo diagnóstico recupera o mesmo nº de sensores da linha de
# base da rede inteira (não o menor R da lista — ver markdown acima). Guardado para análise e para
# notebooks futuros com mais qubits disponíveis; NÃO é usado pelos notebooks 02/03 por padrão, porque já
# nasce maior que MAX_QUBITS = 22 (ver tabela).
candidatos_R = TAB_POOL_ESTATICO[TAB_POOL_ESTATICO.sensores_dentro_do_pool == len(BASELINE_REDE)]
if candidatos_R.empty:
    print(f"\nAVISO: nenhum R testado recuperou os {len(BASELINE_REDE)} sensores da linha de base dentro "
          f"do pool estático; usando o menor R testado ({min(RS_POOL_ESTATICO)}) mesmo assim.")
    R_ESCOLHIDO = min(RS_POOL_ESTATICO)
else:
    R_ESCOLHIDO = candidatos_R.R.min()
N_POOL_ESTATICO = tamanho_natural_pool(d_total, RANKING_ESTATICO, R_ESCOLHIDO)
POOL_ESTATICO = RANKING_ESTATICO[:N_POOL_ESTATICO]
d_pool_estatico = d_total.loc[POOL_ESTATICO]
diag_pool_estatico = enxugar(d_pool_estatico, guloso_cobertura(d_pool_estatico, meta=TAU)[0])
print(f"\nPool estático 'oficial' (R={R_ESCOLHIDO}, escolhido por recuperar a qualidade da linha de base, "
      f"não por ser o menor R testado): {len(POOL_ESTATICO)} nós "
      f"({len(POOL_ESTATICO) - MAX_QUBITS:+d} em relação a MAX_QUBITS). "
      f"Sensores necessários dentro dele: {len(diag_pool_estatico)}.")

# %% [markdown]
# **Leitura.** Em nenhum R testado o critério estático se aproxima de `MAX_QUBITS` = 22 — mesmo o menor
# caso (R = 1,0, 25 nós) fica acima, e truncar o ranking em 22 continua inviável (não cobre todos os
# pares). Isso confirma D24 com código reprodutível (a exploração original não ficou no repositório):
# comprimir a cobertura para poucos nós exige um critério **adaptativo**, que olha o que já foi escolhido;
# uma estatística por nó, isolada, não enxerga a complementaridade entre sensores.
#
# **R pequeno não é de graça.** R = 1,0–1,10 (sem folga ou quase) dá o menor pool (25 nós), mas a melhor
# solução dentro dele tem 14 sensores — perto da resposta conhecida (13), mas não exatamente ela. R = 1,25
# cresce para 30 nós e, na ordem padrão das linhas, continua em 14 (a seção 11.2 mostra que esse pool
# também contém 13, achado em parte das ordens). Só a partir de R = 1,5 o diagnóstico acha os 13: entre
# os 13 estão três nós das posições 29, 31 e 32 do ranking (113, 143, 184), complementares ao grupo,
# que um ranking individual coloca no fim da lista (D25). Ou
# seja: existe um compromisso real entre **tamanho do pool** e **qualidade da melhor solução contida nele**,
# e R pequeno demais sacrifica a segunda pela primeira.
#
# **Achado novo, útil para o artigo:** no R escolhido (o menor que recupera a qualidade da linha de base),
# o guloso dentro do pool estático (sem
# truncar, portanto sem nenhuma dependência do pool adaptativo da seção 11) encontra os mesmos
# **13 sensores** da linha de base da rede inteira. Como esse pool vem de uma estatística que não usa a
# mesma família de algoritmo da resposta final, isso é uma confirmação **independente** (fora do pool
# adaptativo de 22) de que 13 sensores bastam — não prova que 13 é o mínimo absoluto entre os 88
# candidatos (isso continua sendo uma conjectura, D20), mas descarta a hipótese de que "13" fosse um
# artefato do guloso que constrói o pool de 22.
#
# **Limitação que permanece:** mesmo o pool estático escolhido pela qualidade (não pelo menor tamanho
# possível) tem mais nós do que o orçamento de ~22-26 qubits viável em simulação de vetor de estado (D13).
# Rodar o QAOA dentro dele exigiria mais memória/tempo do que os recursos usados neste trabalho (ver
# discussão de GPU/precisão simples como próximos passos) — por isso ele fica registrado como validação
# **clássica**, e não alimenta o QAOA nesta entrega.

# %% [markdown]
# ## 11.2 Ranking por contribuição coletiva dentro do pool estático (D27)
#
# O ranking da seção 11.1 dá nota a cada nó **isoladamente**. Aqui reordenamos os nós do pool estático
# pela sua contribuição **ao grupo**, ainda sem montar nenhuma solução (a nota de todos os nós é calculada
# de uma vez, sem depender de uma escolha anterior — é isso que separa este critério do guloso adaptativo).
#
# **Valor de um conjunto de sensores**: `F(S) = Σ_pares min(D_jk(S), τ)` — quanto de cada par já está
# separado, contando só até o limiar.
#
# - **Shapley (Monte Carlo)**: sorteia uma ordem dos nós, liga-os um a um e anota quanto cada um
#   acrescentou a F; a nota é a média sobre `N_PERMUTACOES_SHAPLEY` ordens. Um nó que repete o que outros
#   já fazem acrescenta pouco na maioria das ordens; um nó que fecha um buraco acrescenta muito.
# - **Insubstituibilidade**: para cada par, a fatia da separação (até τ) que o nó segura, dentre todos os
#   nós do pool; soma sobre os pares. Determinística e sem parâmetros.
#
# O novo pool é o prefixo de cada ranking, com o tamanho decidido pela mesma regra de folga R (seção 11.1).
#
# **O diagnóstico depende da ordem das linhas**: o guloso + busca local desempata pelo primeiro nó da
# tabela, então o mesmo conjunto de nós pode dar 13 ou 14 sensores conforme a ordem. Por isso cada pool é
# testado em `N_ORDENS_DIAGNOSTICO` ordens aleatórias, e reportamos o menor número e a fração de ordens que
# o atinge.

# %%
def valor_cobertura(D):
    return np.minimum(D, TAU).sum()

def shapley_cobertura(d, n_perm, semente):
    M, rng = d.values, np.random.default_rng(semente)
    phi = np.zeros(len(d))
    for _ in range(n_perm):
        D, anterior = np.zeros(M.shape[1]), 0.0
        for i in rng.permutation(len(d)):
            D += M[i]
            atual = valor_cobertura(D)
            phi[i] += atual - anterior
            anterior = atual
    return pd.Series(phi / n_perm, index=d.index)

def insubstituibilidade(d):
    C = np.minimum(d.values, TAU)
    return pd.Series((C / C.sum(axis=0, keepdims=True)).sum(axis=1), index=d.index)

def diagnostico_ordens(d, nos, n_ordens, semente):
    """Sensores achados pelo guloso + busca local em várias ordens das linhas: (mínimo, fração no mínimo)."""
    rng = np.random.default_rng(semente)
    tamanhos = []
    for _ in range(n_ordens):
        dp = d.loc[list(rng.permutation(nos))]
        tamanhos.append(len(enxugar(dp, guloso_cobertura(dp, meta=TAU)[0])))
    tamanhos = np.array(tamanhos)
    return int(tamanhos.min()), float((tamanhos == tamanhos.min()).mean())

t0 = time.time()
SHAPLEY = shapley_cobertura(d_pool_estatico, N_PERMUTACOES_SHAPLEY, SEMENTE)
INSUBST = insubstituibilidade(d_pool_estatico)
RANKINGS_COLETIVOS = {
    "individual (11.1)": POOL_ESTATICO,
    "Shapley": SHAPLEY.sort_values(ascending=False, kind="stable").index.tolist(),
    "insubstituibilidade": INSUBST.sort_values(ascending=False, kind="stable").index.tolist(),
}
print(f"Shapley + insubstituibilidade em {time.time() - t0:.1f} s; "
      f"Σ Shapley = {SHAPLEY.sum():.1f} = F(pool) = {valor_cobertura(d_pool_estatico.values.sum(axis=0)):.1f}")

linhas_coletivo = []
for nome, rk in RANKINGS_COLETIVOS.items():
    for R in RS_POOL_ESTATICO:
        if pares_faltando_meta(d_pool_estatico, rk, R * TAU) > 0:
            continue                                   # nem o pool estático inteiro atinge essa folga
        n = tamanho_natural_pool(d_pool_estatico, rk, R)
        menor, frac = diagnostico_ordens(d_pool_estatico, rk[:n], N_ORDENS_DIAGNOSTICO, SEMENTE)
        linhas_coletivo.append({"ranking": nome, "R": R, "tamanho": n,
                                "sensores (melhor ordem)": menor, "fração de ordens": round(frac, 2)})
TAB_COLETIVO = pd.DataFrame(linhas_coletivo)
display(TAB_COLETIVO)

posicoes = pd.DataFrame({nome: {n: rk.index(n) + 1 for n in POOL_ESTATICO}
                         for nome, rk in RANKINGS_COLETIVOS.items()})
display(posicoes.loc[diag_pool_estatico].sort_values("individual (11.1)"))

# Pool coletivo: o menor prefixo (entre os dois rankings coletivos e as folgas testadas) que contém
# uma solução com no máximo o nº de sensores da linha de base em TODAS as ordens testadas.
ok = TAB_COLETIVO[(TAB_COLETIVO.ranking != "individual (11.1)")
                  & (TAB_COLETIVO["sensores (melhor ordem)"] <= len(BASELINE_REDE))
                  & (TAB_COLETIVO["fração de ordens"] == 1.0)]
if ok.empty:
    POOL_COLETIVO = POOL_ESTATICO
    print("Nenhum ranking coletivo encolheu o pool mantendo a qualidade; mantido o pool estático.")
else:
    escolha = ok.sort_values(["tamanho", "R"]).iloc[0]
    POOL_COLETIVO = RANKINGS_COLETIVOS[escolha.ranking][:int(escolha.tamanho)]
    print(f"Pool coletivo: {len(POOL_COLETIVO)} nós ({escolha.ranking}, R = {escolha.R}); "
          f"fora dele: {sorted(set(POOL_ESTATICO) - set(POOL_COLETIVO))}")
print("Algum ranking cabe em MAX_QUBITS?",
      {nome: pares_faltando_meta(d_pool_estatico, rk[:MAX_QUBITS], TAU) == 0
       for nome, rk in RANKINGS_COLETIVOS.items()})

# %% [markdown]
# **Leitura (D27).** Os dois rankings coletivos concordam entre si e reordenam bastante a lista
# individual: o nó 143, 31º no ranking individual, sobe para 1º–2º. O ganho existe, mas é pequeno: pela
# insubstituibilidade, o pool cai de 32 para **29 nós**, que contêm uma solução de 13 sensores em todas as
# ordens testadas (o de 32 só chega a 13 em parte das ordens). No Shapley, os últimos nós têm notas quase
# empatadas (diferenças menores que o erro do sorteio), então o seu prefixo de 29 muda com a semente. Nenhum ranking, individual ou coletivo, fica viável com 22 nós: qualquer
# prefixo de uma lista fixa precisa de 24 a 27 nós só para separar todos os pares. Para chegar a ~22 sem
# circularidade, uma lista fixa de "melhores nós" não basta.

# %% [markdown]
# ## 11.3 Campeões por par: escolher pelo par, e não por uma lista (D28)
#
# As seções 11.1 e 11.2 ordenam nós numa lista e cortam um prefixo. Aqui o critério olha **cada par
# separadamente**: para cada um dos 325 pares, fica o nó que melhor o separa (maior `d_i,jk`), o
# **campeão** do par. O pool é a lista de todos os nós que foram campeões de pelo menos um par.
#
# - Não há R, limiar, ranking nem sorteio. Cada par é decidido sozinho, sem depender de outra escolha e
#   sem usar a linha de base ou o gabarito, então o critério fica do lado seguro da fronteira de D27.
# - Testamos três "escopos" (quem pode concorrer a campeão): a rede inteira (88 candidatos), o pool
#   estático da seção 11.1 (32) e o pool coletivo da seção 11.2 (29).
# - **Empates**: há nós com notas iguais em alguns pares (há até nós com linhas idênticas, ex.: 217, 219 e
#   225, que se comportam igual em todos os pares). Sem regra explícita, o desempate fica por conta de
#   ruído de ponto flutuante. Notas a menos de `TOL_EMPATE` (relativo) do máximo empatam, e testamos duas
#   regras: ficar só com o empatado de menor número, ou ficar com **todos** os empatados. A regra adotada
#   é "todos": nós empatados são intercambiáveis naquele par, então escolher um deles pelo número seria
#   arbitrário, e nós idênticos às vezes são necessários juntos (D28). Essa escolha foi feita depois de
#   ver que a regra "menor número" deixa pares sem separar; está registrada assim em D28.
# - **Nós obrigatórios**: um nó é obrigatório dentro de um pool se, sem ele, algum par não se separa nem
#   com todos os outros nós do pool juntos. Isso é lógica exata (vale para qualquer solução dentro do
#   pool), então ele pode ser fixado em 1 fora do circuito, sem ocupar qubit.

# %%
def campeoes_por_par(d, nos, todos_empatados=False):
    """Nós que têm a maior nota em pelo menos um par, olhando só `nos`."""
    nos = np.array(nos)
    X = d.loc[nos].values
    empatado = X >= X.max(axis=0) * (1 - TOL_EMPATE)       # (nós x pares): quem está no topo de cada par
    if todos_empatados:
        return sorted(set(nos[np.nonzero(empatado)[0]].tolist()))
    return sorted({int(nos[empatado[:, p]].min()) for p in range(X.shape[1])})

def obrigatorios(d, nos):
    """Nós sem os quais algum par não se separa nem com todo o resto do pool."""
    X = d.loc[list(nos)].values
    total = X.sum(axis=0)
    return [n for n, linha in zip(nos, X) if np.any(total - linha < TAU - 1e-9)]

ESCOPOS_CAMPEOES = {"rede inteira": CANDIDATOS, "pool estático (11.1)": POOL_ESTATICO,
                    "pool coletivo (11.2)": POOL_COLETIVO}
linhas_camp, CAMPEOES = [], {}
for escopo, nos in ESCOPOS_CAMPEOES.items():
    for regra, todos in [("menor número", False), ("todos os empatados", True)]:
        U = campeoes_por_par(d_total, nos, todos_empatados=todos)
        CAMPEOES[(escopo, regra)] = U
        viavel = pares_faltando(d_total, U) == 0
        menor, frac = diagnostico_ordens(d_total, U, N_ORDENS_DIAGNOSTICO, SEMENTE) if viavel else (None, None)
        obr = obrigatorios(d_total, U) if viavel else []
        linhas_camp.append({"escopo": escopo, "empate": regra, "concorrentes": len(nos), "pool": len(U),
                            "viável": viavel, "sensores (melhor ordem)": menor,
                            "fração de ordens": None if frac is None else round(frac, 2),
                            "obrigatórios": obr, "qubits sem obrigatórios": len(U) - len(obr)})
TAB_CAMPEOES = pd.DataFrame(linhas_camp)
display(TAB_CAMPEOES)

POOL_CAMPEOES = CAMPEOES[("rede inteira", "todos os empatados")]   # D28: regra de empate adotada
quantos = pd.Series([int(np.array(CANDIDATOS)[d_total.values[:, p] >= d_total.values[:, p].max() * (1 - TOL_EMPATE)].min())
                     for p in range(d_total.shape[1])]).value_counts()
print(f"Pool de campeões (rede inteira): {len(POOL_CAMPEOES)} nós -> {POOL_CAMPEOES}")
print("Pares vencidos por nó (empate contado para o de menor número):", quantos.to_dict())
print("Em comum com o pool coletivo:", len(set(POOL_CAMPEOES) & set(POOL_COLETIVO)),
      "| só nos campeões:", sorted(set(POOL_CAMPEOES) - set(POOL_COLETIVO)))

# %% [markdown]
# **Leitura (D28).** O critério dos campeões não garante, por construção, que todos os pares fiquem
# separados: um par cujo melhor nó sozinho não chega ao limiar só se separa se outros campeões ajudarem
# por acaso. Com a regra "menor número" isso falha em 1 a 3 pares em todos os escopos. Com "todos os
# empatados", os pools ficam viáveis. Para σ = 0,10 m: rede inteira 32 nós, dentro do estático 27, dentro
# do coletivo 24 (23 qubits sem o obrigatório), todos contendo uma solução de 13 sensores. Quando só
# concorrem nós pré-selecionados, o pool encolhe. A auditoria com o mínimo exato e a comparação com
# σ = 0,04 m ficam no notebook `00b_comparacao_pools_sensor_Net3`, separadas da construção (D17).

# %% [markdown]
# ## 11.4 Poda por regressão: do pool coletivo para `MAX_QUBITS` nós (D29)
#
# O pool coletivo da seção 11.2 (29 nós com σ = 0,10 m) não tem circularidade, mas não cabe em
# `MAX_QUBITS`. Aqui ele é **podado**: alguns nós são descartados, sem fundir nem transformar nenhum.
# A pergunta é quais descartar sem perder a melhor solução que o pool contém.
#
# **Ideia.** A regressão F2 (a mesma do notebook 01, D16) aproxima a violação por uma fórmula quadrática
#
# $$\hat V(x) = c + \sum_i a_i x_i + \sum_{i<j} b_{ij}\, x_i x_j .$$
#
# - `a_i` diz quanto a violação cai quando o nó i recebe sensor (mais negativo = mais útil).
# - `b_ij > 0` diz que i e j juntos ajudam **menos** que a soma dos dois separados: fazem o mesmo trabalho
#   (redundância).
#
# A nota de cada nó é o **efeito marginal** numa configuração típica, em que cada outro nó tem
# chance p de estar ligado (p = fração média de sensores ligados na amostra):
#
# $$g_i = a_i + p \sum_{j} b_{ij}.$$
#
# Um nó com g muito negativo é útil e insubstituível. Um nó com g perto de zero (ou positivo) é útil, mas
# os outros nós do pool já fazem o trabalho dele.
#
# **Passos** (parâmetros fixados antes de rodar, na célula de configuração):
# 1. Separar os nós **obrigatórios** do pool (seção 11.3): sem eles algum par não se separa, então nunca
#    são cortados. Eles também ficam fora da regressão.
# 2. Sortear `N_AMOSTRA_PODA` configurações aleatórias dos nós livres, cada uma com k sorteado em
#    `K_FAIXA_PODA`, e calcular a V verdadeira de cada uma.
# 3. Ajustar a F2 (mínimos quadrados com peso (1 − V/V_max)^`POTENCIA_PESO_F2`) com termos lineares e
#    de par.
# 4. Calcular g e cortar os `len(pool) − MAX_QUBITS` nós livres de **maior** g. O tamanho do corte vem só
#    do limite de qubits, não do resultado. Os obrigatórios continuam no pool como qubits comuns.
#
# **Circularidade (D17).** A amostra é aleatória, a regressão é ajustada uma vez e não monta nenhuma
# solução (ao contrário do pool adaptativo, que escolhe cada nó olhando os já escolhidos). O gabarito e o
# mínimo exato não entram aqui; a auditoria fica separada. O diagnóstico abaixo usa só o guloso, como nas
# seções anteriores. Ressalva herdada de D27: o pool de partida foi escolhido por uma regra que usa a
# linha de base como alvo.
#
# **O que não fazer com g.** A nota mede utilidade **média** em configurações aleatórias. Ela serve para
# apontar nós redundantes (descartáveis), não para garantir que um nó está na solução ótima: fixar em 1 os
# nós de g mais negativo foi testado e perde a solução de 13 (D29).

# %%
def nota_marginal_F2(d, nos, n_amostra, k_faixa, potencia, semente):
    """Ajusta a F2 em configurações aleatórias de `nos` e devolve g_i = a_i + p Σ_j b_ij (Series)."""
    rng = np.random.default_rng(semente)
    n, M = len(nos), d.loc[list(nos)].values
    k_min, k_max = k_faixa[0], min(k_faixa[1], n)
    X = np.zeros((n_amostra, n))
    for linha, k in enumerate(rng.integers(k_min, k_max + 1, size=n_amostra)):
        X[linha, rng.choice(n, k, replace=False)] = 1
    v = np.maximum(0.0, TAU - X @ M).sum(axis=1)                 # V verdadeira de cada configuração
    raiz_w = np.sqrt(np.maximum(1.0 - v / v.max(), 1e-3) ** potencia)
    iu, ju = np.triu_indices(n, k=1)
    F = np.hstack([np.ones((n_amostra, 1)), X, X[:, iu] * X[:, ju]])   # colunas: 1, x_i, x_i x_j
    coef, *_ = np.linalg.lstsq(F * raiz_w[:, None], v * raiz_w, rcond=None)
    a = coef[1:n + 1]
    Bm = np.zeros((n, n))
    Bm[iu, ju] = Bm[ju, iu] = coef[n + 1:]
    return pd.Series(a + X.mean() * Bm.sum(axis=1), index=list(nos))

def podar_por_regressao(d, pool, tamanho_alvo, semente):
    """Corta do pool os nós livres de maior g até sobrarem `tamanho_alvo`. Devolve (pool podado, cortados, g)."""
    obr = obrigatorios(d, pool)
    livres = [n for n in pool if n not in obr]
    corte = len(pool) - tamanho_alvo
    g = nota_marginal_F2(d, livres, N_AMOSTRA_PODA, K_FAIXA_PODA, POTENCIA_PESO_F2, semente)
    cortados = g.sort_values(ascending=False, kind="stable").index[:corte].tolist()
    return [n for n in pool if n not in cortados], sorted(cortados), g

OBRIGATORIOS_COLETIVO = obrigatorios(d_total, POOL_COLETIVO)
if len(POOL_COLETIVO) <= MAX_QUBITS:
    POOL_PODADO, CORTADOS_PODA, NOTA_PODA = list(POOL_COLETIVO), [], None
    TAB_PODA = pd.DataFrame()
    print(f"Pool coletivo já cabe em MAX_QUBITS ({len(POOL_COLETIVO)} nós): nada a podar.")
else:
    print(f"Pool coletivo: {len(POOL_COLETIVO)} nós, obrigatórios {OBRIGATORIOS_COLETIVO}; "
          f"cortar {len(POOL_COLETIVO) - MAX_QUBITS} para chegar a {MAX_QUBITS}.")
    linhas_poda, resultados_poda = [], {}
    for s in range(SEMENTE, SEMENTE + N_SEMENTES_PODA):
        t0 = time.time()
        podado, cortados, g = podar_por_regressao(d_total, POOL_COLETIVO, MAX_QUBITS, s)
        resultados_poda[s] = (podado, cortados, g)
        viavel = pares_faltando(d_total, podado) == 0
        menor, frac = diagnostico_ordens(d_total, podado, N_ORDENS_DIAGNOSTICO, SEMENTE) if viavel else (None, None)
        linhas_poda.append({"semente": s, "oficial": s == SEMENTE, "cortados": cortados, "viável": viavel,
                            "sensores (melhor ordem)": menor,
                            "fração de ordens": None if frac is None else round(frac, 2),
                            "tempo (s)": round(time.time() - t0, 1)})
    TAB_PODA = pd.DataFrame(linhas_poda)
    display(TAB_PODA)
    POOL_PODADO, CORTADOS_PODA, NOTA_PODA = resultados_poda[SEMENTE]
    freq = pd.Series([n for _, c, _ in resultados_poda.values() for n in c]).value_counts()
    print("Quantas sementes cortaram cada nó:", freq.to_dict())
    print(f"Pool podado (semente oficial {SEMENTE}): {len(POOL_PODADO)} nós -> {sorted(POOL_PODADO)}")
    print("Notas g (semente oficial), do mais útil ao menos útil:")
    print(NOTA_PODA.sort_values().round(2).to_dict())

# %% [markdown]
# **Leitura (D29).** Com σ = 0,10 m, a poda corta 7 dos 28 nós livres do pool coletivo, todos do
# aglomerado do sudeste, onde vários nós "veem" os mesmos vazamentos: 229, 237, 239, 241 e 243 saem nas 5
# sementes; os outros 2 cortes saem de 247, 249 e 251, que têm notas quase empatadas (≈ −2,2) e trocam de
# lugar conforme a semente. O pool podado tem exatamente `MAX_QUBITS` nós, contando o obrigatório 113 como
# qubit comum, e o diagnóstico guloso acha 13 sensores em todas as ordens, nas 5 sementes. A auditoria
# com o mínimo exato e a comparação com cortes aleatórios estão em D29, separadas da construção (D17).

# %% [markdown]
# ## 11.5 Complementaridade entre pares difíceis (D33)
#
# O ranking de 11.1 pontua cada nó **isoladamente**, por isso não enxerga **complementaridade**: dois
# sensores medianos que, sozinhos, não separam um par difícil, mas que juntos o separam. Testamos
# acrescentar um terceiro termo com essa informação, calculado sobre **pares de candidatos** — ainda sem
# nenhuma etapa adaptativa/sequencial, então sem reintroduzir a circularidade fraca de D23.
#
# **Termo de complementaridade.** Para um subconjunto de pares de cenários *P* e um par de candidatos
# (i, j):
# $$C_{ij} = \#\{(\ell,\ell') \in P : d_{i,\ell\ell'} < \tau \ \wedge\ d_{j,\ell\ell'} < \tau \ \wedge\
# d_{i,\ell\ell'} + d_{j,\ell\ell'} \ge \tau\}$$
# ou seja, quantos pares de *P* nenhum dos dois cobre sozinho, mas cobrem **juntos**.
#
# **Primeira tentativa (testada e descartada): *P* = todos os 325 pares.** A complementaridade total do
# nó (soma de C_ij sobre os outros 87 candidatos) ficou diluída pelos ~95% de pares "fáceis" (que já têm
# algum separador sozinho, seção 8) e não mudou a conclusão de 11.1: nenhum R chegou perto de 22, e no R
# que recupera a qualidade de 13 sensores o pool ficou **maior** (69 nós, não 32).
#
# **Segunda tentativa (adotada): *P* = só os pares difíceis** — o mesmo quartil inferior de D_jk usado no
# termo "campeão" de 11.1. Restringir a complementaridade a onde ela de fato resolve algo muda o
# resultado, como mostrado abaixo.

# %%
def matriz_complementaridade(d, tau=TAU):
    """C_ij: nº de pares (nas colunas de `d`) que nem i nem j cobrem sozinhos, mas cobrem juntos.
    Estatística de pares, calculada uma única vez -- não depende de nenhum conjunto já selecionado."""
    vals = d.values
    nao_cobre = vals < tau
    n = vals.shape[0]
    comp = np.zeros((n, n))
    for a in range(n):
        juntos = (vals[a][None, :] + vals) >= tau
        nem_um_nem_outro = nao_cobre[a][None, :] & nao_cobre
        comp[a] = (juntos & nem_um_nem_outro).sum(axis=1)
    np.fill_diagonal(comp, 0)
    return pd.DataFrame(comp, index=d.index, columns=d.index)

def ranking_estatico_complementar(d, quantil_dificeis=QUANTIL_PARES_DIFICEIS, top_k=TOP_K_CAMPEAO):
    """Como `ranking_estatico_candidatos` (11.1), acrescentando a complementaridade do nó restrita aos
    pares difíceis (Σ_j C_ij, só nesses pares), normalizada min-max e somada com peso igual aos outros
    dois termos."""
    D_todos_88 = d.sum(axis=0)
    pares_dificeis = D_todos_88.index[D_todos_88 <= D_todos_88.quantile(quantil_dificeis)]
    soma = d.sum(axis=1)
    campeao = pd.Series(0, index=d.index)
    for par in pares_dificeis:
        campeao[d[par].nlargest(top_k).index] += 1
    complementaridade = matriz_complementaridade(d[pares_dificeis]).sum(axis=1)
    soma_norm = (soma - soma.min()) / (soma.max() - soma.min())
    campeao_norm = (campeao - campeao.min()) / (campeao.max() - campeao.min() + 1e-12)
    compl_norm = (complementaridade - complementaridade.min()) / \
        (complementaridade.max() - complementaridade.min() + 1e-12)
    return (soma_norm + campeao_norm + compl_norm).sort_values(ascending=False).index.tolist()

RANKING_COMPLEMENTAR = ranking_estatico_complementar(d_total)
POOL_ESTATICO_COMPLEMENTAR = sorted(RANKING_COMPLEMENTAR[:MAX_QUBITS])
d_pool_estatico_complementar = d_total.loc[POOL_ESTATICO_COMPLEMENTAR]
viavel_compl_22 = pares_faltando(d_total, POOL_ESTATICO_COMPLEMENTAR) == 0
diag_pool_estatico_complementar = enxugar(
    d_pool_estatico_complementar, guloso_cobertura(d_pool_estatico_complementar, meta=TAU)[0])
print(f"Pool estático com complementaridade ({len(POOL_ESTATICO_COMPLEMENTAR)} nós): "
      f"{POOL_ESTATICO_COMPLEMENTAR}")
print(f"Viável truncado em {MAX_QUBITS}? {viavel_compl_22}. "
      f"Sensores necessários dentro dele: {len(diag_pool_estatico_complementar)}.")
print(f"Interseção com o pool adaptativo: "
      f"{len(set(POOL_ESTATICO_COMPLEMENTAR) & set(POOL_REDE))}/{MAX_QUBITS}")

# %% [markdown]
# **Leitura.** Diferente do ranking de 11.1 (que nunca chega perto de 22 nós), o **top-22 deste ranking
# cobre os 325 pares** (`pares_faltando = 0`) — pela primeira vez um critério estático (sem etapa
# adaptativa/sequencial) cabe no orçamento de qubits. Dentro dele, o guloso + busca local precisa de
# **14 sensores**, um a mais que o gabarito de 13 da rede inteira (seção 10) — uma diferença pequena
# frente aos 32-85 nós que o critério de 11.1 exigia para reproduzir exatamente 13.
#
# **Por que restringir aos pares difíceis importa.** Complementaridade calculada sobre todos os 325 pares
# fica diluída pelos ~95% de pares que já têm algum separador sozinho (seção 8, D09) — a maior parte do
# termo vira ruído. Restringir ao quartil mais difícil (o mesmo subconjunto do termo "campeão") concentra
# o sinal exatamente onde a complementaridade resolve algo que a sensibilidade isolada não resolve.
#
# **O que isso muda na leitura de D24/D25.** A conclusão de que "a circularidade fraca do pool adaptativo
# não é evitável dentro de ~22 qubits" precisa ser atenuada: um critério **pairwise** (ainda não-sequencial
# e sem compartilhar a família de algoritmo do guloso adaptativo) **consegue** caber em 22 qubits, com um
# custo pequeno de qualidade (14 em vez de 13 sensores). Isso não é mais circular que o critério de 11.1 —
# continua sendo uma estatística calculada uma única vez, sem olhar o que já foi escolhido — mas é mais
# caro (O(n²) em vez de O(n)) e tem mais um grau de liberdade de implementação (qual subconjunto de pares
# entra na complementaridade). Este pool fica registrado como alternativa
# (`FONTE_POOL = "estatico_complementar"` no notebook 01); não substitui o pool adaptativo por padrão
# nesta entrega, porque trocar o pool mudaria todos os resultados de QAOA das seções 7–9 e exigiria
# rerodar os notebooks 02/03.

# %% [markdown]
# ## 12. E a setorização? (D12, D20)
#
# Com o objetivo "mínimo de sensores", avaliamos se resolver cada setor separadamente e unir as
# soluções funciona. Cada vazamento é atribuído ao setor onde o seu sinal é maior (dono). Em cada setor,
# exigimos detectar e distinguir os vazamentos do setor usando só sensores do setor, **nos pares que os
# sensores do setor conseguem separar** (pares inalcançáveis ficam para depois). Em seguida verificamos a
# união na rede inteira e, se faltar algum par, completamos com o guloso ("reparo").

# %%
E = A.loc[CANDIDATOS, DETECTAVEIS] ** 2
linhas_setor = []
for nome_est, setor in [("3 setores", SETOR3), ("B / resto", SETOR2)]:
    secs = [s for s in sorted(setor.unique()) if s != "bomba"]
    frac = pd.DataFrame({s: E.loc[[n for n in CANDIDATOS if setor[n] == s]].sum() for s in secs})
    dono = frac.idxmax(axis=1)
    uniao = []
    for s in secs:
        cand_s = [n for n in CANDIDATOS if setor[n] == s]
        vaz_s = list(dono.index[dono == s])
        d_s = matriz_d(A.loc[cand_s, vaz_s], vaz_s + ["nulo"])
        alcancaveis = d_s.sum(axis=0) >= TAU          # pares que os sensores do setor conseguem separar
        viavel_s = bool(alcancaveis.all())
        d_s = d_s.loc[:, alcancaveis]                 # os demais ficam para o reparo global
        sel = enxugar(d_s, guloso_cobertura(d_s)[0])
        uniao += sel
        linhas_setor.append({"estrategia": nome_est, "setor": s, "candidatos": len(cand_s), "vazamentos": len(vaz_s),
                             "viavel_no_setor": viavel_s, "pares_inalcancaveis_no_setor": int((~alcancaveis).sum()),
                             "sensores": len(sel)})
    falta = pares_faltando(d_total, uniao)
    D = d_total.loc[uniao].values.sum(axis=0)
    reparo = []
    while (D < TAU - 1e-9).any():
        ganho = np.minimum(D + d_total.values, TAU).sum(axis=1)
        for n in uniao + reparo:
            ganho[CANDIDATOS.index(n)] = -1
        i = int(np.argmax(ganho)); reparo.append(CANDIDATOS[i]); D += d_total.values[i]
    linhas_setor.append({"estrategia": nome_est, "setor": "UNIÃO", "candidatos": len(CANDIDATOS),
                         "vazamentos": len(DETECTAVEIS), "viavel_no_setor": falta == 0,
                         "sensores": len(uniao) + len(reparo), "pares_faltando_antes_do_reparo": falta,
                         "reparo": len(reparo)})
TAB_SETORES = pd.DataFrame(linhas_setor)
display(TAB_SETORES)
print(f"Rede inteira (linha de base): {len(BASELINE_REDE)} sensores.")

# %% [markdown]
# **Leitura.** Quando o objetivo é o mínimo de sensores, a setorização **custa sensores**: os
# vazamentos de fronteira e os pares formados por vazamentos de setores diferentes dependem de sensores
# de outros setores, e um setor pode nem ser viável sozinho. Por isso os notebooks de QAOA trabalham com
# a **rede inteira** (com o pool da seção 11), e a setorização fica registrada como alternativa avaliada e
# descartada para este objetivo (D12, D20).

# %% [markdown]
# ## 13. Salvar resultados para os notebooks do QAOA

# %%
saida = {
    "parametros": {k: v for k, v in globals().items() if k.isupper() and isinstance(v, (int, float, list, str))},
    "A": A, "DP": DP, "severidade": SEVERIDADE, "episodios": episodios,
    "detectaveis": DETECTAVEIS, "indetectaveis": INDETECTAVEIS, "contaminados": CONTAMINADO,
    "candidatos": CANDIDATOS, "cenarios": CENARIOS, "d_total": d_total,
    "pool": POOL_REDE, "d_pool": d_pool,
    "pool_estatico": POOL_ESTATICO, "d_pool_estatico": d_pool_estatico,
    "tabela_pool_estatico": TAB_POOL_ESTATICO, "diagnostico_pool_estatico": diag_pool_estatico,
    "shapley_pool_estatico": SHAPLEY, "insubstituibilidade_pool_estatico": INSUBST,
    "tabela_pool_coletivo": TAB_COLETIVO, "pool_coletivo": POOL_COLETIVO,
    "tabela_campeoes": TAB_CAMPEOES, "campeoes": CAMPEOES, "pool_campeoes": POOL_CAMPEOES,
    "pool_podado": POOL_PODADO, "cortados_poda": CORTADOS_PODA, "nota_poda": NOTA_PODA, "tabela_poda": TAB_PODA,
    "pool_estatico_complementar": POOL_ESTATICO_COMPLEMENTAR,
    "d_pool_estatico_complementar": d_pool_estatico_complementar,
    "diagnostico_pool_estatico_complementar": diag_pool_estatico_complementar,
    "baseline_rede": BASELINE_REDE, "baseline_trajetoria": traj_guloso, "diagnostico_pool": diag_pool,
    "setor3": SETOR3, "setor2": SETOR2, "tabela_setores": TAB_SETORES,
    "coord": COORD, "ligacoes": LIGACOES,
}
caminho_saida = os.path.join(PASTA_SAIDAS, "base_net3.pkl")
with open(caminho_saida, "wb") as f:
    pickle.dump(saida, f)
print("Salvo em", caminho_saida)
