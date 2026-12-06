# %% [markdown]
# # Notebook 03 — QAOA, Opção B: preço por sensor (mixer R_X, todos os k ao mesmo tempo)
#
# **Pergunta.** Se cada sensor tem um custo e cada par de vazamentos indistinguível também, o QAOA
# consegue **decidir sozinho quantos sensores usar** e encontrar configurações viáveis com poucos sensores?
# (D18-B, D20)
#
# **Função de custo:**
#
# $$H_P(x) = \sum_i x_i + P\cdot\frac{\hat V(x)}{\tau}$$
#
# - Σx_i: número de sensores (cada um custa 1).
# - V̂: aproximação quadrática (F2, com termos lineares, calibrada; notebook 01) da violação.
# - P: preço de um "par-equivalente" indistinguível (τ de distância faltando), em unidades de sensor.
#   P pequeno → economizar sensores importa mais; P grande → distinguir tudo importa mais.
#
# **Diferenças em relação à Opção A:**
# - Não há restrição de k: o estado inicial é |+⟩^⊗22 (todas as 2²² configurações, com qualquer número de
#   sensores) e o mixer é o **R_X padrão** (o protótipo descartado no exemplo do Net1, que aqui é
#   exatamente o desejado, porque o número de sensores deve variar).
# - Varre-se P em vez de k.
#
# **Sem gabarito (D17, D19):** avaliação por amostragem com a violação verdadeira; linha de base com o mesmo
# orçamento = sortear configurações uniformemente (equivale ao QAOA com p = 0).

#
# **Cenário de sensor (D26).** Os preços P ∈ {1, 2, 4} foram calibrados no cenário principal (325 pares,
# mínimo conhecido de 13 sensores). No cenário "melhor" (528 pares, 16 sensores) eles levam o QAOA a k ≈ 12–13,
# abaixo do mínimo viável; recalibrar P para esse cenário está pendente (DECISOES.md).
#
# **Fonte do pool (D25, D29).** `FONTE_POOL` escolhe o pool de 22 qubits: "adaptativo" (padrão, D20) ou
# "podado" (pool coletivo de D27 podado pela regressão F2, sem circularidade, D29). Fontes diferentes da
# padrão gravam em `saidas/pool_<fonte>/`. Os textos de leitura abaixo descrevem o pool adaptativo; os
# números do pool podado estão em D29 e nos logs de `saidas/pool_podado/`.
# **Preços P (D30).** Além de {1, 2, 4}, `PRECOS_EXTRA` = {8, 16} (varredura ampliada: no pool podado a
# calibração a priori do notebook 01 não selecionou nenhum P). Com `REAPROVEITAR`, as amostras de (P, p) já
# gravadas nesta pasta são reusadas. A tabela `ORCAMENTO` compara o QAOA somado com um sorteio uniforme do
# mesmo total de shots.
#
# A seção 5 lista as configurações viáveis medidas e os nós de cada uma, e o `qaoa_opcao_B.pkl` guarda
# todas as amostras (`amostras`, `amostras_uniforme`) e a tabela das viáveis (`configs_viaveis`).

# %%
import os, sys, pickle, time
from itertools import combinations
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
try:
    from IPython.display import display
except ImportError:
    display = print
    matplotlib.use("Agg")

from qiskit import QuantumCircuit, transpile
from qiskit.circuit import ParameterVector
from qiskit_aer import AerSimulator
from scipy.optimize import minimize

EM_COLAB = "google.colab" in sys.modules
if EM_COLAB:
    from google.colab import drive
    drive.mount("/content/drive")
    PASTA_PROJETO = "/content/drive/MyDrive/trab_final_net3"
else:
    PASTA_PROJETO = os.path.abspath("..") if os.path.basename(os.getcwd()) == "notebooks" else os.getcwd()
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
# ---------------- Fonte do pool (ver DECISOES.md, D25 e D29) ----------------
# "adaptativo" (padrão): pool de 22 de D20, saídas em PASTA_SAIDAS (comportamento original).
# Outras fontes ("estatico", "podado") gravam qubos.pkl, os resultados do QAOA e as figuras numa subpasta
# pool_<fonte>/, para não sobrescrever os resultados do pool adaptativo. Os notebooks 01–03 precisam usar a
# mesma fonte; pode ser trocada aqui ou pela variável de ambiente FONTE_POOL.
FONTE_POOL = os.environ.get("FONTE_POOL", "adaptativo")
PASTA_POOL = PASTA_SAIDAS if FONTE_POOL == "adaptativo" else os.path.join(PASTA_SAIDAS, f"pool_{FONTE_POOL}")
PASTA_FIGURAS = os.path.join(PASTA_POOL, "figuras")
os.makedirs(PASTA_FIGURAS, exist_ok=True)

with open(os.path.join(PASTA_POOL, "qubos.pkl"), "rb") as f:
    QB = pickle.load(f)
with open(os.path.join(PASTA_SAIDAS, "base_net3.pkl"), "rb") as f:
    BASE = pickle.load(f)
POOL, M, TAU = QB["pool"], QB["M"], QB["tau"]
assert QB["parametros"].get("FONTE_POOL", "adaptativo") == FONTE_POOL, "qubos.pkl é de outra fonte de pool (D29)"
print(f"FONTE_POOL = {FONTE_POOL!r} -> {len(POOL)} qubits: {POOL}")

assert BASE["parametros"].get("CENARIO_SENSOR", "bom") == CENARIO_SENSOR, "base_net3.pkl é de outro cenário de sensor (D26)"
K_BASE = len(BASE["baseline_rede"])   # D26: nº de sensores do guloso clássico (13 com σ = 0,10 m); centra as faixas de k
print(f"Cenário de sensor: {CENARIO_SENSOR} (σ = {BASE['parametros']['SIGMA_SENSOR']} m) | guloso: {K_BASE} sensores")
N = len(POOL)

# ---------------- Parâmetros (ver DECISOES.md, D18 e D20) ----------------
FORMULACAO = "F2 regressão topo"   # D16
PRECOS_PADRAO = [1.0, 2.0, 4.0]    # D18-B: preços P (pool adaptativo, notebook 01: P=1 → k≈10; P=2 → k≈13; P=4 → k≈14)
P_CALIBRADO = QB["parametros"].get("P_CALIBRADO")   # D30: calibrado no notebook 01 pela amostragem (None se não houver)
PRECOS_EXTRA = [8.0, 16.0]         # D30: varredura ampliada (P maiores: o sensor "pesa" menos que a violação)
PRECOS = sorted(set(PRECOS_PADRAO + PRECOS_EXTRA + ([P_CALIBRADO] if P_CALIBRADO is not None else [])))
REAPROVEITAR = True                # D30: reusa as amostras de (P, p) já gravadas em qaoa_opcao_B.pkl desta pasta
print(f"Preços P: {PRECOS} (P calibrado no notebook 01: {P_CALIBRADO})")
P_MAX = 2                          # nº máximo de camadas
SHOTS = 2000
GRADE = 8
MAXITER = 80
SEMENTE = 42
rng = np.random.default_rng(SEMENTE)
SIM = AerSimulator(method="statevector")

IDX = np.arange(2 ** N, dtype=np.uint32)
BITS = [((IDX >> i) & 1).astype(np.int8) for i in range(N)]
PESO = np.sum(BITS, axis=0)

# %% [markdown]
# ## 1. Hamiltoniano de custo para um preço P
#
# A F2 da Opção B tem a forma `S(x) = c + Σ a_i x_i + Σ B_ij x_i x_j`, e a calibração do notebook 01
# (V ≈ α·S + β) a coloca na escala da violação. Então
#
# $$H_P(x) = \sum_i x_i + \frac{P}{\tau}(\alpha S(x) + \beta)$$
#
# tem termo linear `1 + (Pα/τ) a_i` e termo quadrático `(Pα/τ) B_ij`; as constantes não importam. Depois
# convertemos para Ising e normalizamos, como na Opção A (D21).

# %%
def ising_de_P(P):
    c, a, B = QB["opcao_B"][FORMULACAO]
    alfa, beta = QB["calibracao_B"][FORMULACAO]
    lin = 1.0 + (P * alfa / TAU) * a
    quad = (P * alfa / TAU) * np.triu(B, k=1)
    Q = quad.copy(); Q[np.diag_indices(N)] = lin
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
# ## 2. Circuito: |+⟩^⊗n, custo e mixer R_X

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

def estado_final(circ, params, valores):
    return np.asarray(SIM.run(circ.assign_parameters(dict(zip(params, valores)))).result().get_statevector())

def energia(circ, params, E, valores):
    return float((np.abs(estado_final(circ, params, valores)) ** 2) @ E)

def interp(angulos):
    p = len(angulos); novo = np.zeros(p + 1)
    for i in range(p + 1):
        esq = angulos[i - 1] if i - 1 >= 0 else 0.0
        dir_ = angulos[i] if i < p else 0.0
        novo[i] = (i / p) * esq + ((p - i) / p) * dir_
    return novo

def otimizar_P(P):
    h, J = ising_de_P(P)
    E = diagonal_energia(h, J)
    res, t0 = {}, time.time()
    circ, params = circuito_qaoa(h, J, 1)
    grade = np.linspace(np.pi / GRADE, np.pi, GRADE)
    melhor = min(((energia(circ, params, E, [g, b]), g, b) for g in grade for b in grade))
    x0 = np.array(melhor[1:])
    for p in range(1, P_MAX + 1):
        if p > 1:
            circ, params = circuito_qaoa(h, J, p)
            x0 = np.concatenate([interp(res[p - 1]["angulos"][: p - 1]), interp(res[p - 1]["angulos"][p - 1:])])
        r = minimize(lambda v: energia(circ, params, E, v), x0, method="COBYLA",
                     options={"maxiter": MAXITER, "rhobeg": 0.2})
        prob = np.abs(estado_final(circ, params, r.x)) ** 2
        res[p] = {"angulos": r.x, "energia": r.fun, "prob": prob, "energia_uniforme": float(E.mean())}
        print(f"   P={P} p={p}: energia {r.fun:+.4f} (uniforme {E.mean():+.4f}) | {r.nfev} avaliações | "
              f"{time.time() - t0:.0f} s | k esperado {prob @ PESO:.2f}")
    return res

# %% [markdown]
# ## 3. Amostragem e avaliação com a violação verdadeira

# %%
def V_verdadeira_bits(indices):
    X = np.stack([((indices >> i) & 1) for i in range(N)], axis=1).astype(float)
    return np.maximum(0.0, TAU - X @ M).sum(axis=1)

def resumo(indices):
    V = V_verdadeira_bits(indices)
    k = PESO[indices]
    viav = V <= 1e-9
    return {"k_mediano": float(np.median(k)), "shots_viaveis": int(viav.sum()),
            "menor_k_viavel": int(k[viav].min()) if viav.any() else None,
            "V_mediana": float(np.median(V)), "_k": k, "_V": V, "_idx": indices}

# D30: amostras de execuções anteriores (mesma pasta, mesma fonte de pool) são reaproveitadas, para não
# rodar de novo os P já simulados. A tabela é recalculada a partir das próprias amostras (determinístico).
ANTERIOR = {}
caminho_anterior = os.path.join(PASTA_POOL, "qaoa_opcao_B.pkl")
if REAPROVEITAR and os.path.exists(caminho_anterior):
    with open(caminho_anterior, "rb") as f:
        _ant = pickle.load(f)
    if _ant.get("pool") == POOL and "amostras" in _ant:
        ANTERIOR = _ant
        print(f"Reaproveitando {sorted(_ant['amostras'])} de {caminho_anterior}")

TABELA, DETALHE = [], {}
if "amostras_uniforme" in ANTERIOR:
    base = resumo(ANTERIOR["amostras_uniforme"])                     # sorteio uniforme = p = 0 (reaproveitado)
else:
    base = resumo(rng.integers(0, 2 ** N, SHOTS).astype(np.uint32))  # sorteio uniforme = p = 0
for P in PRECOS:
    if ANTERIOR and all((P, p) in ANTERIOR["amostras"] for p in range(1, P_MAX + 1)):
        amostras_P = {p: ANTERIOR["amostras"][(P, p)] for p in range(1, P_MAX + 1)}
        print(f"   P={P}: amostras reaproveitadas")
    else:
        res = otimizar_P(P)
        amostras_P = {p: rng.choice(2 ** N, SHOTS, p=r["prob"] / r["prob"].sum()).astype(np.uint32)
                      for p, r in res.items()}
    for p, idx in amostras_P.items():
        s = resumo(idx)
        DETALHE[(P, p)] = s
        TABELA.append({"P": P, "p": p, "k_mediano": s["k_mediano"], "shots_viaveis": s["shots_viaveis"],
                       "menor_k_viavel": s["menor_k_viavel"], "V_mediana": round(s["V_mediana"], 2)})
TABELA.append({"P": "uniforme (p=0)", "p": 0, "k_mediano": base["k_mediano"], "shots_viaveis": base["shots_viaveis"],
               "menor_k_viavel": base["menor_k_viavel"], "V_mediana": round(base["V_mediana"], 2)})
TAB = pd.DataFrame(TABELA)
pd.set_option("display.width", 200)
display(TAB)

# %% [markdown]
# ## 4. Fronteira custo × qualidade
#
# Cada ponto é uma amostra do QAOA: eixo x = nº de sensores, eixo y = violação verdadeira. As amostras
# viáveis (V = 0) com menos sensores são as melhores respostas.

# %%
fig, ax = plt.subplots(figsize=(9, 5))
for (P, p), s in DETALHE.items():
    if p == P_MAX:
        ax.scatter(s["_k"] + rng.uniform(-0.2, 0.2, len(s["_k"])), s["_V"], s=6, alpha=0.4, label=f"QAOA P={P}")
ax.scatter(base["_k"] + rng.uniform(-0.2, 0.2, len(base["_k"])), base["_V"], s=6, alpha=0.2, c="gray", label="uniforme")
ax.axvline(len(BASE["baseline_rede"]), ls="--", c="k", label=f"guloso clássico ({K_BASE})")
ax.set_xlabel("nº de sensores na amostra"); ax.set_ylabel("violação verdadeira V"); ax.set_yscale("symlog")
ax.legend(); ax.grid(alpha=0.3); ax.set_title(f"Opção B: amostras do QAOA (p={P_MAX})")
plt.tight_layout(); plt.savefig(f"{PASTA_FIGURAS}/30_qaoa_opcao_B.png", dpi=100); plt.show()

# %% [markdown]
# ## 5. Quais nós o QAOA escolheu
#
# O QAOA não devolve um único conjunto: ele devolve uma distribuição, e cada shot é uma configuração.
# Aqui listamos as configurações **viáveis** medidas (V = 0), com o nó de cada qubit (qubit i = `POOL[i]`,
# ordem little-endian do Qiskit), quantos shots caíram em cada uma e em quais (P, p) apareceram. A
# frequência de cada nó é contada nas configurações viáveis com o menor k encontrado.

# %%
def nos_da_config(indice):
    return [POOL[i] for i in range(N) if (int(indice) >> i) & 1]

linhas_cfg = []
for (P, p), s in DETALHE.items():
    viav = s["_V"] <= 1e-9
    idx, cont = np.unique(s["_idx"][viav], return_counts=True)
    for i, c in zip(idx, cont):
        linhas_cfg.append({"P": P, "p": p, "indice": int(i), "k": int(PESO[i]), "shots": int(c),
                           "nos": tuple(sorted(nos_da_config(i)))})
CONFIGS_VIAVEIS = pd.DataFrame(linhas_cfg, columns=["P", "p", "indice", "k", "shots", "nos"])
if CONFIGS_VIAVEIS.empty:
    print("Nenhuma configuração viável medida.")
else:
    por_config = (CONFIGS_VIAVEIS.groupby(["k", "nos"])
                  .agg(shots=("shots", "sum"), execucoes=("P", lambda c: len(c)))
                  .reset_index().sort_values(["k", "shots"], ascending=[True, False]))
    k_min = int(por_config.k.min())
    print(f"Configurações viáveis distintas medidas: {len(por_config)} | menor k: {k_min}")
    with pd.option_context("display.max_colwidth", 200):
        display(por_config[por_config.k <= k_min + 1].head(20))
    menores = CONFIGS_VIAVEIS[CONFIGS_VIAVEIS.k == k_min]
    freq_nos = pd.Series({n: int(menores.shots[menores.nos.apply(lambda t: n in t)].sum()) for n in POOL})
    print(f"Shots viáveis com k = {k_min} em que cada nó aparece (de {int(menores.shots.sum())}):")
    print(freq_nos.sort_values(ascending=False).to_dict())

# %% [markdown]
# ### Comparação com o acaso usando o mesmo orçamento total (D30)
#
# Varrer vários P e ficar com a menor configuração viável encontrada é válido (o critério é a violação
# verdadeira, D19), mas custa mais shots. A comparação justa é com um sorteio uniforme do **mesmo número
# total** de configurações: todas as execuções (P, p) somadas.

# %%
total_shots = SHOTS * len(DETALHE)
rng_orc = np.random.default_rng(SEMENTE + 1)
uniforme_total = resumo(rng_orc.integers(0, 2 ** N, total_shots).astype(np.uint32))
todas = np.concatenate([s["_idx"] for s in DETALHE.values()])
qaoa_total = resumo(todas)
ORCAMENTO = pd.DataFrame([
    {"amostra": f"QAOA, todas as {len(DETALHE)} execuções (P, p)", "shots": total_shots,
     "shots_viaveis": qaoa_total["shots_viaveis"], "menor_k_viavel": qaoa_total["menor_k_viavel"],
     "viaveis_com_menor_k": int(((qaoa_total["_V"] <= 1e-9) & (qaoa_total["_k"] == qaoa_total["menor_k_viavel"])).sum())
                            if qaoa_total["menor_k_viavel"] is not None else 0},
    {"amostra": "sorteio uniforme, mesmo total", "shots": total_shots,
     "shots_viaveis": uniforme_total["shots_viaveis"], "menor_k_viavel": uniforme_total["menor_k_viavel"],
     "viaveis_com_menor_k": int(((uniforme_total["_V"] <= 1e-9) & (uniforme_total["_k"] == uniforme_total["menor_k_viavel"])).sum())
                            if uniforme_total["menor_k_viavel"] is not None else 0},
])
display(ORCAMENTO)

# %%
with open(os.path.join(PASTA_POOL, "qaoa_opcao_B.pkl"), "wb") as f:
    pickle.dump({"tabela": TAB, "pool": POOL, "configs_viaveis": CONFIGS_VIAVEIS,
                 "amostras": {chave: s["_idx"] for chave, s in DETALHE.items()},
                 "amostras_uniforme": base["_idx"], "orcamento": ORCAMENTO}, f)
print(f"Salvo em {os.path.join(PASTA_POOL, 'qaoa_opcao_B.pkl')}")
