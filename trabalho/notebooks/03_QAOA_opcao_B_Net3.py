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

with open(os.path.join(PASTA_SAIDAS, "qubos.pkl"), "rb") as f:
    QB = pickle.load(f)
with open(os.path.join(PASTA_SAIDAS, "base_net3.pkl"), "rb") as f:
    BASE = pickle.load(f)
POOL, M, TAU = QB["pool"], QB["M"], QB["tau"]

assert BASE["parametros"].get("CENARIO_SENSOR", "bom") == CENARIO_SENSOR, "base_net3.pkl é de outro cenário de sensor (D26)"
K_BASE = len(BASE["baseline_rede"])   # D26: nº de sensores do guloso clássico (13 com σ = 0,10 m); centra as faixas de k
print(f"Cenário de sensor: {CENARIO_SENSOR} (σ = {BASE['parametros']['SIGMA_SENSOR']} m) | guloso: {K_BASE} sensores")
N = len(POOL)

# ---------------- Parâmetros (ver DECISOES.md, D18 e D20) ----------------
FORMULACAO = "F2 regressão topo"   # D16
PRECOS = [1.0, 2.0, 4.0]           # D18-B: preços P (notebook 01: P=1 → k≈10; P=2 → k≈13; P=4 → k≈14)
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

TABELA, DETALHE = [], {}
base = resumo(rng.integers(0, 2 ** N, SHOTS).astype(np.uint32))     # sorteio uniforme = p = 0
for P in PRECOS:
    res = otimizar_P(P)
    for p, r in res.items():
        s = resumo(rng.choice(2 ** N, SHOTS, p=r["prob"] / r["prob"].sum()).astype(np.uint32))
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

# %%
with open(os.path.join(PASTA_SAIDAS, "qaoa_opcao_B.pkl"), "wb") as f:
    pickle.dump({"tabela": TAB}, f)
print("Salvo em saidas/qaoa_opcao_B.pkl")
