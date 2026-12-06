# %% [markdown]
# # Notebook 02 — QAOA, Opção A: k crescente (mixer XY)
#
# **Pergunta.** Qual é o menor número de sensores k para o qual o QAOA encontra uma configuração que
# detecta e distingue todos os vazamentos detectáveis (violação V = 0)? (D18-A, D20)
#
# **Como.** Para cada k de uma faixa:
# 1. Hamiltoniano de custo = QUBO F2 do notebook 01 (aproximação da violação para k sensores).
# 2. Estado inicial = superposição uniforme de todas as configurações com exatamente k sensores (estado
#    de Dicke).
# 3. Camadas QAOA: operador de custo e **mixer XY**, que troca sensores de lugar sem mudar a quantidade.
# 4. Otimização clássica dos ângulos (γ, β) minimizando a energia esperada.
# 5. **Amostragem** (shots) do estado final e avaliação de cada configuração amostrada com a violação
#    **verdadeira** (D19).
#
# **Cenário de sensor (D26).** A faixa de k é centrada no guloso do notebook 00 (`K_BASE`): k = 11–14 no
# cenário principal (σ = 0,10 m, guloso com 13) e k = 14–17 no cenário "melhor" (σ = 0,04 m, guloso com 16).
#
# **Fonte do pool (D25, D29).** `FONTE_POOL` escolhe o pool de 22 qubits: "adaptativo" (padrão, D20) ou
# "podado" (pool coletivo de D27 podado pela regressão F2, sem circularidade, D29). Fontes diferentes da
# padrão gravam em `saidas/pool_<fonte>/`. Os textos de leitura abaixo descrevem o pool adaptativo; os
# números do pool podado estão em D29 e nos logs de `saidas/pool_podado/`.
#
# **Sem gabarito (D17, D19).** Nada aqui enumera as configurações. A qualidade do QAOA é medida contra
# uma linha de base com **o mesmo orçamento**: sortear o mesmo número de configurações ao acaso. A
# heurística gulosa clássica (13 sensores, notebook 00) aparece só na comparação final.
#
# **Relação com o exemplo do Net1.** Mesma estrutura de circuito (estado inicial no subespaço de k
# sensores + custo RZ/RZZ + mixer XY em cadeia + COBYLA), com três mudanças documentadas: Hamiltoniano
# normalizado, mais de uma camada (p) com inicialização por interpolação e avaliação por amostragem.

# %%
import os, sys, pickle, time
from itertools import combinations
from math import comb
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
from qiskit.quantum_info import SparsePauliOp, Statevector
from qiskit_aer import AerSimulator
from qiskit_aer.library import SetStatevector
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

# ---------------- Parâmetros (ver DECISOES.md, D21) ----------------
FORMULACAO = "F2 regressão topo"   # D16
K_FAIXA = list(range(K_BASE - 2, K_BASE + 2))  # D21/D26: em torno do guloso (11–14 quando K_BASE = 13); os 2 menores testam se o QAOA vai além dele
P_MAX = 2                          # D21: nº máximo de camadas QAOA
SHOTS = 2000                       # D19: orçamento de amostras (o mesmo da linha de base aleatória)
GRADE = 8                          # D21: grade GRADE × GRADE de (γ, β) para escolher o ponto inicial em p = 1
MAXITER = 80                       # D21: iterações máximas do COBYLA por camada
MIXER = "cadeia"                   # D21: "cadeia" (exemplo do Net1) ou "anel"
SEMENTE = 42
rng = np.random.default_rng(SEMENTE)
SIM = AerSimulator(method="statevector")
print(f"{N} qubits | faixa de k: {K_FAIXA} | p até {P_MAX} | {SHOTS} shots")

# %% [markdown]
# ## 1. Do QUBO ao Hamiltoniano de custo
#
# A QUBO F2 (Opção A) para k sensores é `V̂(x) = Σ_{i<j} b_ij x_i x_j` (modelo de pares; D16). Com
# x_i = (1 − z_i)/2 ela vira um Ising `H = C + Σ h_i Z_i + Σ J_ij Z_i Z_j` (fórmulas do exemplo).
#
# **Penalidade λ(Σx − k)².** Dentro do subespaço de k sensores ela vale zero; como o mixer XY nunca sai
# desse subespaço, os seus termos só acrescentariam uma fase global. Por isso **não** entram no circuito
# (D21), embora façam parte da QUBO completa do notebook 01.
#
# **Normalização.** Dividimos h e J pelo maior |coeficiente|. Isso não muda qual configuração é a
# melhor, mas deixa a escala de γ comparável entre k e entre formulações. No exemplo do Net1, coeficientes
# minúsculos levaram a γ ≈ −9,13.

# %%
def ising_de_k(k):
    c, a, B = QB["opcao_A"][k][FORMULACAO]
    Q = np.triu(B, k=1).copy()
    Q[np.diag_indices(N)] = a
    h, J = np.zeros(N), np.zeros((N, N))
    for i in range(N):
        for j in range(i + 1, N):
            J[i, j] = Q[i, j] / 4
            h[i] -= Q[i, j] / 4; h[j] -= Q[i, j] / 4
        h[i] -= Q[i, i] / 2
    escala = max(np.abs(h).max(), np.abs(J).max())
    return h / escala, J / escala, escala

# Índices de todas as 2^N bases e o número de sensores de cada uma (usados para amostrar e diagnosticar)
IDX = np.arange(2 ** N, dtype=np.uint32)
BITS = [((IDX >> i) & 1).astype(np.int8) for i in range(N)]       # bit i = qubit i = POOL[i]
PESO = np.sum(BITS, axis=0)                                        # nº de sensores em cada base

def diagonal_energia(h, J):
    """Energia do Ising em cada base computacional (o Hamiltoniano de custo é diagonal)."""
    E = np.zeros(2 ** N)
    for i in range(N):
        E += h[i] * (1 - 2 * BITS[i])
    for i in range(N):
        for j in range(i + 1, N):
            if J[i, j] != 0:
                E += J[i, j] * (1 - 2 * BITS[i]) * (1 - 2 * BITS[j])
    return E

# %% [markdown]
# **Verificação.** Para configurações aleatórias com k sensores, a energia diagonal, a energia do
# `SparsePauliOp` do Qiskit (como no exemplo) e a QUBO F2 devem diferir **só por constantes** (a constante
# do Ising e a escala). Conferimos a correlação entre elas: tem de ser 1.

# %%
def sparse_pauli(h, J):
    termos = []
    for i in range(N):
        p = ["I"] * N; p[N - 1 - i] = "Z"; termos.append(("".join(p), h[i]))
    for i in range(N):
        for j in range(i + 1, N):
            if J[i, j] != 0:
                p = ["I"] * N; p[N - 1 - i] = "Z"; p[N - 1 - j] = "Z"; termos.append(("".join(p), J[i, j]))
    return SparsePauliOp.from_list(termos)

k_ver = K_BASE
h, J, esc = ising_de_k(k_ver)
E = diagonal_energia(h, J)
op = sparse_pauli(h, J)
c, a, B = QB["opcao_A"][k_ver][FORMULACAO]
vals = []
for _ in range(20):
    sel = rng.choice(N, k_ver, replace=False)
    x = np.zeros(N); x[sel] = 1
    indice = int(sum(1 << int(i) for i in sel))
    e_qiskit = Statevector.from_int(indice, 2 ** N).expectation_value(op).real
    vals.append((E[indice], e_qiskit, c + a @ x + x @ B @ x))
vals = np.array(vals)
print("diagonal × Qiskit: diferença máxima", np.abs(vals[:, 0] - vals[:, 1]).max())
print("correlação diagonal × QUBO F2:", np.corrcoef(vals[:, 0], vals[:, 2])[0, 1].round(6))

# %% [markdown]
# ## 2. O circuito
#
# **Estado inicial: estado de Dicke |D_k⟩**, a superposição uniforme das C(22, k) configurações com k
# sensores (por exemplo, C(22,13) = 497 420). Em simulação ideal, ele é carregado diretamente como vetor
# de estado (`SetStatevector`), como o `StatePreparation` do exemplo. Em hardware, existe um circuito
# eficiente com O(n·k) portas (Bärtschi & Eidenbenz, 2019). Como o trabalho é só simulação (D15), usamos
# o atalho e declaramos.
#
# **Operador de custo** e^{−iγH}: RZ(2γ h_i) em cada qubit e RZZ(2γ J_ij) em cada par.
#
# **Mixer XY** e^{−iβ(XX+YY)/2} em pares de qubits vizinhos: troca um 1 e um 0 de lugar, isto é, move um
# sensor para outro nó **sem mudar o total**. "Cadeia" usa os pares (0,1), (1,2), …, (20,21); "anel"
# acrescenta (21, 0).

# %%
def circuito_qaoa(h, J, k, p, mixer=MIXER, medir=False):
    gam, bet = ParameterVector("γ", p), ParameterVector("β", p)
    qc = QuantumCircuit(N)
    dicke = np.zeros(2 ** N, dtype=complex)
    dicke[PESO == k] = 1 / np.sqrt(comb(N, k))
    qc.append(SetStatevector(dicke), range(N))
    pares_mixer = [(i, i + 1) for i in range(N - 1)] + ([(N - 1, 0)] if mixer == "anel" else [])
    for camada in range(p):
        for i in range(N):
            qc.rz(2 * gam[camada] * h[i], i)
        for i in range(N):
            for j in range(i + 1, N):
                if J[i, j] != 0:
                    qc.rzz(2 * gam[camada] * J[i, j], i, j)
        for i, j in pares_mixer:
            qc.rxx(bet[camada], i, j)
            qc.ryy(bet[camada], i, j)
    qc.save_statevector()
    return transpile(qc, SIM), list(gam) + list(bet)

def estado_final(circ, params, valores):
    res = SIM.run(circ.assign_parameters(dict(zip(params, valores)))).result()
    return np.asarray(res.get_statevector())

# Ilustração com 5 qubits (o circuito real tem 22 qubits e 231 RZZ por camada)
ilustr = QuantumCircuit(5)
ilustr.h(range(5)); ilustr.barrier()
for i in range(5):
    ilustr.rz(0.1, i)
for i, j in combinations(range(5), 2):
    ilustr.rzz(0.1, i, j)
ilustr.barrier()
for i in range(4):
    ilustr.rxx(0.2, i, i + 1); ilustr.ryy(0.2, i, i + 1)
print("Estrutura de uma camada (5 qubits; o 1º bloco representa a preparação do estado inicial):")
print(ilustr.draw("text", fold=200))

# %% [markdown]
# **Verificação do mixer:** depois do circuito, toda a probabilidade deve continuar em configurações com
# exatamente k sensores.

# %%
circ, params = circuito_qaoa(h, J, k_ver, 1)
psi = estado_final(circ, params, [0.4, 0.7])
prob = np.abs(psi) ** 2
print(f"Probabilidade em configurações com k={k_ver} sensores: {prob[PESO == k_ver].sum():.12f}")

# %% [markdown]
# ## 3. Otimização dos ângulos
#
# **Função a minimizar:** a energia esperada ⟨ψ(γ, β)|H|ψ(γ, β)⟩ = Σ_x |ψ_x|² E(x). Como H é diagonal,
# ela é calculada com o vetor de energias da seção 1.
#
# **Ponto inicial.** Com p = 1, avaliamos uma grade 8 × 8 de (γ, β) ∈ (0, π] × (0, π] e partimos do melhor
# ponto, porque o COBYLA a partir de um ponto arbitrário (o exemplo usou 0,5; 0,5) pode parar num mínimo
# local ruim. Para p > 1, a inicialização é por **interpolação** (INTERP; Zhou et al., 2020): os ângulos
# ótimos da camada p são esticados para p + 1 camadas. Isso costuma levar a soluções que melhoram com p.

# %%
def energia(circ, params, E, valores):
    psi = estado_final(circ, params, valores)
    return float((np.abs(psi) ** 2) @ E)

def interp(angulos):
    """INTERP: de p para p+1 camadas, por interpolação linear (Zhou et al., 2020)."""
    p = len(angulos)
    novo = np.zeros(p + 1)
    for i in range(p + 1):
        esq = angulos[i - 1] if i - 1 >= 0 else 0.0
        dir_ = angulos[i] if i < p else 0.0
        novo[i] = (i / p) * esq + ((p - i) / p) * dir_
    return novo

def otimizar_k(k, mixer=MIXER, p_max=P_MAX, log=True):
    h, J, esc = ising_de_k(k)
    E = diagonal_energia(h, J)
    resultados = {}
    t0 = time.time()
    circ, params = circuito_qaoa(h, J, k, 1, mixer)
    grade = np.linspace(np.pi / GRADE, np.pi, GRADE)
    melhores = min(((energia(circ, params, E, [g, b]), g, b) for g in grade for b in grade))
    x0 = np.array([melhores[1], melhores[2]])
    for p in range(1, p_max + 1):
        if p > 1:
            circ, params = circuito_qaoa(h, J, k, p, mixer)
            g_ant, b_ant = resultados[p - 1]["angulos"][: p - 1], resultados[p - 1]["angulos"][p - 1:]
            x0 = np.concatenate([interp(g_ant), interp(b_ant)])
        r = minimize(lambda v: energia(circ, params, E, v), x0, method="COBYLA",
                     options={"maxiter": MAXITER, "rhobeg": 0.2})
        psi = estado_final(circ, params, r.x)
        resultados[p] = {"angulos": r.x, "energia": r.fun, "avaliacoes": r.nfev, "prob": np.abs(psi) ** 2,
                         "energia_uniforme": float(E[PESO == k].mean())}
        if log:
            print(f"   k={k} p={p}: energia {r.fun:+.4f} (uniforme {resultados[p]['energia_uniforme']:+.4f}) "
                  f"| {r.nfev} avaliações | {time.time() - t0:.0f} s acumulados")
    return resultados, E

# %% [markdown]
# ## 4. Amostragem e avaliação com a função verdadeira (D19)
#
# Do estado final sorteamos `SHOTS` configurações, como faria um computador quântico (cada medição
# devolve uma configuração). Cada uma é avaliada com a **violação verdadeira** V (não a aproximação).
#
# **Linha de base com o mesmo orçamento:** `SHOTS` configurações com k sensores sorteadas uniformemente.
# Se o QAOA não encontrar mais configurações viáveis (V = 0) do que o sorteio, ele não está ajudando.

# %%
def V_verdadeira_bits(indices):
    X = np.stack([((indices >> i) & 1) for i in range(N)], axis=1).astype(float)
    return np.maximum(0.0, TAU - X @ M).sum(axis=1)

def sortear_qaoa(prob, shots):
    return rng.choice(2 ** N, size=shots, p=prob / prob.sum()).astype(np.uint32)

def sortear_uniforme(k, shots):
    out = np.empty(shots, dtype=np.uint32)
    for s in range(shots):
        out[s] = sum(1 << int(i) for i in rng.choice(N, k, replace=False))
    return out

def resumo_amostra(indices):
    V = V_verdadeira_bits(indices)
    viaveis = np.unique(indices[V <= 1e-9])
    return {"V_mediana": float(np.median(V)), "V_min": float(V.min()), "shots_viaveis": int((V <= 1e-9).sum()),
            "configs_viaveis_distintas": len(viaveis), "_V": V, "_viaveis": viaveis}

# %% [markdown]
# ## 5. Varredura de k

# %%
TABELA, DETALHE = [], {}
for k in K_FAIXA:
    print(f"k = {k}: C(22,{k}) = {comb(N, k)} configurações válidas")
    res, E = otimizar_k(k)
    base = resumo_amostra(sortear_uniforme(k, SHOTS))
    for p, r in res.items():
        q = resumo_amostra(sortear_qaoa(r["prob"], SHOTS))
        DETALHE[(k, p)] = {"qaoa": q, "aleatorio": base, "angulos": r["angulos"]}
        TABELA.append({"k": k, "p": p, "energia": round(r["energia"], 4), "energia_uniforme": round(r["energia_uniforme"], 4),
                       "QAOA_shots_viaveis": q["shots_viaveis"], "QAOA_configs_viaveis": q["configs_viaveis_distintas"],
                       "QAOA_V_min": round(q["V_min"], 2), "QAOA_V_mediana": round(q["V_mediana"], 2),
                       "aleat_shots_viaveis": base["shots_viaveis"], "aleat_V_min": round(base["V_min"], 2),
                       "aleat_V_mediana": round(base["V_mediana"], 2)})
TAB = pd.DataFrame(TABELA)
TAB["amplificacao_viaveis"] = (TAB.QAOA_shots_viaveis / TAB.aleat_shots_viaveis.replace(0, np.nan)).round(1)
pd.set_option("display.width", 220)
display(TAB)

# %% [markdown]
# ## 6. Resposta da Opção A

# %%
achou = TAB[TAB.QAOA_shots_viaveis > 0]
K_QAOA = int(achou.k.min()) if len(achou) else None
k_aleat = TAB[TAB.aleat_shots_viaveis > 0].k.min() if (TAB.aleat_shots_viaveis > 0).any() else None
print(f"Menor k com configuração viável encontrada pelo QAOA: {K_QAOA}")
print(f"Menor k com configuração viável no sorteio aleatório (mesmo orçamento): {k_aleat}")
print(f"Heurística gulosa clássica (notebook 00): {len(BASE['baseline_rede'])} sensores")
if K_QAOA is not None:
    linha = TAB[(TAB.k == K_QAOA)].sort_values("QAOA_shots_viaveis").iloc[-1]
    det = DETALHE[(K_QAOA, int(linha.p))]["qaoa"]
    exemplo = det["_viaveis"][0]
    sensores = [POOL[i] for i in range(N) if (int(exemplo) >> i) & 1]
    print(f"Exemplo de solução viável com {K_QAOA} sensores: {sorted(sensores)}")

# %%
fig, axs = plt.subplots(1, 2, figsize=(15, 4.5))
for p in range(1, P_MAX + 1):
    sub = TAB[TAB.p == p]
    axs[0].plot(sub.k, sub.QAOA_shots_viaveis / SHOTS, marker="o", label=f"QAOA p={p}")
axs[0].plot(TAB[TAB.p == 1].k, TAB[TAB.p == 1].aleat_shots_viaveis / SHOTS, marker="x", ls="--", label="sorteio uniforme")
axs[0].set_xlabel("k"); axs[0].set_ylabel("fração de amostras viáveis (V = 0)"); axs[0].set_yscale("symlog", linthresh=1e-3)
axs[0].set_title("Opção A: amostras viáveis × k"); axs[0].legend(); axs[0].grid(alpha=0.3)
k_ex = K_BASE if K_BASE in K_FAIXA else K_FAIXA[-1]
d = DETALHE[(k_ex, P_MAX)]
axs[1].hist(d["aleatorio"]["_V"], bins=40, alpha=0.6, label="sorteio uniforme", density=True)
axs[1].hist(d["qaoa"]["_V"], bins=40, alpha=0.6, label=f"QAOA p={P_MAX}", density=True)
axs[1].set_xlabel("violação verdadeira V"); axs[1].set_title(f"Distribuição de V nas amostras, k={k_ex}")
axs[1].legend(); axs[1].grid(alpha=0.3)
plt.tight_layout(); plt.savefig(f"{PASTA_FIGURAS}/20_qaoa_opcao_A.png", dpi=100); plt.show()

# %% [markdown]
# ## 7. Mixer em cadeia × anel (k = `K_BASE`, p = 1)
#
# `K_BASE` é o número de sensores do guloso do notebook 00: 13 no cenário principal, 16 no "melhor" (D26).
#
# O exemplo do Net1 adotou a cadeia. Com 22 qubits, a cadeia leva muitas camadas para mover um sensor de
# uma ponta à outra; o anel encurta esse caminho. Comparamos a energia ótima e as amostras viáveis.

# %%
comp = []
for mixer in ["cadeia", "anel"]:
    res, _ = otimizar_k(K_BASE, mixer=mixer, p_max=1, log=False)
    q = resumo_amostra(sortear_qaoa(res[1]["prob"], SHOTS))
    comp.append({"mixer": mixer, "energia": round(res[1]["energia"], 4), "shots_viaveis": q["shots_viaveis"],
                 "V_mediana": round(q["V_mediana"], 2)})
display(pd.DataFrame(comp))

# %% [markdown]
# ## 8. Salvar

# %%
with open(os.path.join(PASTA_POOL, "qaoa_opcao_A.pkl"), "wb") as f:
    pickle.dump({"tabela": TAB, "k_qaoa": K_QAOA, "angulos": {kp: d["angulos"] for kp, d in DETALHE.items()},
                 "comparacao_mixer": comp}, f)
print(f"Salvo em {os.path.join(PASTA_POOL, 'qaoa_opcao_A.pkl')}")
