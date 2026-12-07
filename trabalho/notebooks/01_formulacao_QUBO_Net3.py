# %% [markdown]
# # Notebook 01 — Formulação da QUBO (estudo clássico, sem gabarito)
#
# **Objetivo.** Transformar o problema "mínimo de sensores que detecta e distingue todos os vazamentos"
# (D20) em uma **QUBO**, a forma que o QAOA exige, e escolher a formulação com evidência. Tudo aqui é
# clássico e **não usa a solução do problema** (D17): nenhuma etapa enumera todas as configurações.
#
# **Entrada:** `saidas/base_net3.pkl` (notebook 00): o pool de 22 candidatos (= 22 qubits) e a matriz d
# (22 candidatos × 325 pares de cenários). No cenário de sensor "melhor" (D26), `saidas_melhor/` e 528 pares.
# A faixa de k estudada é centrada no guloso do notebook 00 (`K_BASE`: 13 no principal, 16 no "melhor").
#
# **Fonte do pool (D25, D29, D33).** `FONTE_POOL` escolhe o pool de 22 qubits: "adaptativo" (padrão, D20),
# "estatico" (critério estático reprodutível de D25, maior que 22 nós e só testado por inteiro, sem
# truncar), "podado" (pool coletivo de D27 podado pela regressão F2, sem circularidade, D29) ou
# "estatico_complementar" (ranking estático com termo de complementaridade pairwise, D33). Fontes diferentes
# da padrão gravam em `saidas/pool_<fonte>/`. Os textos de leitura abaixo descrevem o pool adaptativo; os
# números do pool podado estão em D29 e nos logs de `saidas/pool_podado/`.
#
# ## Revisão do problema
#
# $$\min_x \sum_i x_i \quad\text{s.a.}\quad D_{p}(x) = \sum_i d_{i,p}\, x_i \ge \tau \;\;\forall p$$
#
# A **violação** mede o quanto falta para uma configuração ser aceitável:
#
# $$V(x) = \sum_p \max\big(0,\; \tau - D_p(x)\big), \qquad V(x) = 0 \iff x \text{ é viável}$$
#
# ## As duas abordagens quânticas (D18)
#
# - **Opção A (k crescente):** para cada k fixo, o QAOA (mixer XY, só configurações com k sensores)
#   minimiza V. A resposta é o menor k em que o QAOA encontra uma configuração com V = 0. QUBO necessária:
#   uma aproximação quadrática de V **para cada k**.
# - **Opção B (preço por sensor):** o QAOA (mixer R_X, todos os k ao mesmo tempo) minimiza
#   $$H(x) = \sum_i x_i + P\cdot \frac{V(x)}{\tau}$$
#   P é o "preço" de um par-equivalente indistinguível em unidades de sensor: com P = 1, deixar faltar
#   τ de distância custa o mesmo que um sensor. QUBO necessária: uma aproximação de V **válida para todo k**.
#
# ## Por que V não é uma QUBO
#
# Uma QUBO tem grau no máximo 2: `c + Σ a_i x_i + Σ b_ij x_i x_j`. A função max(0, ·) dentro da soma
# não tem essa forma. As saídas, como no notebook anterior:
#
# 1. **Exata com variáveis de folga**: `D_p(x) − τ − s_p = 0` com s_p ≥ 0 codificado em bits, para cada
#    um dos 325 pares, o que daria milhares de qubits. **Inviável** (também descartada no exemplo).
# 2. **Regressão quadrática** (abordagem do exemplo), ajustada numa **amostra aleatória** de
#    configurações, nunca em todas (D17).
# 3. **Substitutos quadráticos exatos** (F3, F4 abaixo), que não precisam de amostra.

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

with open(os.path.join(PASTA_SAIDAS, "base_net3.pkl"), "rb") as f:
    BASE = pickle.load(f)
TAU = BASE["parametros"]["TAU"]
SEMENTE = BASE["parametros"]["SEMENTE"]

assert BASE["parametros"].get("CENARIO_SENSOR", "bom") == CENARIO_SENSOR, "base_net3.pkl é de outro cenário de sensor (D26)"
K_BASE = len(BASE["baseline_rede"])   # D26: nº de sensores do guloso clássico (13 com σ = 0,10 m); centra as faixas de k
print(f"Cenário de sensor: {CENARIO_SENSOR} (σ = {BASE['parametros']['SIGMA_SENSOR']} m) | guloso: {K_BASE} sensores")

# ---------------- Fonte do pool (ver DECISOES.md, D25, D29, D33) ----------------
# "adaptativo" (padrão, inalterado): pool de 22 por cobertura redundante (D13/D17/D20), mesma família de
#   algoritmo da resposta final (circularidade fraca, D23 item 5).
# "estatico": pool sem etapa adaptativa (D24/D25) — maior que MAX_QUBITS, exige mais memória/tempo de
#   simulação (ver DECISOES.md); só mude para "estatico" com recursos para simular esse nº de qubits.
# "podado": pool coletivo (D27) podado para MAX_QUBITS nós pela regressão F2 (D29), sem circularidade.
# "estatico_complementar": pool de 22 por ranking estático + termo de complementaridade pairwise nos pares
#   difíceis (D33) — cabe no orçamento de qubits sem usar nenhuma etapa adaptativa/sequencial; dentro
#   dele a linha de base clássica precisa de 14 sensores (1 a mais que o gabarito de 13).
# A variável FONTE_POOL é definida na configuração de pastas, acima.
if FONTE_POOL == "adaptativo":
    POOL, d_pool_df = list(BASE["pool"]), BASE["d_pool"]
elif FONTE_POOL == "estatico":
    POOL, d_pool_df = list(BASE["pool_estatico"]), BASE["d_pool_estatico"]
elif FONTE_POOL == "podado":
    if "pool_podado" not in BASE:
        raise KeyError("base_net3.pkl sem 'pool_podado': rode o notebook 00 atual (seção 11.4, D29)")
    POOL = list(BASE["pool_podado"])
    d_pool_df = BASE["d_total"].loc[POOL]
elif FONTE_POOL == "estatico_complementar":
    POOL, d_pool_df = list(BASE["pool_estatico_complementar"]), BASE["d_pool_estatico_complementar"]
else:
    raise ValueError(f"FONTE_POOL desconhecida: {FONTE_POOL!r}")
M = d_pool_df.values.astype(np.float64)        # (qubits × pares; 325 no cenário "bom")
N = len(POOL)
print(f"FONTE_POOL = {FONTE_POOL!r} -> {N} qubits")

# ---------------- Parâmetros deste notebook (ver DECISOES.md) ----------------
K_TESTE = list(range(K_BASE - 5, K_BASE + 4))  # D18-A/D26: faixa de k em torno do guloso (8–16 quando K_BASE = 13)
TAM_AMOSTRA = 3000                # D17: configurações aleatórias para ajustar a regressão (≈ 13 × nº de coeficientes)
TAM_TESTE = 3000                  # configurações aleatórias novas, só para medir a qualidade (validação)
K_FAIXA_B = (6, 20)               # D18-B: faixa de k das configurações aleatórias da Opção B
P_PRECOS = [0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0]   # D18-B/D30: valores do preço P a varrer (8 e 16 entraram com D30)
FRACAO_VIAVEL_MIN_P = 0.5         # D30: P calibrado = menor P cujas melhores 1% da F2 têm ao menos essa fração viável
# D26: só entram os k com configurações distintas suficientes para as duas amostras (com folga de 2×,
# para a amostragem por rejeição não travar). Com N = 22 isso corta k ≥ 19 (C(22,19) = 1540 < 3000).
K_TESTE = [k for k in K_TESTE if comb(N, k) >= 2 * max(TAM_AMOSTRA, TAM_TESTE)]
rng = np.random.default_rng(SEMENTE)
print(f"{N} qubits, {M.shape[1]} pares, τ = {TAU}")

# %% [markdown]
# ## 1. Funções verdadeiras e amostragem
#
# Avaliar V numa configuração custa O(k × 325) operações: é barato. O que é proibitivo é avaliar
# **todas** as C(22, k) configurações (até 705 mil por k, e 4 milhões somando todos os k), e, mais do
# que o custo, isso seria usar a resposta (D17). Por isso só avaliamos **amostras aleatórias**.

# %%
def V_verdadeira(X):
    """X: matriz binária (configurações × N). Devolve a violação de cada configuração."""
    D = X @ M
    return np.maximum(0.0, TAU - D).sum(axis=1)

def amostrar(k, m):
    """m configurações aleatórias distintas com exatamente k sensores."""
    vistos, linhas = set(), []
    while len(linhas) < m:
        c = tuple(sorted(rng.choice(N, k, replace=False)))
        if c not in vistos:
            vistos.add(c)
            x = np.zeros(N); x[list(c)] = 1
            linhas.append(x)
    return np.array(linhas)

def amostrar_k_variavel(m, k_min, k_max):
    ks = rng.integers(k_min, k_max + 1, size=m)
    return np.array([amostrar(k, 1)[0] for k in ks])

# %% [markdown]
# ## 2. As formulações candidatas
#
# Todas são **funções a minimizar** que aproximam V.
#
# ### F1 — Regressão quadrática ponderada (exemplo do Net1, em amostra)
# Ajuste por mínimos quadrados ponderados de `V(x) ≈ c + Σ a_i x_i + Σ b_ij x_i x_j` numa amostra
# aleatória. Peso maior para as configurações **boas** (V pequeno), porque é entre elas que o QAOA
# precisa ordenar bem: `peso = 1 − V/V_max` da amostra (o análogo de y/y_max do exemplo, para
# minimização).
#
# **Redundância de parâmetros com k fixo (Opção A).** Se todas as configurações têm k uns, então
# Σ x_i = k e Σ_{j≠i} x_i x_j = (k−1) x_i. A constante e os termos lineares se confundem com os termos
# de par, e o modelo efetivo é **só de pares**: `V(x) ≈ Σ_{i<j} b_ij x_i x_j`, com b_ij = "quanto o par
# de sensores i, j contribui para a violação". `lstsq` devolve a solução de norma mínima, que é uma
# escolha válida entre as equivalentes. Na Opção B, com k variável, os termos lineares voltam a ser
# identificáveis e entram no modelo.
#
# ### F2 — Regressão com peso concentrado nas melhores
# Igual a F1, com `peso = (1 − V/V_max)⁴`.
#
# ### F3 — Alvo truncado (quadrática exata, sem amostra)
# $$\sum_p \Big(\tau - \sum_i \min(d_{i,p}, \tau)\, x_i\Big)^2$$
# Já é quadrática. Para cada par, ela é mínima quando a soma das contribuições (truncadas em τ) chega
# exatamente a τ: premia cobrir e **penaliza cobrir de novo** o mesmo par. Esse comportamento é coerente
# com "usar o mínimo de sensores".
#
# ### F4 — Cobertura com correção de redundância (quadrática exata, sem amostra)
# Com c_{i,p} = min(d_{i,p}/τ, 1), a fração de pares não cobertos ∏_i (1 − c_{i,p} x_i) é aproximada
# pelos dois primeiros termos da expansão (Bonferroni):
# $$\sum_p \Big(1 - \sum_i c_{i,p} x_i + \sum_{i<i'} c_{i,p} c_{i',p}\, x_i x_{i'}\Big)$$
# Formulação clássica de "cobertura máxima" em QUBO.

# %%
IU = list(combinations(range(N), 2))

def features(X, com_lineares):
    """Colunas: [1, x_1..x_N (opcional), x_i x_j para i<j]."""
    pares = np.stack([X[:, i] * X[:, j] for i, j in IU], axis=1)
    if com_lineares:
        return np.hstack([np.ones((len(X), 1)), X, pares])
    return pares

def ajustar(X, v, potencia, com_lineares):
    w = np.maximum(1.0 - v / v.max(), 1e-3) ** potencia
    F = features(X, com_lineares)
    coef, *_ = np.linalg.lstsq(F * np.sqrt(w)[:, None], v * np.sqrt(w), rcond=None)
    return coef

def para_qubo(coef, com_lineares):
    """Converte coeficientes da regressão em (constante, vetor linear a, matriz B triangular superior)."""
    if com_lineares:
        c, a, b = coef[0], coef[1:N + 1], coef[N + 1:]
    else:
        c, a, b = 0.0, np.zeros(N), coef
    B = np.zeros((N, N))
    for (i, j), v in zip(IU, b):
        B[i, j] = v
    return c, a, B

def qubo_F3():
    Mt = np.minimum(M, TAU)
    c = Mt.shape[1] * TAU ** 2
    a = -2 * TAU * Mt.sum(axis=1) + (Mt ** 2).sum(axis=1)
    B = np.triu(2 * (Mt @ Mt.T), k=1)
    return c, a, B

def qubo_F4():
    C = np.minimum(M / TAU, 1.0)
    return float(C.shape[1]), -C.sum(axis=1), np.triu(C @ C.T, k=1)

def avaliar_qubo(qubo, X):
    c, a, B = qubo
    return c + X @ a + np.einsum("ni,ij,nj->n", X, B, X)

# %% [markdown]
# ## 3. Como julgar uma formulação sem gabarito
#
# Usamos uma **amostra de teste**: configurações aleatórias novas, que não participaram do ajuste
# (validação fora da amostra, como em aprendizado de máquina). Nelas comparamos a formulação com a V
# verdadeira:
#
# - **Spearman**: a formulação ordena as configurações como a V verdadeira?
# - **Precisão no topo**: das 5% configurações que a formulação considera melhores, quantas estão de fato
#   entre as 5% melhores pela V verdadeira? O acaso daria 5%.
# - **Viáveis no topo**: quantas das configurações viáveis (V = 0) da amostra de teste a formulação coloca
#   no seu top 5%.

# %%
def metricas(v, escore):
    n = len(v); top = max(1, int(0.05 * n))
    ordem = np.argsort(escore, kind="stable")
    melhores_reais = set(np.argsort(v, kind="stable")[:top])
    viaveis = np.where(v <= 1e-9)[0]
    return {"spearman": pd.Series(escore).rank().corr(pd.Series(v).rank()),
            "precisao_top5%": len(set(ordem[:top]) & melhores_reais) / top,
            "viaveis_na_amostra": len(viaveis),
            "viaveis_no_top5%": int(np.isin(viaveis, ordem[:top]).sum())}

# %% [markdown]
# ## 4. Opção A — uma QUBO para cada k

# %%
linhas, QUBOS_A = [], {}
for k in K_TESTE:
    t0 = time.time()
    Xa, Xt = amostrar(k, TAM_AMOSTRA), amostrar(k, TAM_TESTE)
    va, vt = V_verdadeira(Xa), V_verdadeira(Xt)
    cands = {
        "F1 regressão ponderada": para_qubo(ajustar(Xa, va, 1, False), False),
        "F2 regressão topo": para_qubo(ajustar(Xa, va, 4, False), False),
        "F3 alvo truncado": qubo_F3(),
        "F4 cobertura": qubo_F4(),
    }
    QUBOS_A[k] = cands
    for nome, q in cands.items():
        linhas.append({"k": k, "formulacao": nome, **metricas(vt, avaliar_qubo(q, Xt))})
    print(f"k={k:2d}: V na amostra de teste: min {vt.min():7.1f}  mediana {np.median(vt):7.1f}  "
          f"| viáveis na amostra: {(vt <= 1e-9).sum():4d}/{TAM_TESTE}  ({time.time() - t0:.1f} s)")
TAB_A = pd.DataFrame(linhas)

# %%
pd.set_option("display.width", 200)
display(TAB_A.pivot_table(index="k", columns="formulacao", values="spearman").round(2))
display(TAB_A.pivot_table(index="k", columns="formulacao", values="precisao_top5%").round(2))
display(TAB_A.pivot_table(index="k", columns="formulacao", values="viaveis_no_top5%"))

# %%
fig, axs = plt.subplots(1, 2, figsize=(14, 4.5))
for f, mk in zip(TAB_A.formulacao.unique(), "osd^"):
    sub = TAB_A[TAB_A.formulacao == f]
    axs[0].plot(sub.k, sub.spearman, marker=mk, label=f)
    axs[1].plot(sub.k, sub["precisao_top5%"], marker=mk, label=f)
axs[1].axhline(0.05, ls="--", color="gray", label="acaso")
axs[0].set_title("Opção A — Spearman (amostra de teste)")
axs[1].set_title("Opção A — precisão no top 5%")
for a in axs:
    a.set_xlabel("k"); a.grid(alpha=0.3); a.legend(fontsize=8)
plt.tight_layout(); plt.savefig(f"{PASTA_FIGURAS}/10_qubo_opcao_A.png", dpi=100); plt.show()

# %% [markdown]
# ## 5. Opção B — uma QUBO válida para todo k
#
# A regressão é ajustada numa amostra com k sorteado uniformemente em `K_FAIXA_B`, agora **com** termos
# lineares (identificáveis porque k varia). A função a minimizar é
#
# $$H_P(x) = \sum_i x_i + P\cdot \frac{\hat V(x)}{\tau}$$
#
# Avaliamos (a) a qualidade de V̂ numa amostra de teste com k variável e (b), para cada P, qual k as
# configurações de menor H_P tendem a ter (na amostra de teste) e se elas são viáveis. Isso antecipa o
# que o QAOA deve encontrar.

# %%
Xa = amostrar_k_variavel(TAM_AMOSTRA, *K_FAIXA_B)
Xt = amostrar_k_variavel(TAM_TESTE, *K_FAIXA_B)
va, vt = V_verdadeira(Xa), V_verdadeira(Xt)
QUBOS_B = {
    "F1 regressão ponderada": para_qubo(ajustar(Xa, va, 1, True), True),
    "F2 regressão topo": para_qubo(ajustar(Xa, va, 4, True), True),
    "F3 alvo truncado": qubo_F3(),
    "F4 cobertura": qubo_F4(),
}
linhas = []
for nome, q in QUBOS_B.items():
    vhat = avaliar_qubo(q, Xt)
    linhas.append({"formulacao": nome, **metricas(vt, vhat)})
TAB_B = pd.DataFrame(linhas)
display(TAB_B.round(3))

# %% [markdown]
# **Leitura da Opção B na amostra de teste.** Para cada P e cada formulação, pegamos as 1% configurações
# de menor H_P e olhamos o k típico e a fração viável. Com P pequeno, sensores são "caros" e a solução
# usa poucos sensores, mas inviáveis. Com P grande, a viabilidade domina.
#
# **Calibração de P (D30).** A regra foi fixada antes de rodar: `P_CALIBRADO` é o **menor** P da grade
# cujas melhores 1% configurações pela F2 (menor H_P na amostra de teste) têm pelo menos
# `FRACAO_VIAVEL_MIN_P` = 50% de configurações viáveis pela V verdadeira. Usa só a amostra aleatória e a
# QUBO; o QAOA e o mínimo exato não entram (D17). Se nenhum P da grade atingir a fração, `P_CALIBRADO`
# fica `None` e o notebook 03 roda só os preços padrão.

# %%
k_teste = Xt.sum(axis=1)
# Calibração: F3 e F4 não estão na escala de V. Ajustamos V ≈ α·escore + β na amostra de TREINO
# (mínimos quadrados simples), para que o preço P tenha o mesmo significado em todas as formulações.
CALIBRACAO_B = {}
for nome, q in QUBOS_B.items():
    alfa, beta = np.polyfit(avaliar_qubo(q, Xa), va, 1)
    CALIBRACAO_B[nome] = (alfa, beta)
linhas = []
for nome, q in QUBOS_B.items():
    alfa, beta = CALIBRACAO_B[nome]
    vhat = alfa * avaliar_qubo(q, Xt) + beta
    for P in P_PRECOS:
        H = k_teste + P * vhat / TAU
        top = np.argsort(H)[: max(1, len(H) // 100)]
        linhas.append({"formulacao": nome, "P": P, "k_mediano_top1%": float(np.median(k_teste[top])),
                       "fracao_viavel_top1%": float((vt[top] <= 1e-9).mean()),
                       "V_mediana_top1%": float(np.median(vt[top]))})
TAB_B_P = pd.DataFrame(linhas)
display(TAB_B_P.round(2))

# D30: calibração de P pela regra fixada antes de rodar
ok_P = TAB_B_P[(TAB_B_P.formulacao == "F2 regressão topo")
               & (TAB_B_P["fracao_viavel_top1%"] >= FRACAO_VIAVEL_MIN_P)]
P_CALIBRADO = float(ok_P.P.min()) if not ok_P.empty else None
print(f"P calibrado (D30): {P_CALIBRADO} "
      f"(menor P com >= {FRACAO_VIAVEL_MIN_P:.0%} de viáveis nas melhores 1% da F2)")

# %% [markdown]
# ## 6. Penalidade de cardinalidade (Opção A) e λ
#
# Na Opção A, a QUBO completa é
#
# $$H(x) = \hat V(x) + \lambda\Big(\sum_i x_i - k\Big)^2$$
#
# Com o mixer XY e o estado inicial de Dicke, a simulação ideal **nunca** sai das configurações com k
# sensores, e a penalidade vale zero o tempo todo. Ela é mantida para que o mínimo global de H seja uma
# configuração válida (e para o mixer R_X, se usado como comparação).
#
# **λ justificado:** remover ou acrescentar um sensor muda V̂ em no máximo
# Δ_max = max_i ( |a_i| + Σ_j |B_ij + B_ji| ), e aumenta a penalidade em pelo menos λ. Com
# **λ = 1,5 · Δ_max**, nenhuma configuração inválida vizinha de uma válida é melhor que ela.

# %%
def lambda_seguro(qubo):
    _, a, B = qubo
    S = B + B.T
    return 1.5 * max(abs(a[i]) + np.abs(S[i]).sum() for i in range(N))

def qubo_com_penalidade(qubo, k, lam):
    """Matriz triangular superior Q (diagonal = termos lineares) e constante C de
    H(x) = c + a·x + xᵀBx + λ(Σx − k)²."""
    c, a, B = qubo
    Q = np.triu(B, k=1).copy()
    Q[np.diag_indices(N)] = a + lam * (1 - 2 * k)
    Q[np.triu_indices(N, k=1)] += 2 * lam
    return Q, c + lam * k ** 2

def qubo_para_ising(Q, C):
    """x_i = (1 − z_i)/2  ->  H(z) = C' + Σ h_i z_i + Σ_{i<j} J_ij z_i z_j (fórmulas do exemplo)."""
    h = np.zeros(N); J = np.zeros((N, N)); Cz = C + 0.5 * np.trace(Q)
    for i in range(N):
        for j in range(i + 1, N):
            J[i, j] = Q[i, j] / 4
            h[i] -= Q[i, j] / 4; h[j] -= Q[i, j] / 4
            Cz += Q[i, j] / 4
        h[i] -= Q[i, i] / 2
    return h, J, Cz

# %% [markdown]
# ## 7. Verificação QUBO → Ising
#
# Conferimos em 2000 configurações aleatórias (com qualquer número de uns) que a energia da QUBO, a do
# Ising e a da expressão direta coincidem.

# %%
k_ver = K_BASE
q = QUBOS_A[k_ver]["F2 regressão topo"]
lam = lambda_seguro(q)
Q, C = qubo_com_penalidade(q, k_ver, lam)
h, J, Cz = qubo_para_ising(Q, C)
erro = 0.0
for _ in range(2000):
    x = rng.integers(0, 2, N).astype(float); z = 1 - 2 * x
    e_qubo = C + x @ Q @ x
    e_ising = Cz + h @ z + z @ J @ z
    e_direta = avaliar_qubo(q, x[None])[0] + lam * (x.sum() - k_ver) ** 2
    erro = max(erro, abs(e_qubo - e_ising), abs(e_qubo - e_direta))
print(f"λ (k={k_ver}) = {lam:.3f} | erro máximo QUBO × Ising × direta: {erro:.2e}")

# %% [markdown]
# ## 8. Salvar as QUBOs para os notebooks do QAOA

# %%
with open(os.path.join(PASTA_POOL, "qubos.pkl"), "wb") as f:
    pickle.dump({"pool": POOL, "M": M, "tau": TAU,
                 "opcao_A": QUBOS_A, "opcao_B": QUBOS_B, "calibracao_B": CALIBRACAO_B,
                 "tab_A": TAB_A, "tab_B": TAB_B, "tab_B_P": TAB_B_P,
                 "parametros": {"FONTE_POOL": FONTE_POOL, "K_TESTE": K_TESTE, "TAM_AMOSTRA": TAM_AMOSTRA, "TAM_TESTE": TAM_TESTE,
                                "K_FAIXA_B": K_FAIXA_B, "P_PRECOS": P_PRECOS,
                                "FRACAO_VIAVEL_MIN_P": FRACAO_VIAVEL_MIN_P, "P_CALIBRADO": P_CALIBRADO}}, f)
print(f"Salvo em {os.path.join(PASTA_POOL, 'qubos.pkl')}")
