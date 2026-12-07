# %% [markdown]
# # Figura do circuito QAOA final (Opção B, P = 2, p = 2)
#
# Script auxiliar da pipeline oficial (D31). A pipeline não grava os ângulos ótimos, então este script
# roda `pipeline_Net3.py` até antes do laço do QAOA (sem gravar figuras), refaz a otimização só para
# P = 2 (determinística: grade + COBYLA com os mesmos parâmetros; ⟨H⟩ deve dar −1,7405 como no log) e
# desenha o circuito que gerou as duas medições viáveis com 13 sensores.
#
# Grava em `saidas/pipeline/`:
# - `10_circuito_qaoa.png`: 22 qubits, blocos U_C(γ) e U_M(β);
# - `11_circuito_camada.png`: a primeira camada decomposta nos 4 primeiros qubits, coeficientes reais.
#
# Rodar de dentro de `notebooks/` (≈ 6 min): `../../.venv/bin/python figura_circuito_Net3.py`

# %%
import os
import numpy as np
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")
from qiskit import QuantumCircuit, QuantumRegister
from qiskit.circuit import Gate

P_FINAL, p_FINAL = 2.0, 2       # execução que achou o ótimo de 13 sensores (log da pipeline)
M_CAMADA = 4                    # qubits mostrados na camada decomposta
COR_C, COR_M, COR_H, COR_MED = "#1f4e79", "#b03a2e", "#d4ac0d", "#7f8c8d"

src = open("pipeline_Net3.py", encoding="utf-8").read().split("AMOSTRAS = {}")[0]
src = src.replace('plt.savefig(os.path.join(PASTA_SAIDA, nome), dpi=DPI_FIGURAS, bbox_inches="tight")', "pass")
g = {"__name__": "__main__"}
exec(compile(src, "pipeline_Net3.py", "exec"), g)

h, J = g["ising_de_P"](P_FINAL)
E = g["diagonal_energia"](h, J)
POOL, N = list(g["POOL"]), g["N"]
angulos = None
for p in range(1, p_FINAL + 1):
    circ, params = g["circuito_qaoa"](h, J, p)
    energia = lambda v: float(g["probabilidades"](circ, params, v) @ E)
    if p == 1:
        grade = np.linspace(np.pi / g["GRADE"], np.pi, g["GRADE"])
        x0 = np.array(min(((energia([a, b]), a, b) for a in grade for b in grade))[1:])
    else:
        x0 = np.concatenate([g["interp"](angulos[: p - 1]), g["interp"](angulos[p - 1:])])
    r = minimize(energia, x0, method="COBYLA", options={"maxiter": g["MAXITER"], "rhobeg": 0.2})
    angulos = r.x
    print(f"p = {p}: <H> = {r.fun:+.4f} | ângulos = {np.round(angulos, 4)}")
gam, bet = angulos[:p_FINAL], angulos[p_FINAL:]
print(f"γ = {np.round(gam, 4)} | β = {np.round(bet, 4)} | termos ZZ: {np.count_nonzero(np.triu(J, 1))}")

# %%
def registradores(nos):
    return [QuantumRegister(1, f"nó {no}") for no in nos]

regs = registradores(POOL)
qc = QuantumCircuit(*regs)
qs = [r[0] for r in regs]
qc.h(qs)
for c in range(p_FINAL):
    qc.append(Gate(f"UC{c}", N, [], label=f"$U_C(\\gamma_{c+1})$"), qs)
    qc.append(Gate(f"UM{c}", N, [], label=f"$U_M(\\beta_{c+1})$"), qs)
for q in qs:
    qc.append(Gate("med", 1, [], label="medida"), [q])
estilo = {"displaycolor": {"h": [COR_H, "#000000"], "med": [COR_MED, "#FFFFFF"],
                           **{f"UC{c}": [COR_C, "#FFFFFF"] for c in range(p_FINAL)},
                           **{f"UM{c}": [COR_M, "#FFFFFF"] for c in range(p_FINAL)}},
          "fontsize": 13, "subfontsize": 9}
fig = qc.draw("mpl", fold=-1, scale=0.75, style=estilo, plot_barriers=False)
fig.savefig(os.path.join(g["PASTA_SAIDA"], "10_circuito_qaoa.png"), dpi=200, bbox_inches="tight")

regs = registradores(POOL[:M_CAMADA])
qd = QuantumCircuit(*regs)
q4 = [r[0] for r in regs]
for i in range(M_CAMADA):
    qd.rz(round(2 * gam[0] * h[i], 3), q4[i])
for i in range(M_CAMADA):
    for j in range(i + 1, M_CAMADA):
        qd.rzz(round(2 * gam[0] * J[i, j], 3), q4[i], q4[j])
qd.barrier()
qd.rx(round(2 * bet[0], 3), q4)
estilo2 = {"displaycolor": {"rz": [COR_C, "#FFFFFF"], "rzz": [COR_C, "#FFFFFF"], "rx": [COR_M, "#FFFFFF"]},
           "fontsize": 13, "subfontsize": 10}
fig = qd.draw("mpl", fold=-1, scale=0.8, style=estilo2)
fig.savefig(os.path.join(g["PASTA_SAIDA"], "11_circuito_camada.png"), dpi=200, bbox_inches="tight")
print("Figuras gravadas em", g["PASTA_SAIDA"])
