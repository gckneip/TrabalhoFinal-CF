---
tags: [discipline/cf, type/trabalho-final, status/em-andamento]
---

# Planejamento — Trabalho Final CF (Detecção de Vazamentos, ODS 6.4)

**Equipe:** 3 pessoas · **Prazo:** 2 semanas

## Abordagem escolhida
Formular a escolha de posições de sensores como **QUBO** (o próprio enunciado já define o problema em variáveis binárias) e resolver com:
1. **Grover Adaptive Search** (`GroverOptimizer`, Qiskit) — abordagem principal, conecta com o conteúdo de Grover já estudado/apresentado na disciplina.
2. **QAOA** — comparação opcional, se der tempo.
3. **Força bruta** — gabarito clássico para validar (caso de 4 nós = 16 combinações).

Requisito do enunciado: a metodologia **não pode depender** da rede/benchmark específico do PDF — o código precisa ser genérico (entrada = grafo + matrizes de pressão, não hardcoded).

---

## Semana 1 — Formulação matemática + QUBO

### Dias 1–2: Modelar o problema (grupo todo junto)
- Matriz de sensibilidade $S_{i,\ell} = |H_i^\ell - H_i^0|$ por nó $i$ e cenário de vazamento $\ell$ (usar média das 3 repetições da Tabela 2; o desvio entre repetições indica ruído/confiabilidade).
- **Diagnosticabilidade**: um sensor distingue dois cenários de vazamento se a diferença de pressão nesse nó for grande o suficiente. Referência: paper [4] (Santos-Ruiz et al., "Information Theory").
- **Redundância**: dois sensores são redundantes se seus vetores de sensibilidade (ao longo dos cenários) forem muito correlacionados.
- Função objetivo: $H(x) = -\alpha \cdot \text{diag}(x) + \beta \cdot \text{redund}(x) + \gamma \sum x_i$, $x_i \in \{0,1\}$.
- **Precisam saber:** QUBO/Ising básico (termos lineares/quadráticos), conceitos dos papers [1] e [4].

### Dias 3–5: QUBO formal + validação manual
- Montar a matriz $Q$ explícita para o caso de 4 nós.
- Força bruta (16 subsets) em Python puro → gabarito de comparação.
- **Precisam saber:** representação matricial de QUBO (`numpy`), opcionalmente `qiskit_optimization.QuadraticProgram`.

*Divisão sugerida: A lidera a modelagem matemática; B monta o ambiente Qiskit em paralelo; C levanta os papers de referência e documenta as decisões (vira base do relatório).*

---

## Semana 2 — Resolver com quântico + generalizar + fechar

### Dias 6–8: Grover Adaptive Search
- Implementar com `GroverOptimizer` (`qiskit_optimization.algorithms`) usando o `QuadraticProgram` da semana 1.
- Validar contra a força bruta (tem que bater no caso de 4 nós).
- **Precisam saber:** como o GAS funciona (oráculo marca estados abaixo de um limiar, limiar vai sendo atualizado — extensão do Grover clássico para minimização).

### Dias 8–10: QAOA (comparação, opcional)
- `MinimumEigenOptimizer` + `QAOA` sobre o mesmo `QuadraticProgram`.
- Comparar tempo, iterações, qualidade da solução, profundidade de circuito.
- **Precisam saber:** Hamiltoniano de custo, Hamiltoniano misturador, loop de otimização variacional clássico.

### Dias 10–12: Generalizar para redes arbitrárias
- Parametrizar: entrada = grafo + matriz de pressões nominais + matriz de pressões sob vazamento, independente do tamanho.
- Testar em grafo sintético maior (8–10 nós, dados de sensibilidade gerados por vocês).
- **Precisam saber:** geração de grafos sintéticos (`networkx`), limites práticos de nº de qubits simuláveis localmente.

### Dias 13–14: Relatório/apresentação + revisão final
- Estrutura: motivação ODS 6.4 → formulação QUBO → resultados (Grover vs QAOA vs clássico) → generalização → limitações (NISQ, escalabilidade).
- **Confirmar com o professor:** formato de entrega, prazo exato, critérios de avaliação (não especificados no PDF do desafio).

---

## Pendências / riscos
- [ ] Confirmar formato de entrega com o professor (notebook? relatório? apresentação?)
- [ ] Confirmar se QAOA é obrigatório ou só Grover basta
- [ ] Definir pesos $\alpha, \beta, \gamma$ da função objetivo (vai exigir alguns testes/ajuste)
