# Plano — Posicionamento de sensores via QUBO/Ising/QAOA na rede Net3

## 1. O que o exemplo (Net1) faz — linha de raciocínio

| Etapa | Net1 (exemplo) | Saída |
|---|---|---|
| Dados | 9 nós × 8641 h (1 ano, passo 3600 s). Colunas: `tempo_seg, node, pressao, leak_demand, vazamento_ativo, severidade` | DataFrame longo |
| Episódios | `shift` por nó → `inicio_episodio` → `cumsum`. 1 episódio por nó, sem sobreposição | tabela `episodios` (início, fim, duração, severidade) |
| Referência | `P_i0` = média de pressão sem vazamento; `σ_i` = desvio sem vazamento | vetores por nó |
| Sensibilidade | `A_ij = (P̄_ij − P_i0) / σ_i` (P̄_ij = média no nó i durante o episódio j) | matriz 9×9 |
| Discriminação | `d_i,jk = (A_ij − A_ik)²`; `D_jk(S) = Σ_{i∈S} d_i,jk`; objetivo `max_S min_{j<k} D_jk(S)` | 36 pares × 9 sensores |
| Referência clássica | Busca exaustiva C(9,3)=84 → ótimo (13,23,32) | ranking |
| QUBO | Maximin direto exigiria t + 36 folgas codificadas (centenas de qubits) → descartado. Adotado: regressão quadrática **ponderada** (46 coeficientes: 1 + 9 lineares + 36 pares) ajustada aos 84 valores de D(S), pesos ∝ y/max(y) | `Q(x)=c+Σa_i x_i+Σb_ij x_i x_j` |
| Restrição | `H = −Q(x) + λ(Σx_i − 3)²`, λ=0,01, expandida na matriz Q | QUBO 9×9 |
| Ising | `x = (1−z)/2`; `J_ij = Q_ij/4`; `h_i = −Q_ii/2 − ¼Σ_j Q_ij`; constante. Validação nas 512 configurações | `H_C = C·I + Σh_i Z_i + Σ J_ij Z_i Z_j` |
| QAOA | Protótipo: H⊗n + RZ/RZZ + mixer RX (descartado: não preserva 3 sensores). Final: estado uniforme nas 84 configurações (StatePreparation) + custo + **mixer XY em cadeia** (RXX+RYY vizinhos), p=1, COBYLA | γ, β ótimos |
| Avaliação | P(ótimo), top-10, E[D] sob QAOA vs média uniforme | métricas |
| Hardware | IBM (fez/kingston/marrakesh): escolhe região de 9 qubits conexa com menor erro leitura+CZ, transpila (opt=3), SamplerV2 2000 shots, pós-seleção em peso de Hamming 3 | taxa de validade, distribuição |

### Problemas do exemplo a não repetir

1. Janela do episódio usa `>` e `<` estritos: descarta a primeira e a última hora. Em Net3 há episódios de 4–10 h (nós 103, 253, 231, 111, 193, 120, 181) — perda de até 50% dos pontos. Usar `>=`/`<=` ou, melhor, a máscara `vazamento_ativo`.
2. A média na janela pega **todos** os instantes, incluindo outros vazamentos simultâneos. Em Net1 não há sobreposição; em Net3 há (ver §2).
3. Referência = média global sem vazamento. Ignora o ciclo diário de demanda; um episódio curto em horário de pico parece "vazamento" só pelo horário.
4. `groupby("node")` min/max assume 1 episódio por nó (vale para Net3 também, mas verificar explicitamente).
5. λ = 0,01 escolhido sem justificativa; coeficientes minúsculos levaram a γ ≈ −9,13 (escala do Hamiltoniano ruim para o otimizador).
6. `StatePreparation` genérico: aceitável com 9 qubits, explode em profundidade com 12+.
7. Célula 179 tem código morto (`... if False else ...`).
8. **Célula 170 contém uma IBM Quantum API key em texto num comentário.** Revogar essa chave no painel da IBM e nunca colocar chave no notebook (usar `QiskitRuntimeService.save_account` ou variável de ambiente).

## 2. O que muda no Net3 (diagnóstico já rodado)

- **92 nós** × 8641 h = 794 972 linhas; sem valores ausentes; mesmo esquema de colunas.
- **50 cenários de vazamento** (1 episódio por nó vazando): 18 Pequeno (leak_demand ≈ 0,0016), 15 Médio (≈ 0,015), 13 Grande (≈ 0,04–0,06). Pares de cenários: C(50,2) = **1225** (vs 36).
- **Sobreposição temporal**: 205 h com 2 vazamentos simultâneos e 9 h com 3. 15 episódios são afetados; 4 são **100% sobrepostos** (nós 111, 171, 193, 257 — zero horas "limpas").
- **Ciclo diário forte**: amplitude do perfil horário ≈ 5,7 m (mediana entre nós); desvio global ≈ 1,08; desvio residual depois de remover o perfil horário ≈ 0,28. Logo, a referência precisa ser por hora do dia.
- **Nós ruidosos**: 601 e 61 (σ ≈ 13, vizinhos de tanque), 15, 143, 10, 123. Nó 10 tem pressão média ≈ 1 m (sucção da bomba do LAKE).
- **Vazamentos pequenos quase invisíveis**: |z| máximo em qualquer sensor, mediana 0,13σ para Pequeno (vs 3,4σ para Grande).
- **O maximin do exemplo degenera no Net3**: mesmo usando os 92 sensores ao mesmo tempo, o pior par tem D = 0,009 (nós 203 vs 273, ambos Pequeno). Greedy com k = 3/5/8 dá D_min ≈ 10⁻⁴–10⁻³. Normalizar a assinatura por unidade de vazão não resolve (0,0008, pares vizinhos 241/249). O objetivo precisa ser redefinido (§3, Etapa 3).
- 92 candidatos não cabem em qubits: precisa de pré-redução para ~10–12 qubits.

### 2.1 Mapeamento e setorização (feito)

- `../trabalho/net3_inp/Net3.inp`: arquivo oficial do EPANET. Os 92 junctions dele são exatamente os 92 nós do CSV. A seção `[COORDINATES]` dá x,y de cada nó e reproduz a imagem `Rede NET3.png`. A figura `../trabalho/setores_Net3.png` mostra o mapa com os setores e a pegada do vazamento 166.
- Referência **local** (mesma hora do dia, ±7 dias, sem vazamento) é melhor que a referência por hora global: σ residual cai de 0,28 para 0,22 e 34 de 50 vazamentos passam a ser detectáveis (|z|>1 em algum nó). Os Pequenos continuam invisíveis (mediana de 0 nós com |z|>1).
- O agrupamento pela resposta aos vazamentos dá 3 regiões estáveis, coerentes com o mapa:
  - **A — centro/noroeste** (Lake, entorno do Tanque 1): 46 nós
  - **B — nordeste** (Tanque 3, 119–157, 15, 143): 18 nós
  - **C — sul** (Tanque 2, 199–275): 28 nós
- Os vazamentos não são locais: um Grande altera mais de 1σ em cerca de 37 nós (o 166 altera 26, inclusive perto do Lake e do River, porque muda o ponto de operação das bombas). O que diferencia um vazamento do outro é o **padrão** da resposta, não "quem responde".
- Separação: B é bem isolado (com 2 setores, B × resto, a pureza mediana é 0,99). A e C se misturam (com 3 setores, a pureza mediana é 0,61, e 20 de 34 vazamentos têm menos de 70% do sinal dentro do próprio setor).
- Consequência: setorizar serve para reduzir qubits, mas cada setor precisa incluir os vazamentos de fronteira (setores com sobreposição) e a configuração final deve ser avaliada na rede inteira.

### 2.2 Natureza dos dados e poda de nós (feito, números preliminares)

- Os dados são **simulação sem ruído**: dias consecutivos sem vazamento diferem cerca de 0,0001 m. O ciclo diário é 100% repetível. As únicas "variações" são o ciclo, os vazamentos, a troca de horário das bombas causada pelos vazamentos (picos de ±4 m) e o aquecimento da simulação nos dias 0–2.
- Por isso o σ "natural" medido nos dados é artificial (só picos de bomba). Proposta: usar um σ_sensor uniforme (por exemplo 0,1 m, precisão de um transdutor) e `A_ij = ΔP_ij / σ_sensor`, com ΔP = **mediana** do resíduo (medida − mediana das mesmas horas em ±7 dias normais) durante o vazamento. A mediana ignora os picos de bomba.
- Efeito no próprio nó: Grande ≈ 1,16 m, Médio ≈ 0,38 m, Pequeno ≈ 0,05 m.
- Ideia de outlier sobre a pressão bruta: não funciona. Os outliers brutos caem em horas de vazamento 19,7% das vezes, contra 18,6% ao acaso. O mínimo anual cai em vazamento para 87 dos 92 nós, mas concentrado em ~9 vazamentos grandes. A mesma ideia aplicada ao resíduo é exatamente a matriz A.
- Poda (com a S de referência local por média; refazer com o método final):
  - 13 nós "surdos"; 4 nós de bomba (10, 60, 61, 601) fora como sensores.
  - Dominância (rigorosa, não perde o ótimo): só ajuda no setor B (18 → 8).
  - Redundância (correlação > 0,98 do vetor d_i entre os pares → 1 representante): rede toda 75 → 21 (ótimo mantido em 97%), A 42 → 12 (100%), C 24 → 7 (81%).
- Força bruta k = 3 (preliminar): rede toda [40, 185, 251]; A [185, 40, 117]; B [15, 145, 157]; C [50, 237, 273].

## 3. Plano de ataque

### Etapa 0 — Ambiente
- Notebook local `../trabalho/Sensores_Net3.ipynb`, caminhos relativos (sem Colab/Drive).
- Pacotes: pandas, numpy, scipy, matplotlib, networkx, qiskit, qiskit-aer, qiskit-ibm-runtime.
- Mesma estrutura de seções do exemplo (dados → sensibilidade → discriminação → clássico → QUBO → Ising → QAOA → simulação → hardware), mantendo a legenda "etapa / teste / versão final".

### Etapa 1 — Dados e episódios
- Reproduzir a tabela de episódios do exemplo (com janela inclusiva) para 50 nós.
- Pivotar para matrizes `P[t, nó]` e `ATIVO[t, nó]`; contar vazamentos simultâneos por instante; tabela de horas limpas por episódio.
- Gráficos: linha do tempo dos episódios (Gantt) colorida por severidade; pressão de um nó com o episódio marcado.

### Etapa 2 — Referência e sensibilidade
- Referência `P_i0(h)` = média sem vazamento por **hora do dia** (testar também hora × dia da semana, se houver padrão semanal).
- Resíduo `R_i(t) = P_i(t) − P_i0(h(t))`; `σ_i` = desvio do resíduo nas horas sem vazamento.
- Sensibilidade por **regressão de superposição**: para cada nó sensor i, `R_i(t) ≈ Σ_j a_ij·ATIVO_j(t)` (mínimos quadrados nas horas com vazamento). Isso separa os efeitos dos episódios sobrepostos e aproveita todas as horas. `A_ij = a_ij / σ_i` (com sinal).
- Comparar com o método do exemplo (média na janela, referência global) e mostrar a diferença — bom ponto de discussão no relatório.

### Etapa 3 — Discriminação e redefinição do objetivo
- `d_i,jk = (A_ij − A_ik)²`: tensor 1225 pares × 92 sensores (numpy, não dict).
- Mostrar o diagnóstico de degenerescência (D com todos os sensores, histograma por par de severidades).
- Objetivo adotado (escolher um, justificar, deixar os outros como teste):
  - **(A) Pares discrimináveis**: `P* = {(j,k) : D_jk(todos os 92) ≥ τ}`, com τ = 1 (1σ) ou 4 (2σ); maximin só sobre `P*`. Relatar quantos pares saem e quais (provavelmente Pequeno × Pequeno e vizinhos).
  - **(B) Zonas**: agrupar os 50 cenários em ~8–12 zonas por similaridade de assinatura (clustering hierárquico em `A[:, j]` normalizado) e fazer maximin entre zonas (centróides). Reduz pares para ~45–66, parecido com a escala do exemplo.
  - **(C) Quantil/soft-min**: maximizar o 5º percentil de D_jk ou contar pares com D_jk ≥ τ.
- Recomendação: (A) como principal (mais próximo do exemplo), (B) como variante.

### Etapa 4 — Referência clássica no conjunto completo
- Busca exaustiva vetorizada: k = 3 → C(92,3) = 125 580 combinações (trivial); k = 4 → 2,9 M (em lotes, minutos).
- Greedy para k até ~10; curva "D_min vs k" para escolher k (o exemplo usou 3; aqui provavelmente 3–4).
- Esse ótimo global é o gabarito do trabalho.

### Etapa 5 — Redução para n qubits
- Alvo: n ≈ 10–12 candidatos (statevector 2¹² = 4096, fácil; hardware ainda viável).
- Pool: remover nós ruidosos ou sem significado (601, 61, 10); então escolher candidatos por:
  - união dos sensores presentes nas top-50 combinações da Etapa 4, completada por
  - clustering das linhas de `A` (sensores redundantes ficam juntos) → 1 representante por cluster com maior contribuição marginal.
- Garantir que o ótimo global da Etapa 4 está no pool e dizer isso no relatório (a pré-seleção é clássica; o QAOA resolve o subproblema).
- Exaustiva no pool: C(12,3) = 220 ou C(12,4) = 495 configurações → alvo y para a regressão.

### Etapa 6 — QUBO
- **(6a) Igual ao exemplo**: regressão quadrática ponderada nas C(n,k) configurações. Com n = 12: 1 + 12 + 66 = 79 coeficientes para 220/495 pontos, bem determinado (no exemplo eram 46 para 84). Atenção: o termo constante e os lineares são colineares com Σx_i = k — usar `lstsq` (posto mínimo) como no exemplo e documentar. Relatar RMSE, correlação e a posição do ótimo real no ranking aproximado.
- **(6b) Alternativa exata, sem regressão** (para comparar): como `D_jk(x) = Σ_i d_i,jk x_i` é linear,
  `H(x) = Σ_{(j,k)∈P*} w_jk (T − D_jk(x))² + λ(Σx_i − k)²`
  já é quadrática. T = alvo (por exemplo, o ótimo clássico) e w_jk dá mais peso aos pares mais fracos. Penaliza quem fica abaixo de T, mas também quem passa de T (limitação, discutir).
- Penalidade: escolher λ maior que a maior variação de −Q ao trocar um bit (λ > max|Δ|), não fixo em 0,01. Com mixer XY a restrição é dura no circuito ideal, mas λ importa para o baseline RX e para o hardware.
- Normalizar H (dividir por max|coef|) antes do QAOA para γ ficar em escala O(1).

### Etapa 7 — Ising e Hamiltoniano
- Mesmas fórmulas do exemplo, vetorizadas. Validar QUBO = Ising nas 2ⁿ configurações.
- `SparsePauliOp` (atenção à ordem little-endian do Qiskit, como no exemplo).
- Opcional: truncar |J_ij| pequenos para reduzir portas RZZ no hardware; medir o efeito no ranking.

### Etapa 8 — QAOA (simulação ideal)
- Estado inicial: **estado de Dicke |D^n_k⟩** com circuito dedicado (Bärtschi–Eidenbenz, O(n·k) CNOTs), no lugar de `StatePreparation`. Validar contra StatePreparation em statevector.
- Custo: RZ(2γh_i), RZZ(2γJ_ij).
- Mixer: XY em cadeia (como o exemplo) e XY em anel; comparar.
- p = 1, 2, 3. Inicialização: varredura em grade (γ, β) para p = 1 e depois interpolação (INTERP) para p maior; COBYLA com vários pontos iniciais.
- Baseline: mixer RX + H⊗n (protótipo do exemplo) para mostrar o ganho de preservar a cardinalidade.
- Métricas (avaliar sempre com a função **original**, não com a aproximação): P(ótimo do pool), P(top-10), razão de aproximação E[D]/D*, E[D] vs média uniforme, posição do ótimo.

### Etapa 9 — Hardware IBM: fora do escopo
- Decisão: o trabalho fica só em simulação. Sem IBM Runtime, sem transpilação para backend.

### Etapa 10 — Entregáveis
- Notebook organizado + figuras: rede Net3 com sensores escolhidos destacados, curva D vs k, regressão aproximado × original, paisagem (γ, β), histogramas ideal × ruidoso × hardware.
- Tabela final: clássico global, clássico no pool, QAOA ideal (p = 1..3), QAOA ruidoso, hardware.

## 4. Decisões em aberto (para alinhar com o enunciado/professor)
1. Qual o k (número de sensores)? Fixo pelo enunciado ou escolhido pela curva?
2. Os sensores podem ficar em qualquer um dos 92 nós ou só nos 50 com cenário?
3. Qual objetivo adotar para resolver a degenerescência: (A) pares discrimináveis, (B) zonas ou (C) quantil?
4. Quantos qubits / qual backend IBM está disponível (cota)?
