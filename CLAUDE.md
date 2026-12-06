# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## O que é este projeto

Trabalho final de disciplina: escolher onde instalar sensores de pressão na rede de água EPANET **Net3** (92 nós, 50 episódios de vazamento, 1 ano de dados horários) usando otimização quântica (QUBO → Ising → QAOA e variantes), **só em simulação** (Qiskit Aer, sem hardware IBM). Tudo é escrito em português, e o resultado final vira um artigo (o `enunciado.md` com a estrutura exigida não está no repositório).

O ponto de partida é o exemplo do professor para a rede Net1 (`exemplo/Copy_of_Implementacao_Sensores_Net1_organizado.ipynb`, fora do repositório). O Net3 segue a mesma linha de raciocínio (sensibilidade → discriminação → QUBO → Ising → QAOA), mas com correções que o exemplo não precisava. O exemplo tem uma API key da IBM num comentário: nunca copiá-la nem reproduzir esse padrão.

## Documentos principais (ler antes de mudar a metodologia)

- [docs/PLANO_Net3.md](docs/PLANO_Net3.md) — o plano original. Seção 1 dissecando o exemplo Net1 e listando os erros dele que não devem ser repetidos; seção 2 com o diagnóstico do Net3 (ciclo diário, vazamentos sobrepostos, nós ruidosos de bomba, degenerescência do maximin); seção 3 com as etapas planejadas. Partes do plano foram superadas por decisões posteriores: quando houver conflito, vale o `DECISOES.md`.
- [docs/DECISOES.md](docs/DECISOES.md) — registro de **todas** as decisões metodológicas, numeradas D01…D31 (contexto, decisão, porquê, alternativas, evidência, status). É a fonte de verdade e a base da seção de Metodologia do artigo. O código e o markdown dos notebooks citam esses códigos (`# D09: ...`). Ao final há "Decisões ainda pendentes".
- [docs/RELATORIO_GRUPO_Net3.md](docs/RELATORIO_GRUPO_Net3.md) — relatório de acompanhamento para o grupo, em linguagem acessível, com os resultados até as rodadas de 22 qubits. Útil para saber rapidamente o estado atual e os números já obtidos.
- [docs/DescricaoTrabalho.pdf](docs/DescricaoTrabalho.pdf) — descrição do trabalho.
- [docs/Planejamento.md](docs/Planejamento.md), [docs/Estudo.md](docs/Estudo.md) — planejamento e notas de estudo do grupo.
- [docs/SelecaoDeNos.md](docs/SelecaoDeNos.md) — notas sobre seleção dos nós relevantes (mínimo de sensores), testadas no exemplo de 9 nós (`datasets/net2_9nodos.csv`).

**Regra do projeto:** toda nova decisão metodológica ganha uma entrada `Dxx` no `DECISOES.md` com justificativa didática, e o código/markdown do notebook referencia esse código. Nenhum parâmetro "mágico" fora da célula de configuração.

## Estrutura e fluxo de dados

```
trabalho/
  datasets/main_dataset.csv             # Net3, formato longo: (tempo_seg, node) -> pressao, leak_demand, vazamento_ativo, severidade
  datasets/net2_9nodos.csv              # rede pequena de 9 nós (estudo de seleção de nós)
  net3_inp/Net3.inp                     # topologia/coordenadas (lida por parser próprio, sem WNTR)
  notebooks/                            # fonte = .py no formato "percent" (# %% / # %% [markdown])
  saidas/                               # .pkl intermediários + figuras/ (cenário de sensor principal, σ = 0,10 m)
  saidas_melhor/                        # mesma cadeia no cenário de sensor "melhor" (σ = 0,04 m, D26) + logs de execução
  saidas/pool_podado/                   # notebooks 01–03 no pool podado por regressão (D29, FONTE_POOL=podado) + logs
  saidas/pipeline/                      # figuras, resultado e log do notebook único da pipeline oficial (D31)
```

**Notebook de entrega (D31):** `pipeline_Net3` roda a pipeline oficial inteira num só notebook, sem ler nenhum `.pkl`: dados → guloso clássico → pool sem circularidade (estático D25 → coletivo D27 → poda por regressão D29, 22 qubits) → QUBO com k livre (F2 + calibração) → QAOA Opção B com varredura de P (D30) → comparação com o acaso de mesmo orçamento → auditoria pelo mínimo exato (programação inteira, D32) e tabela-resumo. Baixa o CSV e o `Net3.inp` do GitHub se não os achar localmente e instala o Qiskit se faltar (Colab). `MODO_RAPIDO = True` roda só P ∈ {4, 8}. Grava em `saidas/pipeline/`. É o notebook que o avaliador roda; os notebooks 00–03 continuam como registro dos estudos.

Os notebooks 00–03 formam uma cadeia; cada um lê os `.pkl` do anterior em `saidas/`:

| notebook | papel | lê | grava |
|---|---|---|---|
| `00_base_Net3` | dados → referência sem ciclo diário → matriz de sensibilidade A → detectáveis/distinguíveis → guloso clássico (baseline, 13 sensores) → pool de 22 candidatos (= qubits); pools sem circularidade (D25, D27, D28) e poda por regressão do pool coletivo para 22 nós (D29) | CSV, INP | `base_net3.pkl` |
| `00b_comparacao_pools_sensor_Net3` | compara os critérios de pool (adaptativo D20, estático D25, coletivo D27, campeões D28) nos cenários σ = 0,10 e 0,04 m (D26) e audita o mínimo exato em cada pool (D17) | `saidas/` e `saidas_melhor/base_net3.pkl` | `comparacao_pools_sensor.pkl` |
| `01_formulacao_QUBO_Net3` | compara formulações QUBO (F1–F4); adota F2 (regressão quadrática ponderada em amostra aleatória, k fixo) + penalidade λ(Σx−k)²; `FONTE_POOL` escolhe o pool (adaptativo, estático ou podado) | `base_net3.pkl` | `qubos.pkl`, `formulacoes_qubo.*` |
| `02_QAOA_opcao_A_Net3` | Opção A: k fixo, estado de Dicke + mixer XY, varre k | `qubos.pkl`, `base_net3.pkl` | `qaoa_opcao_A.pkl` |
| `03_QAOA_opcao_B_Net3` | Opção B: k livre, preço por sensor; grava as amostras e as configurações viáveis medidas (nós escolhidos) | `qubos.pkl`, `base_net3.pkl` | `qaoa_opcao_B.pkl` |
| `04_deteccao_exata_Net3` (planejado, ainda não está no repositório) | volta ao enunciado literal (só detecção): Hamiltoniano exato, instâncias de 8 e 19 qubits, QAOA / VQE-CVaR / LR-QAOA | `base_net3.pkl` | `deteccao_exata.pkl` |

Conceitos que atravessam vários arquivos:
- **Cenários de sensor (D26)**: `CENARIO_SENSOR` ("bom" = σ 0,10 m → `saidas/`; "melhor" = σ 0,04 m → `saidas_melhor/`) fica na célula de configuração de cada notebook e aceita a variável de ambiente de mesmo nome. Os notebooks 00–03 têm de rodar no mesmo cenário (01–03 conferem). Os números abaixo (25 vazamentos, 325 pares, 13 sensores) são do cenário principal; no "melhor" são 32, 528 e 16. Não fixar k = 13 no código: as faixas de k derivam de `K_BASE = len(BASE["baseline_rede"])`.
- **Fonte do pool (D25, D29)**: `FONTE_POOL` ("adaptativo" padrão, "estatico", "podado") fica na configuração dos notebooks 01–03 e aceita a variável de ambiente de mesmo nome. Fonte diferente da padrão grava `qubos.pkl`, `qaoa_opcao_*.pkl` e figuras em `saidas/pool_<fonte>/`; 02/03 conferem que `qubos.pkl` é da mesma fonte. O pool podado (D29) é o único de 22 nós sem circularidade.
- **Cenário nulo**: os 25 vazamentos detectáveis + "sem vazamento" geram 325 pares; detectar = distinguir j do nulo, então uma única matriz `d` (22 × 325) cobre detecção e distinção.
- **Violação** `V(x) = Σ_p max(0, τ − D_p(x))`, τ = 9 (3σ, σ = 0,1 m). Viável ⟺ V = 0. O QUBO usa uma aproximação `V̂`; qualquer resposta do QAOA tem que ser **auditada com a V verdadeira**.
- **Circularidade (D17)**: o gabarito por força bruta não pode ser usado para construir o problema (pool, regressão, parâmetros). Só aparece na auditoria, separada, no fim.
- Ordem little-endian do Qiskit ao converter bitstrings ↔ nós.

## Comandos

Ambiente local em `.venv` (Python 3.12, qiskit 2.x, qiskit-aer, numpy, pandas, scipy, matplotlib). O alvo final é o Google Colab com 12 GB de RAM: manter memória e qubits dentro disso (MAX_QUBITS = 22).

Rodar um notebook localmente (precisa estar dentro de `notebooks/` para os caminhos relativos funcionarem; fora do Jupyter o matplotlib usa backend Agg):

```bash
cd trabalho/notebooks && ../../.venv/bin/python 00_base_Net3.py
```

No cenário de sensor "melhor" (D26), rodar 00 → 01 → 02 → 03 com a variável de ambiente (02 leva ≈ 40 min e 03 ≈ 20 min nesta máquina):

```bash
cd trabalho/notebooks && CENARIO_SENSOR=melhor ../../.venv/bin/python 00_base_Net3.py
```

Rodar 01 → 03 no pool podado por regressão (D29) sem sobrescrever o pool adaptativo (saídas em `saidas/pool_podado/`; 02 ≈ 24 min, 03 ≈ 15 min):

```bash
cd trabalho/notebooks && for nb in 01_formulacao_QUBO_Net3 02_QAOA_opcao_A_Net3 03_QAOA_opcao_B_Net3; do FONTE_POOL=podado ../../.venv/bin/python $nb.py; done
```

Rodar o notebook único da pipeline oficial (D31; ≈ 25 min aqui, a maior parte no QAOA):

```bash
cd trabalho/notebooks && ../../.venv/bin/python pipeline_Net3.py
```

Criar o `.venv` (não versionado), se não existir:

```bash
python3 -m venv .venv && .venv/bin/pip install "qiskit>=2,<3" qiskit-aer numpy pandas scipy matplotlib pyarrow
```

Editar sempre o `.py` e regenerar o `.ipynb`:

```bash
cd trabalho/notebooks && ../../.venv/bin/python py2ipynb.py 02_QAOA_opcao_A_Net3.py 02_QAOA_opcao_A_Net3.ipynb
```

No Colab, cada notebook monta o Drive e usa `PASTA_PROJETO = /content/drive/MyDrive/trab_final_net3` (CSV em `datasets/main_dataset.csv`, INP na raiz dessa pasta, saídas em `saidas/`). A detecção é por `"google.colab" in sys.modules`; manter esse bloco ao criar notebooks novos.

Cuidado com a amostragem por rejeição do notebook 01 (`amostrar`): ela trava se C(22, k) for menor que o tamanho da amostra; por isso `K_TESTE` é filtrado por `comb(N, k)`.

Não há testes nem lint; a validação é feita dentro dos notebooks (ex.: QUBO = Ising = avaliação direta em todas as configurações, diagonal do `SparsePauliOp` vs. QUBO).

`entrega_grupo_Net3.zip` é um pacote de entrega gerado a partir de `trabalho/` + docs; regenerar se a entrega mudar.
