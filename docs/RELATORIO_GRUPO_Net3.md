# Sensores de vazamento na rede Net3 via QUBO e QAOA: o que foi feito até as rodadas de 22 qubits

Documento de acompanhamento para o grupo. Vai do início (leitura dos dados) até a primeira bateria de QAOA com 22 qubits. Cada decisão tem um código (D01, D02, …) que remete ao registro completo em [DECISOES.md](DECISOES.md). Os scripts estão em `../trabalho/notebooks/` e as figuras em `../trabalho/saidas/figuras/`.

---

## Resumo

- **Pergunta**: qual o menor número de sensores de pressão, e em quais nós, para **detectar** os vazamentos da rede Net3 e **distinguir** um vazamento do outro.
- **Dados**: 92 nós, 360 dias de simulação horária, 50 episódios de vazamento (um por nó).
- **Filtragem**: removemos o ciclo diário de pressão comparando cada hora com a mesma hora dos dias vizinhos sem vazamento. Com ruído de sensor de 0,1 m e limiar de 3σ, **25 dos 50 vazamentos são detectáveis**. Os outros 25 não alteram nenhuma pressão o suficiente, qualquer que seja a posição dos sensores.
- **Sensor melhor (D26)**: refizemos tudo com o sensor mais exato encontrado no mercado (σ = 0,04 m). Ficam **32** vazamentos detectáveis e o guloso precisa de **16** sensores: o sensor melhor pede **mais** sensores, porque passa a enxergar mais vazamentos que precisam ser separados (seção 10).
- **Melhor resposta clássica**: **13 sensores** detectam e distinguem os 25 vazamentos detectáveis (heurística gulosa com busca local). Não está provado que 13 é o mínimo.
- **Setorização**: testamos 3 setores e "B / resto". Para o objetivo de mínimo de sensores, ela **piora** o resultado (16 e 21 sensores, contra 13 na rede inteira).
- **QUBO**: a restrição exata ("cada par separado por pelo menos τ") exigiria cerca de 3 260 qubits de folga. Por isso a função foi **aproximada por uma regressão quadrática**, ajustada numa amostra aleatória de configurações.
- **QAOA, Opção A — k fixo, mixer XY (22 qubits, Qiskit Aer)**:
  - Encontrou configurações viáveis com 13 sensores, mas na mesma taxa de um sorteio aleatório.
  - Com 14 sensores e 2 camadas, produziu **2,9× mais** soluções viáveis que o sorteio.
- **QAOA, Opção B — preço por sensor, mixer R_X (22 qubits, Qiskit Aer)**:
  - Com preço baixo (P = 1), o QAOA mirou poucos sensores (k ≈ 10–11) e ficou **pior** que o sorteio.
  - Com preço alto (P = 4, 2 camadas), produziu **≈17× mais** soluções viáveis que o sorteio (851 contra 49 em 2000 amostras) — o melhor resultado das duas opções.
  - Nenhum método, em nenhuma das duas opções, encontrou solução com 12 sensores.
- **Ressalva sobre os 22 qubits**: o pool de 22 candidatos não vem de enumeração exaustiva, mas é construído pela **mesma heurística gulosa (adaptativa)** que acha os 13 sensores, só que com uma meta mais folgada — por isso ele **já contém uma solução de 13 por construção** (seção 5.4, D13, D17). Testamos um critério estático (sem etapa adaptativa) para evitar isso, e ele precisa de 32 a 85 nós para ser viável — mais do que cabe em qubits simuláveis (seção 5.5, D24/D25). Então o QAOA (A e B) opera só dentro desse pool adaptativo: ele mostra que consegue **amostrar** a solução de 13 com mais eficiência que um sorteio aleatório no mesmo espaço, mas não é uma confirmação independente, fora desse espaço, de que 13 é o mínimo real entre os 88 candidatos — isso continua sendo só o resultado da heurística clássica (D20). **Atualização (D25)**: o critério estático, embora grande demais para o QAOA, foi reconstruído com código reprodutível e, usado por inteiro (sem truncar em 22), também encontra 13 sensores — uma confirmação clássica **independente** do pool adaptativo, mesmo sem envolver o QAOA. **Atualização (D32)**: acrescentando ao ranking estático um termo de **complementaridade** entre pares de candidatos restrito aos pares mais difíceis, o critério passa a caber em 22 qubits sem nenhuma etapa adaptativa — o primeiro a conseguir isso — com um custo pequeno de qualidade (14 sensores, não 13). Essa variante ainda não alimentou o QAOA nesta entrega (seção 5.9).
- **Pool de 22 sem circularidade (D29)**: a regressão quadrática, ajustada em configurações sorteadas, aponta os nós redundantes do pool coletivo de 29 (seção 5.6). Cortando os 7 mais redundantes sobram **22 nós que ainda contêm a solução de 13** (confirmado pelo mínimo exato; cortes ao acaso só mantêm o 13 em 19% das vezes). Rodando a QUBO e o QAOA nesse pool, as duas opções encontram soluções de **13 sensores**, e a Opção B produz **13× mais** soluções viáveis que o sorteio com P = 4 (301 contra 23). Varrendo o preço P até 16 (D30, seção 9.3), P alto dá ainda mais viáveis, mas com mais sensores; somando todas as execuções, o QAOA tem 8× mais viáveis que o acaso com o mesmo total de shots, e 5× mais com 13 sensores. As soluções medidas são várias e diferentes, sempre com o núcleo 15, 113, 127, 129, 131, 143 (seção 5.8).
- **Notebook de entrega (D31, seção 12)**: `notebooks/pipeline_Net3` roda a pipeline oficial inteira num só notebook, pronto para o Colab (baixa os dados do GitHub e instala o Qiskit): dados → guloso clássico (13) → pool sem circularidade (32 → 29 → 22) → QUBO com k livre → QAOA com varredura de P. Nele, o QAOA também chega a 13 sensores e tem ≈ 10× mais viáveis que o acaso com o mesmo total de shots, mas o 13 aparece só 2 vezes em 20 000 shots: a vantagem no mínimo depende da amostra que ajusta a QUBO.

---

## 1. Ponto de partida: o exemplo do Net1

O exemplo (`exemplo/Copy_of_Implementacao_Sensores_Net1_organizado.ipynb`, 9 nós) segue esta cadeia:

> dataset → efeito de cada vazamento em cada nó → distância entre "impressões digitais" de vazamentos → objetivo maximin (maximizar a separação do pior par) → regressão quadrática (QUBO) → Ising → QAOA com estado inicial de k sensores, mixer XY em cadeia e otimizador COBYLA.

Aproveitamos essa estrutura e corrigimos problemas que encontramos no exemplo, listados em [PLANO_Net3.md](PLANO_Net3.md):

- A janela de vazamento usava `>` e `<` estritos e perdia as bordas.
- A referência de "pressão normal" era a média anual, o que confunde horário de pico com vazamento (seção 3.3).
- A penalidade λ = 0,01 era pequena demais para garantir k sensores.
- O ângulo ótimo γ ≈ −9,13 era consequência de coeficientes sem normalização.
- Havia uma **chave de API da IBM** num comentário do notebook. Ela deve ser revogada e nunca deve ficar em notebook.

---

## 2. Os dados e o mapa

### 2.1 Como o CSV é lido (D01)

O arquivo `../trabalho/datasets/main_dataset.csv` (antes nomeado `dataset_vazamentos_12meses_Net3.csv`) tem 794 972 linhas, igual a 92 nós × 8 641 horas. Cada linha é *(hora, nó) → pressão*.

| coluna | significado |
|---|---|
| `tempo_seg` | segundos desde o início, de hora em hora (0 a 360 dias) |
| `node` | número do nó |
| `pressao` | pressão no nó (m) |
| `leak_demand` | vazão perdida **naquele** nó (m³/s); 0 se ele não vaza |
| `vazamento_ativo` | True só nas linhas do nó que está vazando |
| `severidade` | Pequeno, Médio ou Grande |

O ponto central: quando o nó *j* vaza, só as linhas de *j* ficam `True`, mas a **pressão dos outros nós também muda**. Todo o trabalho se apoia nessa mudança. O script converte o arquivo em duas tabelas largas (8 641 horas × 92 nós), uma de pressão e outra de vazamento ativo.

**Episódios** (notebook 00, seção 2):
- 50 episódios, um por nó.
- Há sobreposição: 205 horas com 2 vazamentos simultâneos e 9 horas com 3.

### 2.2 Coordenadas e separação em setores (D02, D03)

O CSV não tem coordenadas e a imagem `Rede NET3.png` não tem rótulos. Baixamos o arquivo oficial do EPANET, `Net3.inp` (em `../trabalho/net3_inp/`), e lemos as seções `[COORDINATES]`, `[PIPES]`, `[PUMPS]`, `[TANKS]` e `[CONTROLS]` com a função `ler_inp`.

- Os 92 *junctions* do `.inp` coincidem **exatamente** com os 92 nós do CSV, e as coordenadas reproduzem a imagem fornecida.
- Com isso, a função `desenhar_rede` desenha a rede com qualquer coloração. Figura `01_mapa.png`.
- Sensores só podem ir nas 92 junções, porque são os únicos pontos com dados de pressão. Tanques e reservatórios ficam de fora.

Esse mapeamento foi o que tornou possível pensar em setorização (seção 4).

---

## 3. Filtragem dos dados (notebook `00_base_Net3`)

### 3.1 Nós de bomba excluídos (D04)

Os nós 10, 60, 61 e 601 ficam junto às bombas. A pressão neles salta quando a bomba liga ou desliga (σ ≈ 13 m nos nós 61 e 601):
- a bomba do Lake segue um horário (liga à 1 h e desliga às 15 h);
- a bomba do River é comandada pelo nível do Tanque 1.

Um sensor nesses nós mediria a bomba, não o vazamento. Eles **não podem receber sensor**, mas os vazamentos que ocorrem neles continuam como cenários.

### 3.2 Aquecimento da simulação descartado (D05)

Nos dias 0 e 1 a simulação ainda se estabiliza, a partir dos níveis iniciais dos tanques, e aparecem picos que não se repetem. Esses dias não entram na referência de operação normal. Figura `../trabalho/explica_ciclo_diario.png`.

### 3.3 A descoberta principal: o ciclo diário (D06)

A pressão de cada nó sobe e desce todo dia (consumo de dia e de noite, tanques enchendo e esvaziando), com amplitude mediana de **5,7 m**. O efeito de um vazamento é bem menor: Grande ≈ 1,2 m, Médio ≈ 0,4 m, Pequeno ≈ 0,05 m.

Comparar com a média anual, como no exemplo, confunde horário de pico com vazamento.

**Solução.** A pressão esperada no nó *i* e na hora *t* é a **mediana** da pressão do mesmo nó, na **mesma hora do dia**, nos 7 dias anteriores e nos 7 posteriores **sem vazamento**. O **resíduo** é medida − esperada.

Por que cada escolha:
- **mesma hora**: remove o ciclo diário;
- **±7 dias**: acompanha mudanças lentas ao longo do ano;
- **mediana**: ignora picos isolados.

**Evidência de que funciona:**
- Os dados são simulados **sem ruído**: dois dias normais consecutivos diferem em cerca de 0,0001 m, então o ciclo é perfeitamente repetível.
- Teste de outliers (pontos que se afastam do padrão):
  - na pressão bruta, só **19,7%** deles caem em horas de vazamento, praticamente o acaso (18,6% das horas têm vazamento);
  - no resíduo, **69,4%** caem em horas de vazamento.
- Figura `02_ciclo_diario.png`.

**Alternativas exploradas e descartadas:**
- *Mínimo de pressão por nó*: o mínimo anual cai durante um vazamento em 87 dos 92 nós, mas concentrado em cerca de 9 vazamentos grandes. Dá uma relação nó→vazamento, não a matriz completa.
- *Média por hora do dia sobre o ano todo*: não acompanha a variação sazonal.

### 3.4 Efeito de cada vazamento em cada nó, ΔP (D07)

**ΔP_ij** é a **mediana do resíduo** do nó *i* nas horas em que **só** o vazamento *j* está ativo ("horas limpas").

- A mediana ignora os picos de ±4 m causados pela mudança de horário das bombas durante um vazamento.
- Usar só horas limpas evita atribuir a *j* o efeito de outro vazamento simultâneo.
- Cinco cenários têm menos de 3 horas limpas: 257, 111, 171, 193 e 119. Para eles usamos todas as horas do episódio e marcamos o cenário como "contaminado".

**Verificação cruzada**: uma regressão de superposição (ΔP = Σ a_j · 1[j ativo]) concorda com a mediana, com correlação mediana de 0,93. As discordâncias são justamente os cenários contaminados e os Pequenos.

### 3.5 Escala do ruído e matriz de sensibilidade A (D08)

Como os dados não têm ruído, o desvio "natural" de cada nó é ≈ 0 e não serve de escala (o exemplo dividia por ele). Adotamos um **ruído de sensor uniforme σ = 0,1 m**, cerca de 0,1% do fundo de escala de um transdutor de 100 m.

**De onde vem esse número.** Transdutores de 0–10 bar (≈ 0–102 m) têm exatidão de ±0,04% do fundo de escala (o melhor encontrado, ≈ ±0,04 m) a ±0,5% (sensores industriais comuns, ≈ ±0,5 m); a faixa mais frequente é 0,25–0,5%. Na literatura de redes de água há quem assuma σ = 0,5 m. A exatidão de catálogo inclui o offset do sensor, que se cancela no nosso ΔP (cada sensor é comparado com ele mesmo em outros dias), então o erro que importa aqui tende a ser menor que o de catálogo. Resumo: 0,1 m é um sensor **bom**, não típico. Por isso rodamos também um segundo cenário com o melhor sensor (σ = 0,04 m, seção 10).

A matriz de sensibilidade é **A_ij = ΔP_ij / σ**: quantos desvios de ruído o vazamento *j* provoca no nó *i*. Figura `03_matriz_A.png`.

### 3.6 Detecção e distinção (D09)

- **Detecção**: um sensor no nó *i* acusa o vazamento *j* se |A_ij| ≥ 3, ou seja, um desvio de 3σ = 0,3 m.
- **Distinção**: com os sensores S, a distância entre os vazamentos *j* e *k* é D_jk(S) = Σ_{i∈S} (A_ij − A_ik)². O par é distinguível se D_jk ≥ **τ = 9**, isto é, se as impressões digitais diferem por pelo menos 3σ.

**Resultado:**
- **25 de 50 vazamentos são detectáveis**: 11 Grandes, 11 Médios e 3 Pequenos.
- Sensibilidade ao σ: 32 detectáveis com 0,04 m (melhor sensor), 29 com 0,05 m, 25 com 0,1 m, 17 com 0,2 m e só 9 com 0,5 m (sensor comum).
- **Os indetectáveis não aparecem nem no próprio nó que vaza.** Em 22 dos 25, a maior queda de pressão em qualquer nó, inclusive no próprio nó do vazamento, fica abaixo de 0,3 m (0,03–0,16 m nos Pequenos, até 0,25 m nos Médios). A vazão dos Pequenos é ≈ 25× menor que a dos Grandes. A queda existe na simulação (que não tem ruído), mas fica abaixo do que um sensor real separaria do ruído numa leitura.
- **Por que 3σ**: com ruído gaussiano, uma leitura normal passa de 3σ por acaso ≈ 0,13% das vezes (≈ 12 alarmes falsos por ano por sensor, em leituras horárias); com 2σ seriam ≈ 200 por ano.
- **Limitação**: o critério olha cada leitura isolada. Um vazamento dura em média ≈ 40 h, e a média de várias leituras reduz o ruído (24 h → 5× menos). Com essa agregação, parte dos indetectáveis passaria do limiar; não exploramos isso.
- Três vazamentos Grandes ficam indetectáveis:
  - 60 e 601, porque só os nós de bomba os enxergavam;
  - 161, porque fica perto do Tanque 1, cujo nível fixa a pressão local.

Os 25 vazamentos indetectáveis ficam fora da otimização e são relatados como **limitação física** da instrumentação (D10).

---

## 4. Setorização (D12)

**Ideia.** Dividir a rede em setores e resolver cada um como uma rede menor.

**Como agrupamos.** Pelo **padrão de resposta aos vazamentos**: dois nós ficam juntos se "veem" os mesmos vazamentos com intensidades proporcionais. A distância é 1 − |cos| entre as linhas normalizadas de A, e o agrupamento é hierárquico por ligação média (função `agrupamento_hierarquico`, escrita em numpy).

Outros critérios testados e descartados:
- **correlação das pressões normais**: os tanques acoplam a rede e sai um bloco único de 79 nós;
- **distância de tubulação a partir dos tanques**: gera setores geográficos, mas com sinal menos "puro".

**Setores obtidos.** A hierarquia estável tem 4 grupos:
- centro/noroeste (Tanque 1);
- sul (Tanque 2);
- zona do Tanque 3;
- ramal do extremo nordeste (nós 15 e 139–149).

O ramal tem só 7 nós e é vizinho da zona do Tanque 3 na tubulação, então os dois foram unidos. Resultado: **A** com 42 nós, **B** com 18 e **C** com 28. Figura `04_setores.png` (também `../trabalho/setores_Net3.png`).

- **Fronteira**: um vazamento entra em todo setor que concentra pelo menos 20% da energia do seu sinal (Σ A²).
- **Pureza mediana**: 0,95 com 3 setores e 0,99 com B / resto.

**Resultado (rede inteira = 13 sensores):**

| estratégia | sensores por setor | total depois do reparo |
|---|---|---|
| 3 setores | A: 6, B: 4 (B sozinho é inviável), C: 5 | **16** |
| B / resto | B: 2 (inviável sozinho), resto: 19 | **21** |

O reparo acrescenta sensores com o algoritmo guloso, na rede inteira, até cobrir os pares que faltam.

**Por que a setorização piora:**
- nenhum setor cuida dos pares formados por vazamentos de setores diferentes;
- vazamentos grandes não são locais (um vazamento Grande altera mais de 1σ em dezenas de nós);
- um setor pode nem ser viável sozinho: em B há um par que nem todos os sensores de B juntos separam.

**Conclusão**: a setorização foi avaliada e **descartada** para o objetivo de mínimo de sensores. O QAOA trabalha com a rede inteira.

---

## 5. Testes determinísticos para achar o ótimo

### 5.1 Primeira formulação: k fixo e maximin (D10, D11, D14)

No início seguimos o exemplo: **dado k, maximizar a distância do pior par** (maximin).

- k = 1 a 3: por **força bruta**, testando todas as combinações.
- k ≥ 4: por algoritmo guloso e busca local, porque a força bruta fica inviável.

| k | vazamentos detectados | pares distinguíveis | vazamentos confundidos com outro |
|---|---|---|---|
| 1 | 12/25 | 67% | 24/25 |
| 3 | 22/25 | 90% | 20/25 |
| 6 | 25/25 | 96% | 13/25 |
| 10 | — | 99% | 5/25 |
| 12 (busca local) | 25/25 | 100% | 0/25 |

A tabela mostra que 3 sensores bastam para **detectar** quase tudo, mas não para **localizar**. Isso respondeu à dúvida sobre o k = 3 do exemplo.

### 5.2 Mudança de objetivo: o mínimo de sensores (D20)

O grupo esclareceu que o objetivo é o **menor número de sensores** que detecta e distingue. O problema passou a ser:

$$\min_x \sum_i x_i \quad\text{sujeito a}\quad D_{jk}(x) = \sum_i d_{i,jk}\,x_i \ge \tau \ \ \text{para todo par } (j,k)$$

com x_i = 1 se o nó *i* recebe sensor e d_{i,jk} = (A_ij − A_ik)².

**Truque do cenário "nulo"**: acrescentamos um cenário fictício "sem vazamento", com impressão digital zero. Distinguir *j* do nulo é exatamente **detectar** *j*. Assim uma única regra cobre as duas exigências: 25 vazamentos + nulo = 26 cenários, que formam **325 pares**.

**Violação**: V(x) = Σ_pares max(0, τ − D_jk(x)). Ela vale zero exatamente quando todos os pares estão separados (configuração **viável**).

Esse é um problema de "cobertura de testes", da família NP-difícil.

### 5.3 Linha de base clássica: 13 sensores

Funções `guloso_cobertura` e `enxugar`:

- **Guloso**: acrescenta sempre o sensor que mais aumenta Σ_pares min(D_jk, τ), até todos os pares atingirem τ. Essa função é submodular, então o guloso tem garantia de aproximação logarítmica (Wolsey, 1982).
- **Busca local**: remove sensores redundantes e tenta trocar dois sensores por um.

**Resultado: 13 sensores**, nos nós **15, 111, 121, 127, 129, 131, 184, 195, 209, 215, 225, 243 e 253**. Figura `05_guloso.png`.

Observações:
- 95% dos pares podem ser separados por um único sensor; os outros 5% exigem a soma de vários.
- Isso é um **limite superior**: o mínimo verdadeiro não foi provado.

### 5.4 Por que a força bruta deixou de construir o problema (D17)

No começo, a força bruta ajudava a **montar** o problema do QAOA:
- o conjunto de candidatos vinha das melhores soluções;
- a regressão (como no exemplo) era ajustada sobre **todas** as configurações.

Isso é **vazamento de informação**: quem enumera tudo já sabe a resposta, e o QAOA só a redescobriria.

**Decisão**: a força bruta passou a ser usada **só para auditar**, nunca para construir. A construção ficou assim:

- **Pool de 22 candidatos por "cobertura redundante"** (`pool_cobertura_redundante`):
  - roda o mesmo guloso com uma meta mais exigente, D_jk ≥ 2τ, e para em 22 nós;
  - não usa a solução, só a matriz d;
  - nós do pool: 15, 50, 103, 111, 121, 125, 127, 129, 131, 139, 141, 184, 195, 209, 217, 219, 225, 231, 243, 253, 255 e 257;
  - diagnóstico: o problema continua viável dentro do pool, e o guloso acha nele uma solução de 13 sensores (15, 111, 127, 129, 131, 139, 184, 195, 209, 217, 225, 243 e 253);
  - figura `06_pool.png`.
- **Por que 22**: um vetor de estado de 2²² amplitudes ocupa 67 MB e cabe com folga nos 12 GB do Colab.
- **Alternativa descartada**: o pool de "campeões" (nós mais frequentes entre os 3 melhores separadores de cada par) é viável, mas a melhor solução dentro dele tem 17 sensores.

### 5.5 O pool precisa ser adaptativo? Um critério estático foi testado e descartado (D24, D25)

A pergunta natural é: dá para escolher os candidatos por uma **estatística de cada nó**, calculada uma
única vez (sem nenhuma etapa que já "resolva" uma versão do problema de cobertura), para que o pool seja
justificado por análise de dados em vez de por limite de hardware — e, de quebra, deixe de ter a mesma
"família de algoritmo" da resposta final (ver ressalva da seção 9)?

Testamos: um ranking estático combinando (a) soma da contribuição de cada nó a todos os 325 pares e (b)
frequência do nó como "campeão" entre os pares mais difíceis de separar (quartil inferior de D_jk usando
os 88 candidatos inteiros). O pool é o prefixo desse ranking, e o **tamanho** também é decidido por dados
— paramos assim que o prefixo, usado por inteiro, já cobre todos os pares com folga R·τ. Os parâmetros
foram fixados antes de rodar (não escolhemos post-hoc a configuração mais conveniente), e o código está
versionado em `00_base_Net3.py` (seção 11.1) — a exploração original de D24 não tinha ficado no
repositório, só os números em texto; D25 reconstrói o experimento de forma reprodutível.

| critério | tamanho natural (sem corte de hardware) | viável se truncado em 22? | sensores necessários dentro do pool |
|---|---|---|---|
| atual — guloso **adaptativo** | 22 | sim | **13** (= gabarito) |
| estático, R = 1,00 | **25** | não | 14 |
| estático, R = 1,10 | 25 | não | 14 |
| estático, R = 1,25 | 30 | não | 14 (13 em parte das ordens, seção 5.6) |
| estático, R = 1,50 | 32 | não | **13** |
| estático, R = 2,00 | 37 | não | 13 |
| estático, R = 2,50 | 48 | não | 13 |
| estático, R = 3,00 | 85 | não | 13 |

Em nenhum R testado o ranking estático se aproximou de 22 nós, e truncar qualquer um deles em 22 produz
um pool **inviável** — nem todos os 22 juntos separam todos os pares.

*Correção (05/12/2026):* uma versão anterior desta tabela dizia que R = 1,00 dava 26 nós e exigia os 26
como sensores ("sem folga"), e que R = 1,10 e 1,25 davam 27 e 29 nós. Rodando de novo o notebook 00 com o
código versionado, esses valores não se reproduzem; a tabela acima traz os da reexecução (D25).

**O que são o limiar e o R, sem fórmulas.** Cada sensor mede pressão com uma pequena oscilação (ruído),
como uma balança que nunca fica totalmente parada. O **limiar** diz quando os sensores conseguem
diferenciar dois vazamentos: a diferença que eles enxergam entre os dois tem que ser pelo menos três vezes
maior que essa oscilação; abaixo disso, pode ser só ruído. Essa é a regra da resposta final, e não muda.

O **R** só aparece antes, na hora de escolher os candidatos. Pense num time: antes de escalar os titulares
(os sensores finais), convoca-se um elenco (o pool). Se o elenco tem exatamente o necessário, não há o que
escolher; se tem sobra, dá para escalar um time menor. O R é a quantidade de sobra pedida: com R = 1, o
pool para de crescer assim que todos os seus nós **juntos** mal passam do limiar em cada par; com R = 1,5,
só para quando todos juntos passam com 50% de folga.

**Por que o ranking precisa de R: ele avalia cada nó sozinho.** A nota de cada nó é calculada **para o nó
isolado** — quanto ele ajuda os pares e quantas vezes é um dos melhores nos pares difíceis — sem olhar
quais outros nós já estão no pool. É uma nota de mérito **individual**, não de quanto o nó **completa** os
outros. Os pools são o começo da mesma lista, então o de 25 nós está inteiro dentro do de 32; mesmo assim,
o de 25 não contém nenhuma solução de 13, e o de 32 contém. Na reexecução, os 13 sensores achados no pool de 32 estão nas posições
1, 8, 9, 10, 17, 18, 20, 21, 24, 25, **29, 31 e 32** do ranking: três deles (nós 113, 143 e 184) estão no
fim da lista. Sem esses três, 6 pares de vazamentos ficam sem separar — e nenhum deles resolve esses pares
sozinho (o 113 separa 1 dos 6, o 184 separa 1, o 143 nenhum); só os três **combinados** fecham os 6. São
nós medianos individualmente, mas **complementares** ao grupo. Na analogia do time, o ranking ordena os
jogadores por gols marcados e deixa no fim da lista os que não brilham sozinhos mas fecham um buraco do
time. O R é o que deixa o pool crescer até alcançá-los sem recorrer a uma escolha adaptativa (que traria de
volta a circularidade).

**Leitura.** Cobrir os pares de vazamento depende de **complementaridade** entre sensores: dois nós
medianos juntos podem cobrir um par que nenhum dos dois cobre sozinho. Uma estatística por nó, isolada,
não enxerga essa complementaridade; só um critério **adaptativo** (que escolhe o próximo nó olhando o que
falta cobrir, dado o que já foi escolhido) consegue comprimir a cobertura para poucos nós. Por isso a
circularidade fraca do pool (seção 9, ressalva) **não é evitável** dentro do orçamento de ~22 qubits — não
é uma escolha arbitrária de implementação, é uma propriedade estrutural do problema. A narrativa honesta
não é "o pool veio só de análise de dados": é que testamos essa alternativa, ela custa mais que o dobro
dos candidatos simuláveis, e por isso aceitamos (e divulgamos) a circularidade fraca do critério atual.

**R pequeno não é de graça.** A tabela mostra um compromisso entre o tamanho do pool e a qualidade da
melhor solução contida nele: R = 1,00–1,10 dá o menor pool (25), mas a melhor solução dentro dele tem 14
sensores, não os 13 conhecidos; R = 1,25 cresce para 30 nós e, na ordem padrão, continua em 14. Só a partir de **R = 1,50** o diagnóstico
volta a achar a solução de 13 nessa ordem (a seção 5.6 mostra que o pool de 30 também contém uma solução
de 13, achada em parte das ordens). Por isso o R "oficial" não
foi escolhido como o menor da lista testada (o que seria uma escolha de conveniência, não de qualidade),
e sim como **o menor R cujo diagnóstico recupera o mesmo número de sensores da linha de base da rede
inteira** — nesta grade, R = 1,5.

**Mas o experimento não foi em vão.** No R escolhido por esse critério, rodar o guloso dentro do pool
estático (usado por inteiro, sem truncar) devolve os mesmos **13 sensores** da linha de base da rede
inteira. Esse pool não compartilha a família de algoritmo da resposta final, então essa coincidência é uma
confirmação **independente** de que 13 sensores bastam — ela não prova que 13 é o mínimo absoluto entre
os 88 candidatos (isso continua conjectura, D20), mas descarta a hipótese de que "13" fosse um artefato
específico do guloso que constrói o pool de 22. Essa validação é puramente clássica: o pool estático (32
qubits) é maior do que coube rodar em QAOA nesta entrega, e fica como plumbing pronto (`FONTE_POOL` no
notebook 01) para quando houver memória/GPU suficiente.

**GPU não resolve sozinha.** Avaliamos rodar esse pool de 32 qubits no runtime de GPU do Colab: o
`AerSimulator(device="GPU")` é só uma troca de parâmetro, mas o laço de otimização da Opção B
(`03_QAOA_opcao_B_Net3.py`) calcula a energia **exatamente**, enumerando os 2ᴺ estados em arrays numpy
comuns (`BITS`, `PESO`, `E`) — isso roda na CPU (RAM do sistema), não na GPU. Em N = 32 isso sozinho já
passaria de 200 GiB de RAM, muito antes de o simulador quântico virar o gargalo. Rodar nesse pool exigiria
primeiro reescrever esse laço para amostragem por shots, não só trocar de hardware.

### 5.6 Reordenar os 32 pela contribuição ao grupo (D27)

O ranking da seção 5.5 dá nota a cada nó sozinho. Aqui damos nota pelo que o nó **acrescenta ao grupo**,
para tentar encolher o pool de 32 sem perder a solução de 13 e sem voltar à circularidade. A regra para
não ser circular: a nota de todos os nós é calculada de uma vez, sem depender de nenhum nó já escolhido.
O método olha combinações de nós, mas não monta nenhuma solução.

**Dois critérios.**
- **Shapley** (da teoria dos jogos, feito para dividir o mérito de um time): sorteamos uma ordem dos 32
  nós e vamos ligando um a um, anotando quanto cada um acrescentou à separação dos pares. Repetimos com
  50 000 ordens e tiramos a média. Quem só repete o que os outros já fazem acrescenta pouco; quem fecha um
  buraco acrescenta muito.
- **Insubstituibilidade**: para cada par de vazamentos, vemos que fatia da separação cada nó segura. Um
  par que poucos nós separam dá fatias grandes a esses poucos. Somamos as fatias de todos os pares.

**Um achado no caminho: o diagnóstico depende da ordem das linhas.** O guloso que conta "quantos
sensores bastam dentro do pool" desempata pelo primeiro nó da tabela. O mesmo conjunto de nós pode dar 13
ou 14 sensores conforme a ordem em que os nós aparecem. Os 32 nós do pool estático chegam a 13 em 59% das
ordens; o pool de 30 (R = 1,25), que antes aparecia como "14", chega a 13 em 23% das ordens. Por isso
agora cada pool é testado em 150 ordens diferentes.

**Resultado.**

| ranking | tamanho do pool | menor nº de sensores | em quantas ordens |
|---|---|---|---|
| individual (5.5), R = 1,50 | 32 | 13 | 59% |
| individual (5.5), R = 1,25 | 30 | 13 | 23% |
| Shapley, R = 1,25 | 30 | 13 | 62% |
| **insubstituibilidade, R = 1,25** | **29** | **13** | **100%** |

Os dois critérios coletivos concordam entre si e mudam bastante a ordem: o nó 143, 31º no ranking
individual, vira 1º ou 2º. O melhor pool, pela insubstituibilidade, tem **29 nós** (saem 189, 193 e 195)
e contém uma solução de 13 em todas as ordens testadas.

**O limite.** Nenhum ranking, individual ou coletivo, fica viável com 22 nós: os primeiros 22 de qualquer
lista não separam todos os pares. Uma lista ordena nós, mas não consegue expressar que um par difícil
precisa de **uma combinação** específica deles. Medir o coletivo ajudou (32 → 29), mas para chegar perto
de 22 sem circularidade é preciso outro formato de escolha, não só uma ordem melhor.

### 5.7 Escolher pelo par, e não por uma lista: os "campeões" (D28)

**Como chegamos aos 29, em resumo.** Primeiro demos nota a cada nó **sozinho** e ficamos com os 32 melhores
(seção 5.5, D25). Depois reordenamos esses 32 pelo que cada um **acrescenta ao grupo** (Shapley e
insubstituibilidade) e cortamos de novo: 29 nós, ainda com a solução de 13 (seção 5.6, D27). As duas
etapas produzem listas, e nenhuma lista cabe em 22 nós.

**A ideia nova.** Em vez de uma lista, olhamos cada par de vazamentos separadamente e perguntamos: qual nó
distingue melhor **este** par? Esse nó é o "campeão" do par. O pool é o conjunto de todos os campeões. Não
há limiar, folga R, ranking nem sorteio, e cada par é decidido sozinho, então não há circularidade.
Testamos três versões, mudando quem pode concorrer a campeão: a rede inteira (88 nós), os 32 da seção 5.5
e os 29 da seção 5.6.

**O problema dos empates.** Alguns nós têm notas iguais em certos pares. Há até grupos de nós que se
comportam exatamente igual em todos os pares, como 217, 219 e 225: do ponto de vista dos dados, é como se
fossem o mesmo ponto da rede. Quando há empate, quem fica? Na primeira tentativa isso ficou por conta de
diferenças minúsculas de arredondamento do computador, e os resultados pareciam ótimos (29 nós na rede
inteira, 21 dentro dos 29). Com uma regra explícita, a história mudou:
- **ficar só com o empatado de número menor**: nenhum pool separa todos os pares. Às vezes um par precisa de
  dois desses nós "gêmeos" juntos, e a regra deixa um deles de fora;
- **ficar com todos os empatados** (a regra adotada): todos os pools passam a separar todos os pares.

Escolhemos a segunda regra depois de ver o resultado da primeira, e isso está registrado assim no D28.

**Resultado, junto com o sensor melhor (σ = 0,04 m, D26).** O número mínimo de sensores dentro de cada pool
foi calculado de forma exata (programação inteira), só como auditoria, num notebook separado
(`00b_comparacao_pools_sensor_Net3`).

| pool | sensor atual (σ = 0,10): nós → mínimo | sensor melhor (σ = 0,04): nós → mínimo |
|---|---|---|
| ótimo na rede inteira | 88 → **13** | 88 → **15** |
| adaptativo (seção 5.2) | 22 → 13 | 22 → 16 |
| individual (5.5) | 32 → 13 | 70 → 15 |
| coletivo (5.6) | 29 → 13 | 70 → 15 |
| campeões na rede inteira | 32 → 13 | 38 → 25 |
| campeões dentro dos 32 | 27 → 13 | 38 → 25 |
| **campeões dentro dos 29** | **24 → 13** (23 qubits) | 38 → 25 |

**O que isso quer dizer.**
- Com o sensor atual, os campeões dentro do pool coletivo dão **24 nós** que ainda contêm a melhor solução
  de 13. Um desses nós é obrigatório (sem ele algum par fica sem separar) e pode ficar fora do circuito,
  então são 23 qubits, a um do limite de 22. Mas esse resultado depende da regra de empate, o que o torna
  frágil.
- Com o sensor melhor, tudo cresce: há 32 vazamentos detectáveis e 528 pares. O pool individual vai para 70
  nós e o coletivo não consegue encolhê-lo. Os campeões ficam com 38 nós, mas o melhor que se monta com eles
  são **25 sensores**, contra 15 possíveis. Com mais vazamentos pequenos, cada campeão é bom no seu par mas
  ruim como parte de um time.
- Nos dois cenários, só o pool adaptativo cabe em 22 qubits. Com o sensor melhor ele perde 1 sensor (16
  contra 15).

### 5.8 Podar o pool coletivo com a regressão: 29 → 22 nós (D29)

**A pergunta.** O pool coletivo (29 nós) não é circular e contém a solução de 13, mas não cabe em 22
qubits. Dá para jogar fora 7 nós sem perder essa solução, escolhendo quais sem usar o gabarito?

**A ferramenta.** A mesma regressão F2 que monta a QUBO no notebook 01 (seção 6). Ela aprende, com
configurações sorteadas ao acaso, uma fórmula `V̂ = c + Σ aᵢxᵢ + Σ bᵢⱼxᵢxⱼ` que imita a violação.
- `aᵢ`: quanto a violação cai quando o nó i ganha sensor.
- `bᵢⱼ` positivo: i e j fazem o mesmo trabalho; os dois juntos ajudam menos que a soma dos dois.

Exemplo de brinquedo: se A e B são cópias (só servem para o mesmo par) e C serve para outro par, a
regressão dá `V̂ = 18 − 9A − 9B − 9C + 9AB`. O `+9AB` diz que ligar os dois não adianta nada além de ligar um.

**A nota de cada nó.** `gᵢ = aᵢ + p·Σⱼ bᵢⱼ`, com p ≈ 0,46 (a fração média de sensores ligados nos
sorteios): quanto o nó i reduz a violação numa configuração típica, já descontado o que os outros fazem.
No brinquedo, C tem nota −9 e A e B têm −4,5 cada: corta-se A ou B, e B + C continua resolvendo tudo.

**O procedimento** (notebook 00, seção 11.4):
1. Deixar de lado o nó 113, que é obrigatório (sem ele um par nunca se separa).
2. Sortear 30 000 configurações dos outros 28 nós (cada uma com 6 a 20 sensores) e calcular a violação
   verdadeira de cada uma.
3. Ajustar a regressão (407 números) e calcular a nota g de cada nó.
4. Cortar os 7 nós de nota mais fraca. Sobram 21 + o 113 = **22 nós**.

O 7 não foi escolhido olhando resultado: é só 29 − 22. A regressão não monta solução nenhuma e o gabarito
não entra; o mínimo exato só aparece depois, para conferir.

**Resultado (σ = 0,10 m).**
- Os 7 cortados são todos do aglomerado do sudeste (229, 237, 239, 241, 243 sempre; mais dois entre 247,
  249 e 251, que quase empatam e variam com a semente).
- Nas 5 sementes testadas, o pool de 22 que sobra contém a solução de **13 sensores** (conferido com o
  mínimo exato).
- Cortando 7 ao acaso, 300 vezes, o mínimo continua 13 em só **19%** das vezes, e em **47%** o pool fica
  sem conseguir separar algum par. A regressão não está tendo sorte: ela acha os nós que sobram.

**O que não funcionou.** Usar a nota para fixar os nós "mais fortes" como sensores certos perde a solução
(14 ou 15 sensores). A nota mede utilidade média em configurações aleatórias, não se o nó pertence ao
ótimo. Ela serve para descartar redundantes, não para garantir quem fica.

**QUBO e QAOA no pool podado.** Rodamos os notebooks 01–03 com `FONTE_POOL=podado`, sem mudar nenhum
outro parâmetro. As saídas ficam em `saidas/pool_podado/`, separadas das do pool adaptativo.
- **A QUBO imita melhor a violação** no pool podado (Opção A, k = 13: Spearman 0,97 contra 0,95; acerta
  64% do top 5% contra 38%). Mas o problema ficou mais difícil: com 13 sensores, só 5 de 3000
  configurações aleatórias são viáveis, contra 30 no adaptativo. O adaptativo foi montado com folga dupla
  por par; o podado é enxuto.
- **Opção A (k fixo)**: o QAOA encontra configurações viáveis com **13 sensores**, o ótimo. Com k = 13 ele
  empata com o acaso (2 de 2000 shots nos dois), porque as viáveis são raras demais para 2000 shots; a
  energia e a violação mediana caem bem, então ele está indo na direção certa. Com k = 14, p = 2: 75
  viáveis contra 36 do acaso (2,1×; no adaptativo, 2,9×).
- **Opção B (k livre)**: com P = 4 e p = 2, **301 shots viáveis contra 23 do estado uniforme (13×)**, k
  mediano 14, e o menor k viável encontrado é 13, o ótimo. No adaptativo eram 851 contra 49 (17×).

**O preço P (D30).** Os preços P ∈ {1, 2, 4} vinham do pool adaptativo. No pool podado, a tentativa de
escolher P antes de rodar não selecionou nenhum valor, e varremos também P = 8 e 16. P alto dá muito mais
configurações viáveis, mas com mais sensores; as soluções de 13 vêm de P entre 1 e 8. Com o mesmo total de
shots, o QAOA produz 8× mais viáveis que o acaso e 5× mais com 13 sensores (detalhes na seção 9.3).

**Quais nós o QAOA escolheu.** O QAOA não devolve um único conjunto: ele devolve probabilidades, e cada
shot é uma configuração. Na Opção B, somando as 6 execuções (P ∈ {1, 2, 4}, p ∈ {1, 2}), saíram **9
configurações viáveis com 13 sensores, todas diferentes** (uma 10ª apareceu depois, com P = 8, D30). Seis nós estão em todas: **15, 113, 127, 129,
131, 143**. O 263 está em 8 delas e o 253 em 7. Os outros sensores variam dentro de grupos que fazem o
mesmo papel: 217/219/225 (nós com notas idênticas), 209/211/213/215, 249/253/255, e 50, 184 e 257 avulsos.
Os nós 231 e 259 não aparecem em nenhuma. Exemplo (P = 4, p = 2): 15, 113, 127, 129, 131, 143, 211, 215,
217, 225, 249, 255, 263. A solução da Opção A (15, 113, 127, 129, 131, 143, 184, 213, 219, 225, 249, 253,
263) segue o mesmo padrão. Conclusão: há muitas soluções ótimas com um núcleo fixo de 6 nós, e o QAOA acha
várias delas sem preferir uma.

Os números são menores que no adaptativo porque o problema é mais difícil, não porque a QUBO seja pior.
E é a comparação mais honesta: o adaptativo facilita o problema por ter sido montado com a mesma lógica
gulosa da resposta.

**Situação.** É o primeiro pool sem circularidade que cabe em 22 qubits e contém a solução de 13, e a
cadeia QUBO → QAOA já rodou nele. Ainda falta: decidir qual pool (adaptativo ou podado) é o resultado
principal do artigo; recalibrar os preços P da Opção B para esse pool (pela amostragem do notebook 01,
não pelo resultado do QAOA); fazer a poda no cenário σ = 0,04 m; e incluir o pool podado na auditoria do
notebook 00b. Ressalva herdada: o pool de 29 de partida foi escolhido por uma regra que usa o 13 da linha
de base como alvo (D27).

### 5.9 Complementaridade entre pares de candidatos: o primeiro critério estático viável em 22 qubits (D32)

A leitura de D24/D25 (seção 5.5) atribuiu o fracasso do ranking estático a **complementaridade**: dois
sensores medianos que, isoladamente, não separam um par de vazamento difícil, podem separá-lo juntos —
algo invisível a uma estatística por nó. Testamos acrescentar essa informação ao ranking, ainda sem
nenhuma etapa adaptativa/sequencial.

**Termo de complementaridade.** Para um subconjunto de pares de cenários *P* e um par de candidatos (i,
j): $C_{ij}$ = número de pares de *P* que nem *i* nem *j* cobrem sozinhos, mas cobrem juntos. É uma
estatística de **pares**, O(n²) sobre os 88 candidatos, calculada uma única vez.

- **Primeira tentativa (descartada): *P* = todos os 325 pares.** O sinal ficou diluído pelos ~95% de
  pares "fáceis" que já têm algum separador sozinho; não mudou a conclusão de D25 — nenhum R chegou perto
  de 22, e no R que recupera 13 sensores o pool ficou **maior** (69 nós, pior que os 32 anteriores).
- **Segunda tentativa (adotada): *P* = só os pares difíceis** (o mesmo quartil inferior de D_jk do termo
  "campeão"). Resultado: o **top-22 deste ranking cobre os 325 pares** — o primeiro critério estático a
  caber no orçamento de qubits. Dentro dele, o guloso + busca local precisa de **14 sensores** (um a mais
  que o gabarito de 13). Interseção com o pool adaptativo: 13 dos 22 nós em comum.

**Leitura.** Restringir a complementaridade aos pares difíceis foi a mudança decisiva: complementaridade
"em geral" é ruído; complementaridade "onde a sensibilidade isolada já falha" é sinal. Isso **atenua** a
conclusão de D24/D25 de que a circularidade fraca é inevitável dentro de ~22 qubits — um critério
pairwise, ainda estático (sem olhar o que já foi escolhido, sem compartilhar a família de algoritmo do
guloso adaptativo), consegue caber em 22 qubits, com um custo pequeno de qualidade (14 em vez de 13). O
preço é maior custo computacional (O(n²)) e mais um grau de liberdade de implementação (qual subconjunto
de pares entra na complementaridade).

**Status.** O pool fica disponível como `FONTE_POOL = "estatico_complementar"` no notebook 01, testado de
ponta a ponta (QUBO F1–F4, Ising) sem erros com 22 qubits — mas **não substitui** o pool adaptativo por
padrão nesta entrega, porque trocar o pool mudaria todos os resultados de QAOA das seções 7–9 e exigiria
rerodar os notebooks 02/03. Fica como candidato natural para uma rodada futura, com um pool genuinamente
mais livre de circularidade.

---

## 6. A QUBO, em detalhe (notebook `01_formulacao_QUBO_Net3`)

### 6.1 Por que a violação não é uma QUBO

Uma QUBO tem a forma `c + Σ a_i x_i + Σ b_ij x_i x_j`, com termos de grau no máximo 2. A violação V(x) tem um max(0, ·) dentro da soma e não tem essa forma.

A versão exata usaria uma variável de folga por par: D_jk(x) − τ − s_jk = 0, com s_jk ≥ 0 codificado em bits. Com 325 pares e d de valores altos, isso daria **cerca de 3 260 qubits extras**. É inviável, e o exemplo do Net1 descartou essa opção pelo mesmo motivo.

### 6.2 As quatro formulações testadas

| | formulação | como funciona |
|---|---|---|
| F1 | regressão quadrática ponderada | mínimos quadrados de V(x) ≈ c + Σ a_i x_i + Σ b_ij x_i x_j, com peso 1 − V/V_max (como no exemplo) |
| **F2** | **regressão com peso no topo** | igual a F1, com peso **(1 − V/V_max)⁴**: as configurações boas pesam muito mais |
| F3 | alvo truncado | Σ_p (τ − Σ_i min(d_ip, τ) x_i)²; já é quadrática, sem amostra |
| F4 | cobertura (Bonferroni) | expansão de 2ª ordem da fração de pares descobertos; também sem amostra |

**Ajuste sem gabarito (D17):**
- a regressão é ajustada numa **amostra aleatória de 3 000 configurações**;
- a qualidade é medida em **outras 3 000**, nunca usadas no ajuste (validação fora da amostra, como em aprendizado de máquina).

**Achado teórico (Opção A, k fixo).** Se toda configuração tem k sensores, então Σx = k, e a constante e os termos lineares se confundem com os termos de par. O modelo efetivo é **só de pares**: b_ij = "quanto ter os sensores *i* e *j* juntos contribui para a violação", com C(22, 2) = 231 coeficientes.

### 6.3 Qual formulação funciona

Opção A, na amostra de teste:

| k | formulação | Spearman | viáveis na amostra de teste | viáveis no top 5% da formulação |
|---|---|---|---|---|
| 13 | F1 | 0,93 | 30 | 13 |
| 13 | **F2** | **0,95** | 30 | **15** |
| 13 | F3 / F4 | ≈ 0 | 30 | 0 |
| 14 | **F2** | 0,96 | 194 | 78 |

- Abaixo de k = 13 a amostra não tem **nenhuma** configuração viável. Com k = 12, o menor V encontrado foi 0,3.
- F3 e F4 não servem: a violação depende dos poucos pares difíceis, e uma soma sobre todos os pares é dominada pelos muitos pares fáceis.
- A F2 coloca metade das configurações viáveis no seu top 5%, um enriquecimento de cerca de 10× sobre o acaso.
- **Decisão: F2.** Figuras `10_formulacoes_qubo.png`, `10_qubo_opcao_A.png` e `11_dispersao_formulacoes.png`.

### 6.4 Penalidade de cardinalidade e λ

A QUBO completa da Opção A é

$$H(x) = \hat V(x) + \lambda\Big(\sum_i x_i - k\Big)^2$$

**Escolha de λ.** Remover ou acrescentar um sensor muda V̂ em no máximo Δ_max = max_i(|a_i| + Σ_j |B_ij + B_ji|). Com **λ = 1,5 · Δ_max**, nenhuma configuração com o número errado de sensores, vizinha de uma válida, fica melhor que ela. Para k = 13, λ ≈ 40,8 (o exemplo usava 0,01).

### 6.5 De QUBO para Ising

Substituindo x_i = (1 − z_i)/2, com z_i ∈ {−1, +1} (as mesmas fórmulas do exemplo):
- J_ij = Q_ij / 4;
- h_i = −Q_ii/2 − Σ_j Q_ij/4;
- a constante vai para C'.

Função `qubo_para_ising`. **Verificação**: em 2 000 configurações aleatórias, QUBO, Ising e expressão direta coincidem, com erro máximo de 3 × 10⁻¹².

---

## 7. O circuito quântico (notebook `02_QAOA_opcao_A_Net3`)

Estratégia "Opção A" (D18): para cada k, o QAOA procura configurações com V = 0. A resposta é o **menor k** em que aparece uma configuração viável.

### 7.1 Hamiltoniano de custo

O Ising da F2, **normalizado** pelo maior |coeficiente|. A normalização não muda a melhor configuração, mas põe γ numa escala comparável entre os valores de k.

A penalidade λ(Σx − k)² **não entra no circuito**. O mixer XY nunca sai do subespaço de k sensores, onde a penalidade vale zero, então ela só acrescentaria uma fase global.

**Verificação**: a energia diagonal coincide com a do `SparsePauliOp` do Qiskit, e a correlação com a QUBO F2 é 1.

### 7.2 Estrutura do circuito (22 qubits, um por nó do pool)

1. **Estado inicial de Dicke |D_k⟩**: a superposição uniforme de todas as configurações com exatamente k sensores. Para k = 13 são C(22, 13) = 497 420 configurações. Ele é carregado como vetor de estado (`SetStatevector`), atalho válido em simulação. Em hardware, existe um circuito com O(n·k) portas (Bärtschi & Eidenbenz, 2019).
2. **Camada de custo** e^{−iγH}: `RZ(2γ h_i)` em cada qubit e `RZZ(2γ J_ij)` em cada par (231 RZZ por camada).
3. **Mixer XY** e^{−iβ(XX+YY)/2} em pares vizinhos, implementado com `RXX` + `RYY`: troca um 1 e um 0 de lugar, isto é, **move um sensor sem mudar o total**. Em "cadeia" usa os pares (0,1), (1,2), …, (20,21), como no exemplo; em "anel" acrescenta (21, 0).
4. Repete os passos 2 e 3 por *p* camadas.

**Verificação**: depois do circuito, toda a probabilidade continua em configurações com k sensores (soma = 1 dentro da precisão numérica).

### 7.3 Otimização dos ângulos

- **Objetivo**: a energia esperada ⟨ψ(γ, β)|H|ψ(γ, β)⟩, calculada a partir do vetor de estado.
- **Ponto inicial**: com p = 1, uma grade 8 × 8 de (γ, β) e depois **COBYLA** (até 80 iterações). O exemplo partia de (0,5; 0,5) arbitrário.
- **p > 1**: inicialização **INTERP** (Zhou et al., 2020), que estica os ângulos da camada anterior.
- **Simulador**: Qiskit Aer, método `statevector`. Cada avaliação com p = 1 leva cerca de 1,2 s.

### 7.4 Avaliação sem gabarito (D19)

- **Amostragem**: 2 000 shots do estado final. Cada configuração amostrada é avaliada com a **violação verdadeira** (não a aproximada). Avaliar algumas configurações é barato e não é circular; enumerar todas seria.
- **Linha de base com o mesmo orçamento**: 2 000 configurações sorteadas uniformemente com o mesmo k. O QAOA só é útil se produzir **mais** configurações viáveis que esse sorteio.

### 7.5 O que sai do circuito, e quem avalia

Vale para as duas opções (A, aqui, e B, seção 9).

**O que sai.** O circuito não devolve "a resposta". Cada execução termina com a medição dos 22 qubits, e
cada medição devolve uma **sequência de 22 bits**, uma configuração de sensores: o qubit i corresponde ao
nó `POOL[i]`, 1 = "sensor aqui" e 0 = "sem sensor". Exemplo real (Opção B, pool podado, P = 8):

```
1111110011001000101011
```

Lida da direita para a esquerda (ordem little-endian do Qiskit: o último bit é o qubit 0), ela vira os nós
**15, 50, 113, 127, 129, 131, 143, 184, 211, 215, 219, 255, 263**: 13 sensores, configuração viável.

**Por que são muitas sequências.** Antes da medição, o estado é uma superposição das 2²² ≈ 4 milhões de
configurações, cada uma com uma probabilidade. Medir **sorteia uma** delas, e o estado se desfaz; para
outra, roda-se o circuito de novo. Por isso cada ponto dos resultados usa 2 000 medições (*shots*). O papel
do QAOA é **inclinar** essas probabilidades: no início todas são iguais (o sorteio uniforme), e depois
das camadas as configurações com H baixo ficam um pouco mais prováveis. "Um pouco" é literal: na Opção B
com P = 4 e p = 2, as 2 000 medições deram **1 999 configurações diferentes**. O ganho que medimos ("301
viáveis contra 23 do acaso") é essa inclinação, não uma resposta única.

**Quem avalia: a parte clássica, em dois momentos e com duas réguas.**
1. **Durante a otimização dos ângulos, com a régua aproximada (QUBO).** O otimizador clássico (COBYLA)
   testa valores de γ e β e, para cada um, calcula a energia média ⟨H⟩ das configurações que o circuito
   produz. Fica com os ângulos de menor ⟨H⟩. Aqui a régua é V̂, a aproximação por regressão, porque é ela
   que o circuito sabe representar.
2. **Depois da medição, com a régua exata (violação verdadeira).** Com os ângulos escolhidos, o circuito é
   medido 2 000 vezes. Cada sequência é decodificada em nós e avaliada com a **V verdadeira**, a soma exata
   do que falta em cada um dos 325 pares. Se V = 0, a configuração é viável. A resposta final é a viável
   com menos sensores. Como essa régua é a do problema real, o erro da aproximação V̂ não contamina a
   resposta (D19).

Em resumo: **o quântico sorteia; o clássico ajusta o circuito com a régua aproximada e julga as amostras
com a régua exata.**

**Diferença entre simulação e hardware.** No simulador (Qiskit Aer, `statevector`) as 4 milhões de
probabilidades ficam na memória. Isso permite calcular ⟨H⟩ **exatamente** no passo 1 e sortear os shots
direto dessas probabilidades no passo 2. Num computador quântico real, ⟨H⟩ seria estimada a partir de
medições (com ruído estatístico e de hardware), e o laço de otimização seria mais ruidoso. A forma da saída
(sequências de bits) é a mesma.

---

## 8. Resultados com 22 qubits

### 8.1 Varredura de k (mixer em cadeia)

| k | p | viáveis em 2 000 shots, QAOA | viáveis, sorteio uniforme | V mediana, QAOA × sorteio |
|---|---|---|---|---|
| 11 | 1 / 2 | 0 / 0 | 0 | 16,0 × 16,1 |
| 12 | 1 / 2 | 0 / 0 | 0 | 11,7 × 11,9 |
| 13 | 1 / 2 | 11 / 13 | 14 | 8,9 × 9,2 |
| 14 | 1 / 2 | 123 / **362** | 124 | **1,8** × 6,8 |

Figura `20_qaoa_opcao_A.png`.

### 8.2 Tentativas de melhorar em k = 13

| configuração | melhora da energia (em desvios) | viáveis em 2 000 (acaso ≈ 14) |
|---|---|---|
| mixer XY em cadeia, p = 1 | 0,022 | 8 |
| mixer XY em anel, p = 1 | 0,022 | 17 |
| mixer XY completo (todos os pares), p = 1 | 0,086 | 11–14 |
| mixer completo, objetivo CVaR 5% | 0,084 | 13 |
| mixer completo, p = 2 | −0,011 | 13 |
| mixer completo, p = 3 | 0,019 | 11 |

### 8.3 Leitura dos resultados

1. **A cadeia QUBO → Ising → circuito → amostragem funciona de ponta a ponta**: o QAOA devolve configurações de **13 sensores que detectam e distinguem todos os 25 vazamentos detectáveis**, o mesmo número da heurística clássica.
2. **Em k = 13, porém, o QAOA não faz melhor que o sorteio aleatório.** São 497 mil configurações e cerca de 0,7% delas são viáveis. A energia quase não muda em relação ao estado inicial, ou seja, o otimizador não encontra ângulos úteis. Mais camadas não ajudaram, o que indica uma paisagem de otimização difícil, e não falta de expressividade do circuito.
3. **Em k = 14, com p = 2, houve ganho real**: 2,9× mais soluções viáveis que o sorteio, e violação mediana de 1,8 contra 6,8.
4. **Nenhum método encontrou 12 sensores**: nem o QAOA, nem o sorteio, nem a heurística.
5. **Parte da limitação vem da QUBO aproximada**: a regressão ordena bem as configurações (Spearman 0,95), mas não é exata. Uma falha pode vir da formulação ou do algoritmo, e com a QUBO aproximada não dá para separar as duas causas.

### 8.4 Resposta aproximada atual

> **13 sensores**, por exemplo nos nós 15, 111, 127, 129, 131, 139, 184, 195, 209, 217, 225, 243 e 253 (solução dentro do pool de 22). Eles detectam e distinguem os 25 vazamentos detectáveis com ruído de 0,1 m. Os outros 25 vazamentos não são detectáveis por nenhum sensor de pressão com esse ruído. Essa resposta é **inteiramente clássica** (guloso + busca local nos 88 candidatos, seção 5.3); as duas versões do QAOA (Opção A, seção 7–8; Opção B, seção 9) **amostram** configurações de 13 sensores dentro do pool de 22, mas não a descobrem de forma independente — o pool já é construído para conter uma solução de 13 (ressalva abaixo e em 9.2). A Opção A não supera o sorteio em k = 13; a **Opção B, com preço P = 4, amostra essas soluções ≈17× mais vezes** que o sorteio, com o mesmo orçamento — um ganho de eficiência de busca, não uma prova independente de otimalidade.

---

## 9. QAOA, Opção B: preço por sensor (notebook `03_QAOA_opcao_B_Net3`)

Estratégia "Opção B" (D18-B, D23): em vez de fixar k e repetir o QAOA para cada valor (Opção A), aqui o
circuito **decide sozinho quantos sensores usar**. Cada sensor custa 1, e cada "déficit" de distinção
custa P (o preço de um par-equivalente indistinguível, em unidades de sensor):

$$H_P(x) = \sum_i x_i + P\cdot\frac{\hat V(x)}{\tau}$$

**Diferenças em relação à Opção A**: estado inicial |+⟩^⊗22 (todas as 2²² configurações, com qualquer
número de sensores) em vez do estado de Dicke, e mixer **R_X padrão** em vez do mixer XY — aqui não há
cardinalidade fixa a preservar, então o mixer "genérico" (descartado na Opção A) é exatamente o que se
quer. Em vez de variar k, varremos o preço P.

### 9.1 Resultado (P ∈ {1, 2, 4}, p ≤ 2, 2000 shots por ponto)

| P | p | k esperado ⟨k⟩ | amostras viáveis / 2000 | menor k viável | V mediana |
|---|---|---|---|---|---|
| 1 | 1 | 10,9 | 25 | 13 | 9,65 |
| 1 | 2 | 10,2 | 1 | 14 | 10,08 |
| 2 | 1 | 13,0 | 222 | 13 | 3,78 |
| 2 | 2 | 13,3 | 326 | 13 | 2,08 |
| 4 | 1 | 13,9 | 448 | 13 | 2,15 |
| 4 | 2 | 14,6 | **851** | 13 | **0,49** |
| uniforme (sorteio, k ∈ [6,20]) | — | ≈13 | 49 | 13 | 17,33 |

Figura `30_qaoa_opcao_B.png`: cada ponto é uma amostra (eixo x = nº de sensores, eixo y = violação
verdadeira, em escala simétrica-log). A partir de k = 13 (linha tracejada = guloso clássico) aparecem
pontos em V = 0; com P = 4 (verde) eles são claramente mais densos que o sorteio (cinza) na mesma faixa
de k.

### 9.2 Leitura

1. **Preço baixo (P = 1) sai pior que sorteio aleatório**: o QAOA mira poucos sensores (⟨k⟩ ≈ 10–11),
   abaixo do mínimo viável (13), e quase nenhuma amostra passa a ser aceitável.
2. **Preço alto (P = 2 e, principalmente, P = 4) amplifica muito a taxa de soluções viáveis**: até
   **≈17×** mais que o sorteio (851 contra 49, em P = 4, p = 2), com violação mediana caindo de 17,3
   para 0,49.
3. **O mínimo encontrado continua 13 sensores**, em todos os preços e no sorteio — o mesmo valor da
   heurística gulosa (notebook 00) e da Opção A. Nenhuma amostra achou um viável com 12 ou menos.
4. **Opção B supera a Opção A nesta rodada**: com k fixo (Opção A, D21), o QAOA ficou no nível do sorteio
   em k = 13 e só ganhou de fato em k = 14 (2,9×). Com k livre e preço bem calibrado, a Opção B ganha de
   forma clara e consistente, "gastando" um pouco mais de sensores (⟨k⟩ ≈ 14,6) onde o mixer XY de k fixo
   não tinha essa liberdade.
5. **Ressalva — circularidade residual do pool (D13, D17, D23 item 5)**: o pool de 22 não vem de força
   bruta (a circularidade "forte" que D17 eliminou), mas vem da **mesma heurística gulosa** usada para
   achar os 13 sensores, só que com uma meta de cobertura mais folgada (2τ em vez de τ) e parada em 22
   nós (seção 5.4). Isso garante, por construção, que o pool contém uma solução de 13 — rodar o guloso de
   novo só dentro do pool já devolve 13. Por isso, "o QAOA achou 13 dentro do pool" é uma afirmação mais
   fraca do que parece: o resultado desta seção mostra que, **dado** esse pool, o QAOA amostra as
   soluções viáveis que ele já contém com muito mais eficiência que o acaso — não que o QAOA descobriu,
   de forma independente, que 13 é o mínimo entre os 88 candidatos. Essa continua sendo uma conjectura da
   heurística clássica (D20), não comprovada por força bruta nem pelo QAOA.

### 9.3 O preço P e a varredura no pool podado (D30)

**O que é P.** P faz parte da **definição** de H = (nº de sensores) + P × V̂/τ. Ele não é otimizado pelo
QAOA: o QAOA otimiza só os ângulos γ e β, para um H já dado. Se o QAOA pudesse escolher P, escolheria
P = 0, e aí a melhor resposta seria "nenhum sensor". P é o jeito de transformar a restrição dura do
problema ("todo par separado") numa **multa** (penalidade): um par totalmente sem separar (V̂/τ = 1)
custa o mesmo que P sensores.

**O que muda com P.** Cada sensor custa sempre 1 em H; o que cresce com P é a multa pela violação. Um
sensor a mais compensa quando reduz a violação em mais de 9/P:

| P | um sensor extra compensa se reduzir a violação em mais de | efeito |
|---|---|---|
| 1 | 9 (um par inteiro) | sensor "caro": aceita deixar pares mal separados |
| 4 | 2,25 | intermediário |
| 16 | 0,56 | sensor "barato": quase qualquer ajuda se paga, e sobram sensores |

P precisa ser alto o bastante para respeitar a restrição, mas não tanto que o número de sensores deixe de
pesar ou que os erros de V̂ (multiplicados por P) dominem. P não precisa ser potência de 2; a grade dobra
de valor só para cobrir várias escalas com poucos testes (cada P custa ≈ 5 min no notebook 03).

**Tentativa de escolher P antes de rodar (falhou).** No notebook 01, com a amostra aleatória de teste,
calcula-se H_P de cada configuração pela QUBO, pegam-se as 1% de menor H_P e olha-se quantas são viáveis
de verdade. Regra fixada antes: o **menor P com pelo menos 50% de viáveis** nessas 1%. No pool podado:

| P | k típico nas melhores 1% | fração viável |
|---|---|---|
| 1 | 10 | 0% |
| 2 | 12 | 0% |
| 4 | 14 | 7% |
| 8 | 15 | 23% |
| 16 | 16 | 43% |

Nenhum P chegou a 50%, e a regra não foi afrouxada depois de ver o resultado (isso seria ajustar o
problema olhando a resposta, D17).

**Varredura (adotada).** Rodamos o QAOA com P = 8 e 16, além dos 1, 2 e 4 já rodados (o notebook 03
reaproveita as amostras gravadas), e ficamos com a configuração viável de **menos sensores** encontrada em
qualquer execução. Isso é válido porque o critério é a violação verdadeira de cada shot, que se calcula sem
conhecer a resposta; numa rede nova faríamos o mesmo. Duas condições: comparar com o acaso usando o
**mesmo total de shots**, e descrever no artigo como "varredura de P", não como "P calibrado a priori".

| P | p | k mediano | viáveis em 2 000 shots | menor k viável |
|---|---|---|---|---|
| 1 | 1 / 2 | 11 / 10 | 20 / 2 | 13 / 14 |
| 2 | 1 / 2 | 12 / 13 | 57 / 113 | 14 / 13 |
| 4 | 1 / 2 | 13 / 14 | 129 / 301 | 13 / 13 |
| 8 | 1 / 2 | 13 / 15 | 158 / **516** | **13** / 14 |
| 16 | 1 / 2 | 16 / 15 | **623** / 455 | 14 / 14 |
| sorteio uniforme | — | 11 | 23 | 13 |

| mesmo orçamento (20 000 shots) | viáveis | menor k viável | viáveis com 13 sensores |
|---|---|---|---|
| QAOA, 10 execuções somadas | 2 374 | 13 | 10 |
| sorteio uniforme | 288 | 13 | 2 |

**Leitura.**
1. P alto aumenta muito a taxa de configurações viáveis (P = 16, p = 1: 623 de 2 000, 27× o sorteio), mas
   o QAOA passa a preferir 14–16 sensores, e com P = 16 nenhuma solução de 13 apareceu.
2. As soluções de 13 sensores vêm de P entre 1 e 8. A de P = 8 é nova: 15, 50, 113, 127, 129, 131, 143,
   184, 211, 215, 219, 255, 263 (o mesmo núcleo de 6 nós das outras, seção 5.8).
3. Não existe um P bom para tudo: P baixo procura poucos sensores; P alto garante viabilidade. A
   varredura cobre os dois lados.
4. Com o mesmo orçamento total, o QAOA produz **8× mais** configurações viáveis que o acaso e **5× mais**
   com o mínimo de 13 sensores (10 contra 2). Os dois chegam ao mesmo mínimo. A vantagem em k = 13 é de
   poucos shots, então é frágil como evidência estatística.
5. No pool adaptativo, P = 8 e 16 não foram rodados; a tabela da seção 9.1 continua com P ∈ {1, 2, 4}.

---

## 10. Segundo cenário: o melhor sensor do mercado (D26)

**Pergunta.** E se a companhia comprar o sensor mais exato que existe? O σ entra no começo de tudo (matriz A → detectáveis → pares → pool → QUBO → QAOA), então rodamos a cadeia inteira (notebooks 00 a 03) de novo com **σ = 0,04 m**, sem mudar nenhum outro parâmetro. O cenário principal (σ = 0,1 m) continua sendo a referência; as saídas do novo cenário ficam em `saidas_melhor/`.

**Como escolher o cenário.** Cada notebook tem `CENARIO_SENSOR = "bom"` ou `"melhor"` na célula de configuração (ou a variável de ambiente `CENARIO_SENSOR`). As faixas de k passaram a ser centradas no guloso do notebook 00 em vez de fixas em 13; no cenário principal elas dão exatamente as mesmas faixas de antes.

| | principal (σ = 0,1 m) | melhor (σ = 0,04 m) |
|---|---|---|
| vazamentos detectáveis | 25 | **32** |
| pares a separar (com o "sem vazamento") | 325 | **528** |
| sensores no guloso (rede inteira) | 13 | **16** |
| menor número possível de sensores (cálculo exato, só auditoria) | 13 | **15** |
| menor número possível dentro do pool de 22 | 13 | **16** |
| pool de 22 qubits contém solução viável? | sim | sim |
| pool estático (D25) | 32 nós | **70 nós** |
| pool coletivo (D27) | 29 nós | **70 nós** (não encolhe) |
| campeões por par (D28): nós → menor nº de sensores dentro | 32 → 13 | 38 → **25** |
| Opção A: menor k viável (QAOA / sorteio) | 13 / 13 | 16 / 16 |
| Opção A: melhor ganho sobre o sorteio | 2,9× | 2,1× |
| Opção B: viáveis em 2000 amostras (QAOA / sorteio) | 851 / 49 | 10 / 4 |
| Opção B: menor k viável amostrado | 13 | 17 |

**Leitura.**
1. **O sensor melhor pede mais sensores, não menos.** Ele torna visíveis 7 vazamentos a mais (inclusive os Grandes 161 e 601), e o objetivo é detectar e separar **todos** os visíveis. O problema cresce (528 pares) e o mínimo sobe de 13 para **15**. O guloso acha 16: com o sensor melhor ele deixa de ser ótimo (no cenário principal ele era).
2. **O pool de 22 continua funcionando**, mas o critério estático piora muito (70 nós): reforça que comprimir para poucos qubits exige um critério adaptativo.
3. **O ganho do QAOA encolhe.** Na Opção A o ganho sobre o sorteio cai. Na Opção B os preços P = 1, 2, 4 tinham sido calibrados para o cenário principal e empurram o QAOA para k ≈ 12–13, abaixo dos 16 necessários; por isso quase nenhuma amostra é viável. Isso **não** quer dizer que a Opção B falha com o sensor melhor: P precisa ser recalibrado quando o número de pares muda. Fica como pendência.
4. **O pool de 22 perde a melhor resposta.** Dentro dele, o melhor possível são 16 sensores, contra 15 na rede inteira. Como o QAOA só escolhe entre esses 22, ele nunca chegaria a 15. A Opção A chegou a 16, que é o melhor possível dentro do pool. Os pools que ainda contêm a solução de 15 têm 70 nós, muito acima dos 22 qubits.
5. **Os critérios de pool sem circularidade pioram com o sensor melhor** (seção 5.7, D28). O ranking individual precisa de 70 nós para chegar ao guloso; o coletivo não consegue tirar nenhum nó sem perder qualidade; e os campeões por par ficam com 38 nós, mas a melhor equipe que se monta com eles tem 25 sensores. Com mais pares e vazamentos menores, ser o melhor num par isolado diz pouco sobre ser útil no conjunto.

**Tempo.** Notebook 00: ≈ 1 h (as conferências dos pools em 150 ordens ficam lentas com pools de 50–70 nós); notebook 02: 39 min; notebook 03: 19 min (máquina local, 22 qubits).

**Como as execuções ficam separadas.** As duas cadeias usam o mesmo código e só mudam `CENARIO_SENSOR`. O cenário principal grava em `saidas/` e o do sensor melhor em `saidas_melhor/`. Os notebooks 01–03 conferem que leem o `base_net3.pkl` do mesmo cenário. O notebook `00b_comparacao_pools_sensor_Net3` é o único que lê as duas pastas, para comparar os pools e calcular o mínimo exato.

---

## 11. Mapa dos scripts

| arquivo | o que faz |
|---|---|
| `notebooks/00_base_Net3.py` / `.ipynb` | leitura e filtragem dos dados, mapa, referência diária, ΔP, matriz A, detectabilidade, formulação do problema, pool adaptativo (22, D13/D20), pool estático reprodutível (32+, D25), pool coletivo (29, D27), campeões (D28), poda por regressão para 22 (D29), pool estático com complementaridade (22, D32), setorização, linha de base gulosa (13); salva `saidas/base_net3.pkl` |
| `notebooks/01_formulacao_QUBO_Net3.py` / `.ipynb` | formulações F1–F4 ajustadas em amostra aleatória, validação fora da amostra, λ, QUBO → Ising e verificação; interruptor `FONTE_POOL` (D25, D29, D32) escolhe o pool adaptativo, o estático, o podado ou o estático com complementaridade (outras fontes gravam em `saidas/pool_<fonte>/`); salva `saidas/qubos.pkl` |
| `notebooks/02_QAOA_opcao_A_Net3.py` / `.ipynb` | QAOA com Dicke e mixer XY para k = 11–14, amostragem e comparação com o sorteio; salva `saidas/qaoa_opcao_A.pkl` |
| `notebooks/03_QAOA_opcao_B_Net3.py` / `.ipynb` | Opção B: preço por sensor, mixer R_X, todos os k ao mesmo tempo; varredura de P (D30) e amostragem; lista as configurações viáveis medidas e os nós de cada uma; salva `saidas/qaoa_opcao_B.pkl` (com todas as amostras) |
| `notebooks/py2ipynb.py` | converte os `.py` (formato `# %%`) em `.ipynb` para o Colab |
| `saidas_melhor/` | saídas do cenário de sensor "melhor" (σ = 0,04 m, D26), com os logs de execução |
| `saidas/pool_podado/` | notebooks 01–03 rodados no pool podado por regressão (D29, `FONTE_POOL = "podado"`): `qubos.pkl`, resultados do QAOA, figuras e logs |
| `notebooks/pipeline_Net3.py` / `.ipynb` | **notebook de entrega** (D31): a pipeline oficial inteira, sem `.pkl` intermediários; grava figuras, log e `resultado_pipeline.pkl` em `saidas/pipeline/` |
| [DECISOES.md](DECISOES.md) | registro completo das decisões (D01–D32), com alternativas e evidências |
| [PLANO_Net3.md](PLANO_Net3.md) | plano inicial e análise do exemplo do Net1 |

**Como rodar (entrega).** Abra `notebooks/pipeline_Net3.ipynb` no Colab e execute tudo: os dados são baixados do GitHub e o Qiskit é instalado na primeira célula. A varredura completa do QAOA leva ≈ 22 min numa máquina de 12 núcleos (mais no Colab gratuito); `MODO_RAPIDO = True` roda só P ∈ {2, 4, 8}.

**Como rodar (estudos).** No Colab, copie o **conteúdo** da pasta `../trabalho/` (CSV, `net3_inp/`, `notebooks/` e `saidas/`) para `MyDrive/trab_final_net3` e rode os notebooks na ordem 00 → 01 → 02 → 03. Para o cenário do sensor melhor, troque `CENARIO_SENSOR` para `"melhor"` nos quatro notebooks (D26). Para rodar a QUBO e o QAOA no pool podado, troque `FONTE_POOL` para `"podado"` nos notebooks 01, 02 e 03 (D29); as saídas vão para `saidas/pool_podado/`. Localmente, basta Python com qiskit 2.x, qiskit-aer, scipy, pandas e matplotlib, executando a partir de `../trabalho/notebooks/`. A pasta `saidas/` já traz os resultados salvos (`.pkl`) e as figuras, então é possível abrir qualquer notebook sem rodar os anteriores.

**Exemplo do Net1.** O notebook do exemplo não vai neste pacote: ele é material do professor e contém uma chave de API exposta (seção 1).

## 12. O notebook de entrega: a pipeline oficial num só lugar (D31)

Os notebooks 00 a 03 guardam todos os estudos: alternativas descartadas, dois cenários de sensor, quatro formulações de QUBO, duas opções de QAOA e vários pools. Para o avaliador, que vai rodar no Colab, isso é demais. O notebook `notebooks/pipeline_Net3` tem **só o caminho escolhido**, do começo ao fim, sem ler nenhum arquivo intermediário:

1. **Dados**: leitura, episódios, mapa, referência sem ciclo diário, ΔP, matriz A e detectabilidade (seções 2 e 3 deste relatório).
2. **Algoritmo clássico**: guloso + busca local, 13 sensores (seção 5.3). Serve só para comparação.
3. **Pool de 22 qubits sem circularidade**: ranking individual (32 nós) → insubstituibilidade (29) → poda por regressão (22), seções 5.5, 5.6 e 5.8. O pool sai idêntico ao do notebook 00.
4. **QUBO com k livre**: "nº de sensores + P × violação aproximada", sem fixar quantos sensores (seção 9).
5. **QAOA**: mixer R_X, varredura P ∈ {1, 2, 4, 8, 16}, cada medição julgada pela violação verdadeira (seção 7.5), e comparação com um sorteio do mesmo total de shots.

Ele baixa o CSV e o `Net3.inp` do GitHub, instala o Qiskit se faltar e grava as figuras em `saidas/pipeline/`.

**Resultado da rodada completa** (QAOA em 22 min com 12 núcleos):

| orçamento igual (20 000 shots) | shots viáveis | menor k viável | viáveis com 13 sensores | viáveis com 14 sensores |
|---|---|---|---|---|
| QAOA, 10 execuções somadas | 2404 | 13 | 2 | 136 |
| sorteio uniforme | 249 | 14 | 0 | 32 |

- O QAOA chega aos mesmos 13 sensores do algoritmo clássico e gera ≈ 10× mais configurações viáveis que o acaso.
- As duas soluções de 13 vieram de P = 2 com 2 camadas e contêm o mesmo núcleo de 6 nós de antes (15, 113, 127, 129, 131, 143).
- **Ponto de atenção**: com a QUBO do notebook 01, o QAOA mediu 10 shots com 13 sensores, vindos de cinco execuções diferentes; aqui, só 2, de uma execução. O pool é o mesmo; o que muda é a amostra aleatória que ajusta a regressão da QUBO. A vantagem do QAOA no número mínimo de sensores é real, mas pequena e sensível a essa amostra. Já a vantagem em número de viáveis (≈ 10×) se repetiu nas duas rodadas.
