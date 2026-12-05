# Sensores de vazamento na rede Net3 via QUBO e QAOA: o que foi feito até as rodadas de 22 qubits

Documento de acompanhamento para o grupo. Vai do início (leitura dos dados) até a primeira bateria de QAOA com 22 qubits. Cada decisão tem um código (D01, D02, …) que remete ao registro completo em [DECISOES.md](DECISOES.md). Os scripts estão em `../trabalho/notebooks/` e as figuras em `../trabalho/saidas/figuras/`.

---

## Resumo

- **Pergunta**: qual o menor número de sensores de pressão, e em quais nós, para **detectar** os vazamentos da rede Net3 e **distinguir** um vazamento do outro.
- **Dados**: 92 nós, 360 dias de simulação horária, 50 episódios de vazamento (um por nó).
- **Filtragem**: removemos o ciclo diário de pressão comparando cada hora com a mesma hora dos dias vizinhos sem vazamento. Com ruído de sensor de 0,1 m e limiar de 3σ, **25 dos 50 vazamentos são detectáveis**. Os outros 25 não alteram nenhuma pressão o suficiente, qualquer que seja a posição dos sensores.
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
- **Ressalva sobre os 22 qubits**: o pool de 22 candidatos não vem de enumeração exaustiva, mas é construído pela **mesma heurística gulosa (adaptativa)** que acha os 13 sensores, só que com uma meta mais folgada — por isso ele **já contém uma solução de 13 por construção** (seção 5.4, D13, D17). Testamos um critério estático (sem etapa adaptativa) para evitar isso, e ele precisa de 32 a 85 nós para ser viável — mais do que cabe em qubits simuláveis (seção 5.5, D24/D25). Então o QAOA (A e B) opera só dentro desse pool adaptativo: ele mostra que consegue **amostrar** a solução de 13 com mais eficiência que um sorteio aleatório no mesmo espaço, mas não é uma confirmação independente, fora desse espaço, de que 13 é o mínimo real entre os 88 candidatos — isso continua sendo só o resultado da heurística clássica (D20). **Atualização (D25)**: o critério estático, embora grande demais para o QAOA, foi reconstruído com código reprodutível e, usado por inteiro (sem truncar em 22), também encontra 13 sensores — uma confirmação clássica **independente** do pool adaptativo, mesmo sem envolver o QAOA. **Atualização (D26)**: acrescentando ao ranking estático um termo de **complementaridade** entre pares de candidatos restrito aos pares mais difíceis, o critério passa a caber em 22 qubits sem nenhuma etapa adaptativa — o primeiro a conseguir isso — com um custo pequeno de qualidade (14 sensores, não 13). Essa variante ainda não alimentou o QAOA nesta entrega (seção 5.6).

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

A matriz de sensibilidade é **A_ij = ΔP_ij / σ**: quantos desvios de ruído o vazamento *j* provoca no nó *i*. Figura `03_matriz_A.png`.

### 3.6 Detecção e distinção (D09)

- **Detecção**: um sensor no nó *i* acusa o vazamento *j* se |A_ij| ≥ 3, ou seja, um desvio de 3σ = 0,3 m.
- **Distinção**: com os sensores S, a distância entre os vazamentos *j* e *k* é D_jk(S) = Σ_{i∈S} (A_ij − A_ik)². O par é distinguível se D_jk ≥ **τ = 9**, isto é, se as impressões digitais diferem por pelo menos 3σ.

**Resultado:**
- **25 de 50 vazamentos são detectáveis**: 11 Grandes, 11 Médios e 3 Pequenos.
- Sensibilidade ao σ: com 0,05 m seriam 29 detectáveis; com 0,2 m, 17.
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
| estático, R = 1,00 | **26** | não | 26 (sem folga: não dá pra remover ninguém) |
| estático, R = 1,10 | 27 | não | 14 |
| estático, R = 1,25 | 29 | não | 14 |
| estático, R = 1,50 | 32 | não | **13** |
| estático, R = 2,00 | 37 | não | 13 |
| estático, R = 2,50 | 48 | não | 13 |
| estático, R = 3,00 | 85 | não | 13 |

Em nenhum R testado o ranking estático se aproximou de 22 nós, e truncar qualquer um deles em 22 produz
um pool **inviável** — nem todos os 22 juntos separam todos os pares.

**Leitura.** Cobrir os pares de vazamento depende de **complementaridade** entre sensores: dois nós
medianos juntos podem cobrir um par que nenhum dos dois cobre sozinho. Uma estatística por nó, isolada,
não enxerga essa complementaridade; só um critério **adaptativo** (que escolhe o próximo nó olhando o que
falta cobrir, dado o que já foi escolhido) consegue comprimir a cobertura para poucos nós. Por isso a
circularidade fraca do pool (seção 9, ressalva) **não é evitável** dentro do orçamento de ~22 qubits — não
é uma escolha arbitrária de implementação, é uma propriedade estrutural do problema. A narrativa honesta
não é "o pool veio só de análise de dados": é que testamos essa alternativa, ela custa mais que o dobro
dos candidatos simuláveis, e por isso aceitamos (e divulgamos) a circularidade fraca do critério atual.

**R pequeno não é de graça.** A tabela mostra um compromisso entre o tamanho do pool e a qualidade da
melhor solução contida nele: R = 1,00 dá o menor pool (26), mas usado por inteiro **não sobra nenhuma
folga** para remover sensores. R = 1,10–1,25 já permite reduzir, mas só até 14 sensores, não os 13
conhecidos. Só a partir de **R = 1,50** o pool volta a conter a solução de 13. Por isso o R "oficial" não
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

### 5.6 Complementaridade entre pares de candidatos: o primeiro critério estático viável em 22 qubits (D26)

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

---

## 10. Mapa dos scripts

| arquivo | o que faz |
|---|---|
| `notebooks/00_base_Net3.py` / `.ipynb` | leitura e filtragem dos dados, mapa, referência diária, ΔP, matriz A, detectabilidade, formulação do problema, pool adaptativo (22, D13/D20), pool estático reprodutível (32+, D25), pool estático com complementaridade (22, D26), setorização, linha de base gulosa (13); salva `saidas/base_net3.pkl` |
| `notebooks/01_formulacao_QUBO_Net3.py` / `.ipynb` | formulações F1–F4 ajustadas em amostra aleatória, validação fora da amostra, λ, QUBO → Ising e verificação; interruptor `FONTE_POOL` (D25/D26) escolhe o pool adaptativo, o estático ou o estático com complementaridade; salva `saidas/qubos.pkl` |
| `notebooks/02_QAOA_opcao_A_Net3.py` / `.ipynb` | QAOA com Dicke e mixer XY para k = 11–14, amostragem e comparação com o sorteio; salva `saidas/qaoa_opcao_A.pkl` |
| `notebooks/03_QAOA_opcao_B_Net3.py` / `.ipynb` | Opção B: preço por sensor, mixer R_X, todos os k ao mesmo tempo; varredura de P e amostragem; salva `saidas/qaoa_opcao_B.pkl` |
| `notebooks/py2ipynb.py` | converte os `.py` (formato `# %%`) em `.ipynb` para o Colab |
| [DECISOES.md](DECISOES.md) | registro completo das decisões (D01–D25), com alternativas e evidências |
| [PLANO_Net3.md](PLANO_Net3.md) | plano inicial e análise do exemplo do Net1 |

**Como rodar.** No Colab, copie o **conteúdo** da pasta `../trabalho/` (CSV, `net3_inp/`, `notebooks/` e `saidas/`) para `MyDrive/trab_final_net3` e rode os notebooks na ordem 00 → 01 → 02. Localmente, basta Python com qiskit 2.x, qiskit-aer, scipy, pandas e matplotlib, executando a partir de `../trabalho/notebooks/`. A pasta `saidas/` já traz os resultados salvos (`.pkl`) e as figuras, então é possível abrir qualquer notebook sem rodar os anteriores.

**Exemplo do Net1.** O notebook do exemplo não vai neste pacote: ele é material do professor e contém uma chave de API exposta (seção 1).
