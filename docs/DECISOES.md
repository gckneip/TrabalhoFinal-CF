# Registro de decisões metodológicas — Sensores na rede Net3

Este arquivo registra **cada decisão** tomada no trabalho, com o motivo, as alternativas consideradas e a evidência nos dados. A ideia é que ele sirva de base direta para a seção de Metodologia do artigo.

Formato de cada entrada:
- **Contexto**: qual problema precisava ser resolvido.
- **Decisão**: o que foi feito.
- **Por quê**: a justificativa.
- **Alternativas**: o que foi considerado e descartado, e por quê.
- **Evidência**: números ou figuras que sustentam a decisão.
- **Status**: `adotada`, `provisória` (pode mudar com nova evidência) ou `em aberto` (ainda não decidida).

Os números marcados com *(prelim.)* foram obtidos em análises exploratórias e serão recalculados nos notebooks finais.

---


## D01 — Como o dataset é lido

- **Contexto**: o arquivo `../trabalho/datasets/main_dataset.csv` (antes nomeado `dataset_vazamentos_12meses_Net3.csv`) tem 794 972 linhas.
- **Decisão**: interpretar o arquivo em formato "longo": cada linha é *(hora, nó) → pressão*. Ele é convertido em duas tabelas "largas" de 8641 horas × 92 nós: uma com a pressão e outra com o indicador `vazamento_ativo`.
- **Por quê**: cada instante tem exatamente 92 linhas, uma por nó (92 × 8641 = 794 972). O formato largo permite comparar todos os nós no mesmo instante e calcular referências por hora.
- **Colunas**:
  - `tempo_seg`: segundos desde o início da simulação, de hora em hora, de 0 a 31 104 000 (360 dias).
  - `node`: número do nó.
  - `pressao`: pressão no nó (m).
  - `leak_demand`: vazão perdida **naquele** nó (m³/s), e 0 se ele não está vazando.
  - `vazamento_ativo`: True só nas linhas do nó que está vazando.
  - `severidade`: Pequeno, Médio ou Grande.
- **Observação importante**: quando o nó j vaza, só as linhas de j ficam `True`, mas a pressão dos outros nós também muda. O trabalho inteiro se baseia nessa mudança.
- **Status**: adotada.

## D02 — Identificação dos nós no mapa

- **Contexto**: o CSV não tem coordenadas, e a imagem `Rede NET3.png` não tem rótulos.
- **Decisão**: usar o arquivo oficial do EPANET `Net3.inp` (baixado em `../trabalho/net3_inp/`) para obter coordenadas (seção `[COORDINATES]`), canos, bombas, tanques e controles.
- **Por quê**: os 92 *junctions* do `.inp` coincidem exatamente com os 92 nós do CSV, e as coordenadas reproduzem a imagem fornecida.
- **Evidência**: comparação de conjuntos (igualdade exata); figura `../trabalho/setores_Net3.png`.
- **Status**: adotada.

## D03 — Onde um sensor pode ser instalado

- **Contexto**: a rede tem 97 elementos com nó: 92 junções, 2 reservatórios (River, Lake) e 3 tanques.
- **Decisão**: os candidatos a sensor são apenas as 92 junções.
- **Por quê**: só há dados de pressão para as junções. Além disso, tanques e reservatórios têm nível imposto ou já monitorado e não são pontos típicos de instalação de transdutor de pressão.
- **Status**: adotada.

## D04 — Exclusão dos nós de bomba como candidatos a sensor

- **Contexto**: os nós 10 (recalque da bomba do Lake), 60, 61 e 601 (bomba do River) têm pressão que salta quando a bomba liga ou desliga (σ ≈ 13 m nos nós 61 e 601).
- **Decisão**: esses 4 nós não podem receber sensor. Os vazamentos que ocorrem neles (60 e 601) continuam como cenários.
- **Por quê**: a pressão nesses nós é dominada pelo estado da bomba (controlada por horário no Lake e pelo nível do Tanque 1 no River). Um sensor ali mediria a operação da bomba, não o vazamento.
- **Alternativas**: mantê-los e deixar a otimização decidir. Descartado porque o efeito liga/desliga aparece como "sinal" e polui a matriz de sensibilidade.
- **Consequência (relatar no artigo)**: os vazamentos Grandes nos nós 60 e 601, junto à bomba do River, ficam indetectáveis, porque só os próprios nós de bomba os enxergavam acima de 3σ.
- **Status**: adotada.

## D05 — Descarte do período de aquecimento da simulação

- **Contexto**: nos dias 0–1 a simulação ainda está se estabilizando (níveis iniciais dos tanques), com picos que não se repetem depois.
- **Decisão**: os dias 0 e 1 não entram como referência de "operação normal".
- **Por quê**: a referência precisa representar o regime permanente. Os transientes iniciais criariam falsos desvios.
- **Evidência**: figura `../trabalho/explica_ciclo_diario.png` (picos nos dias 0–2 sem vazamento).
- **Status**: provisória (verificar a duração exata do transiente).

## D06 — Referência de "pressão normal": mesma hora, dias vizinhos

- **Contexto**: a pressão tem um ciclo diário de cerca de 5,7 m (mediana entre nós), muito maior que o efeito da maioria dos vazamentos (Grande ≈ 1,2 m, Médio ≈ 0,4 m, Pequeno ≈ 0,05 m). Comparar com a média anual, como no exemplo do Net1, confunde "horário de pico" com "vazamento".
- **Decisão**: para cada hora *t* e nó *i*, a pressão esperada é a **mediana** da pressão no mesmo nó e na **mesma hora do dia**, nos 7 dias anteriores e posteriores sem nenhum vazamento ativo (excluindo o próprio dia). O **resíduo** é `medida − esperada`.
- **Por quê**:
  - *Mesma hora*: remove o ciclo diário, já que 30 °C ao meio-dia é normal e às 3 h não.
  - *Dias vizinhos (±7)*: acompanha mudanças lentas ao longo do ano.
  - *Mediana*: ignora picos isolados (D07).
- **Evidência**: dias consecutivos sem vazamento diferem em ~0,0001 m, ou seja, o ciclo é perfeitamente repetível. Outliers calculados na pressão bruta caem em horas de vazamento 19,7% das vezes, praticamente o acaso (18,6% das horas têm vazamento). Calculados sobre o resíduo, caem 69,4% das vezes.
- **Alternativas**:
  - Média anual sem vazamento (exemplo Net1): descartada pelo motivo acima.
  - Média por hora do dia sobre o ano todo: melhor, mas não acompanha a variação sazonal.
  - Mínimo de pressão por nó: o mínimo anual cai durante um vazamento em 87 de 92 nós, mas concentrado em ~9 vazamentos grandes. Dá uma relação nó→vazamento, não a matriz completa nó × vazamento.
- **Status**: adotada.

## D07 — Efeito de um vazamento em um nó (ΔP_ij)

- **Contexto**: durante um vazamento, o horário de liga/desliga das bombas muda e cria picos de ±4 m no resíduo, que não são o efeito hidráulico direto do vazamento. Além disso, 15 episódios se sobrepõem a outros no tempo (205 h com 2 vazamentos, 9 h com 3).
- **Decisão**: ΔP_ij = **mediana** do resíduo do nó *i* nas horas em que **só** o vazamento *j* está ativo. Se houver menos de 3 dessas horas (4 episódios, nós 111, 171, 193 e 257, são 100% sobrepostos), usar todas as horas do episódio e marcar o cenário como "contaminado".
- **Por quê**: a mediana representa o deslocamento típico (o "degrau") e ignora os picos de bomba. Usar só horas "limpas" evita atribuir a *j* o efeito de outro vazamento simultâneo.
- **Alternativas**:
  - Média na janela (exemplo Net1): sensível a picos e à sobreposição.
  - Regressão de superposição (ΔP = Σ a_j·1[j ativo]): resolve a sobreposição sem descartar horas, mas é uma média, logo sensível a picos. Fica como verificação.
- **Evidência (notebook 00)**: 5 cenários ficaram contaminados (257, 111, 171, 193, 119). A correlação entre a mediana em horas limpas e a superposição tem mediana 0,93 entre os vazamentos. As discordâncias são justamente os contaminados e Pequenos (119, 171, 111, 247, 275), cujo sinal é quase nulo.
- **Status**: adotada.

## D08 — Escala do ruído: σ_sensor uniforme

- **Contexto**: o exemplo divide o efeito pelo desvio-padrão "natural" do nó. Como os dados são simulados **sem ruído**, esse desvio é artificial: em operação normal, a variação robusta (MAD) é ≈ 0.
- **Decisão**: adotar um **ruído de sensor uniforme σ = 0,1 m** e definir a sensibilidade padronizada `A_ij = ΔP_ij / σ`.
- **Por quê**: 0,1 m corresponde a 0,1% do fundo de escala de um transdutor de 100 m, ordem de grandeza típica. Um σ único torna os nós comparáveis entre si e dá significado físico aos limiares (3σ = 0,3 m).
- **Alternativas**: σ por nó estimado dos dados. Descartado porque seria ≈ 0 (divisão por quase zero) ou dominado pelos picos de bomba.
- **Status**: provisória, mas a análise de sensibilidade foi feita: σ ∈ {0,04; 0,05; 0,1; 0,2; 0,5} m para os detectáveis (notebook 00, `SIGMAS_TESTE`), e a cadeia completa 00–03 para σ = 0,04 m como segundo cenário (D26). σ = 0,1 m continua sendo o cenário principal.
- **Referência de mercado (pesquisa em fichas técnicas, transdutores de 0–10 bar ≈ 0–102 m)**: a exatidão vai de ±0,04% FS (Druck PTX, o melhor encontrado, ≈ ±0,04 m) a ±0,5% FS (sensores industriais comuns, ≈ ±0,5 m); a faixa mais frequente é 0,25–0,5% FS. Na literatura de redes de água há quem assuma σ = 0,5 m de carga. A "exatidão" de ficha inclui offset, que se cancela no nosso ΔP (o sensor é comparado com ele mesmo, D06); por isso o σ efetivo tende a ser menor que a exatidão nominal. Conclusão: σ = 0,1 m corresponde a um sensor **bom**, não típico.
- **Cenário "melhor sensor do mercado" (σ = 0,04 m)**: rodado como segundo cenário completo (notebooks 00–03), ver **D26**.
- **Detectáveis por σ**: 0,04 m → 32; 0,05 m → 29; 0,10 m → 25; 0,20 m → 17; 0,50 m → 9.

## D09 — Quando um vazamento é "detectável" e quando dois são "distinguíveis"

- **Contexto**: precisamos de regras objetivas para (a) um sensor acusar um vazamento e (b) dois vazamentos serem diferenciados.
- **Decisão**:
  - **Detecção**: o sensor *i* acusa o vazamento *j* se |A_ij| ≥ 3 (desvio ≥ 3σ = 0,3 m). Um vazamento é *detectável* se pelo menos um dos 88 candidatos o acusa.
  - **Distinção**: com o conjunto S de sensores, D_jk(S) = Σ_{i∈S} (A_ij − A_ik)². Os vazamentos j e k são distinguíveis se D_jk ≥ τ, com **τ = 9**, ou seja, distância euclidiana entre as "impressões digitais" ≥ 3σ.
- **Por quê**: 3σ é o limiar clássico de "evento improvável de ser ruído" (cerca de 0,3% de falso alarme com ruído gaussiano). Usar o mesmo critério para detecção e distinção mantém a coerência.
- **Evidência (notebook 00)**: com σ = 0,1 m, **25 de 50** vazamentos são detectáveis (11 Grandes, 11 Médios, 3 Pequenos). Com todos os 88 candidatos, 100% dos 300 pares entre esses 25 são distinguíveis (o pior par, 209 × 217, tem D = 27). Sensibilidade ao σ: 29 detectáveis com σ = 0,05 m e 17 com σ = 0,2 m. Três Grandes ficam indetectáveis: 60 e 601 (ver D04) e 161, próximo ao Tanque 1, cujo nível fixa a pressão local (efeito de ≈ 0,3 m, logo abaixo do limiar).
- **Por que os indetectáveis não aparecem nem no próprio nó que vaza** (verificado em `base_net3.pkl`, σ = 0,1 m): cada um dos 50 vazamentos ocorre num nó diferente. Em 22 dos 25 indetectáveis, a maior queda de pressão em **qualquer** nó, inclusive o próprio nó que vaza, fica abaixo de 0,3 m: 0,03–0,16 m nos 16 Pequenos e 0,03–0,25 m nos 6 Médios (em 4 deles a maior queda nem é no próprio nó, e sim num vizinho). Os outros 3 são os Grandes já citados: 161 (0,299 m, no limiar), 60 (0,38 m) e 601 (2,09 m), estes dois vistos pelo próprio nó, que é de bomba (D04). A vazão média dos Pequenos é ≈ 25× menor que a dos Grandes (`leak_demand` ≈ 0,0017 × 0,041). Como os dados não têm ruído, essas quedas pequenas **existem** na simulação; "indetectável" significa "abaixo da resolução assumida do sensor numa leitura", não "a pressão não mudou".
- **Limitação (relatar no artigo)**: o critério trata cada leitura horária isolada. Um vazamento dura em média ≈ 40 h; a média de n leituras reduz o ruído por √n (24 h → σ/5). Com agregação temporal, parte dos Pequenos e Médios indetectáveis passaria do limiar. Não explorado neste trabalho.
- **Por que 3σ e não 2σ**: com ruído gaussiano e queda unilateral, uma leitura normal passa de 3σ por acaso ≈ 0,13% das vezes (≈ 12 alarmes falsos por ano por sensor, com 8760 leituras horárias); com 2σ seriam ≈ 2,3% (≈ 200 por ano), o que inviabiliza o alarme. O fator 3 se confunde com σ (3 × 0,1 = 2 × 0,15), então a análise de sensibilidade em σ (D08, D26) cobre também a escolha do fator.
- **Status**: adotada (σ provisório, D08).

## D10 — Função objetivo: maximin sobre vazamentos detectáveis

- **Contexto**: o exemplo maximiza a distinção do **pior par** (maximin): `max_S min_{j<k} D_jk(S)`. No Net3, pares de vazamentos indetectáveis têm impressões digitais ≈ 0 e D ≈ 0 **qualquer que seja S**. O mínimo seria ≈ 0 para todas as configurações e todas empatariam: o objetivo fica "plano" e não orienta a escolha.
- **Decisão**: aplicar o maximin **somente aos pares de vazamentos detectáveis** (D09).
- **Por quê**: incluir pares que nenhuma escolha de sensores consegue separar não muda a decisão, só a esconde. Os vazamentos indetectáveis são relatados à parte, como limitação física da instrumentação.
- **Alternativas**:
  - Agrupar vazamentos vizinhos em zonas: fica como variante.
  - Maximizar o número de pares com D ≥ τ: usado na análise de k (D11), mas não é quadrático de forma natural.
  - Maximizar a soma de D: descartado porque premia separar muito bem os pares fáceis e ignora os confundidos.
- **Status**: provisória.

## D11 — Número de sensores k

- **Contexto**: o exemplo do Net1 usa k = 3 em 9 nós. Não há justificativa para copiar esse valor numa rede de 92 nós.
- **Decisão**: escolher k pela **curva de desempenho × k** e separar dois objetivos diferentes:
  - **Detecção** ("há vazamento?"): poucos sensores bastam.
  - **Localização** ("qual vazamento?"): exige mais sensores.
- **Evidência** *(prelim., σ = 0,1 m, 25 vazamentos detectáveis, 300 pares)*:

  | k | detecção: vazamentos acusados | localização: pares distinguíveis | vazamentos confundidos com algum outro |
  |---|---|---|---|
  | 1 | 12/25 | 67% | 24/25 |
  | 2 | 17/25 | 83% | 22/25 |
  | 3 | 22/25 | 90% | 20/25 |
  | 5 | — | 94% | 18/25 |
  | 6 | 25/25 (guloso) | 96% | 13/25 |
  | 8 | — | 98% | 8/25 |
  | 10 | — | 99% | 5/25 |
  | 14 | — | 100% | 0/25 |

  (k = 1–3 por busca exaustiva; k ≥ 4 por algoritmo guloso, que dá um limite superior para o k necessário.)
  **Atualização (notebook 00, busca local nos 88 candidatos)**: com **k = 12**, todos os 25 vazamentos detectáveis ficam distinguíveis (0 confundidos, D_min = 9,3 ≥ τ). Esse é o menor k encontrado, melhor que os 14 do guloso.
- **Conclusão parcial**: k = 3 **detecta** a maioria dos vazamentos relevantes (22/25), mas **não localiza**: 20 dos 25 ficam confundidos com algum outro. Localizar todos os detectáveis exige da ordem de 10–14 sensores.
- **Implicação para o QAOA**: o número de **qubits é o número de candidatos (n), não k**. Aumentar k não aumenta qubits; só muda o estado inicial (combinações com k bits iguais a 1). Portanto k pode ser escolhido pelo critério físico.
- **Status**: adotada — **resultados para vários k** (curva). O trabalho não fixa um único k. Para cada estratégia, a força bruta e o QAOA são rodados para uma faixa de k, e o artigo apresenta as curvas "pares distinguíveis × k" e "vazamentos detectados × k". Motivos:
  1. O k "certo" depende do objetivo (detectar ≠ localizar) e do orçamento da companhia, que não está no enunciado.
  2. A curva mostra o ponto de retorno decrescente ("cotovelo") e deixa a escolha final ao leitor.
  3. Como os qubits dependem de n e não de k, variar k não muda a viabilidade da simulação.
  - **Comparação justa entre estratégias**: no esquema setorizado, o k total é a soma dos k de cada setor. A comparação com a rede inteira é feita **com o mesmo k total**, e a configuração unida é sempre reavaliada na rede inteira (D12).
  - **Faixa inicial**: k ∈ {2, 3, 4, 5, 6, 8, 10} para a rede inteira; k ∈ {1, 2, 3, 4} por setor. Ajustar quando o cotovelo aparecer.

## D12 — Setorização da rede

- **Contexto**: a rede é longa; em princípio, um sensor no sul enxerga pouco de um vazamento no norte. Dividir em setores reduz cada subproblema.
- **Decisão**: setorizar os 88 candidatos pelo **padrão de resposta aos vazamentos detectáveis** (agrupamento hierárquico, ligação média, distância 1 − |cos| entre as linhas normalizadas de A). A hierarquia estável tem 4 grupos: centro/noroeste (42 nós, com o Tanque 1), sul (28, Tanque 2), zona do Tanque 3 (11) e o ramal do extremo nordeste (7: nós 15 e 139–149). Os dois grupos do nordeste são vizinhos na tubulação (o ramal sai do nó 129) e foram **unidos no setor B** (18 nós), porque o ramal sozinho geraria um subproblema trivial, com pouquíssimos vazamentos. Setores: **A** (42), **B** (18), **C** (28). Os nós de bomba ficam fora (D04).
  - Um vazamento entra em **todo** setor que concentra ≥ 20% da sua "energia" de sinal (Σ A_ij²). Isso cria sobreposição na fronteira.
  - Estratégias, cada uma num notebook: (1) rede inteira com pool (D13); (2) 3 setores + fronteira; (3) B / resto.
- **Por quê**:
  - Agrupar pela correlação das pressões em operação normal falha: os tanques acoplam a rede e sai um bloco de 79 nós.
  - Agrupar por distância de tubulação a partir dos tanques gera setores geográficos, mas com pior pureza de sinal.
  - Vazamentos grandes **não são locais** (um Grande altera mais de 1σ em dezenas de nós), por isso a fronteira precisa de sobreposição e a solução unida é **sempre reavaliada na rede inteira**.
- **Evidência (notebook 00)**: pureza mediana 0,95 com 3 setores (4 de 25 vazamentos abaixo de 0,7; 6 na fronteira) e 0,99 com B / resto. Figura `saidas/figuras/04_setores.png`.
- **Resultado (relatar)**: para k total ≥ 5, a união dos ótimos setoriais fica **abaixo** da otimização da rede inteira. Com k = 10, D_min é 3,3 (3 setores) contra 7,2 (rede inteira); com k = 8, D_min é 1,7 (B / resto) contra 6,1. Motivo: nenhum setor otimiza os pares formados por vazamentos de setores diferentes, que só são vistos na avaliação final. A setorização reduz o problema, mas tem um custo de qualidade mensurável. Figura `saidas/figuras/05_curvas_k.png`.
- **Status**: adotada como desenho experimental.

## D13 — Redução do número de candidatos (qubits)

- **Contexto**: cada candidato a sensor é um qubit. Com 12 GB de RAM, o vetor de estado é confortável até ~22 qubits (2²² × 16 bytes = 67 MB, com folga para as cópias do Qiskit e para o tempo de otimização).
- **Decisão**: `MAX_QUBITS = 22`, com redução em duas fases, feita **para cada k**:
  1. **Cortes exatos** (não perdem o ótimo):
     - nós **surdos** (não separam nenhum par em mais de 1σ, max d_i < 1);
     - nós **dominados** (existe *m* com d_m,jk ≥ d_i,jk em todos os pares, então trocar *i* por *m* nunca piora nada).
  2. **Pool** (só se ainda houver mais de 22): ordenar as melhores configurações encontradas (força bruta se C(n,k) ≤ 3 milhões; senão, ótimos locais de uma busca local com 31 partidas) e acrescentar os nós que aparecem nelas, da melhor para a pior, até 22. O pool **contém a melhor solução conhecida por construção**.
- **Alternativa testada e descartada**: agrupar nós "redundantes" (correlação > 0,98 entre os vetores d) e manter um representante por grupo. Na rede inteira sobraram 35 candidatos (acima do limite) e, com k = 3, o ótimo caiu para 60% do valor sem o corte.
- **Evidência (notebook 00)**: os cortes exatos quase não cortam (só 1 nó dominado no setor B), porque com 25 vazamentos quase todo nó é o melhor em algum par. O pool preserva **100%** da melhor solução conhecida em todos os k e estratégias.
- **Limitação (relatar)**: o pool usa as melhores soluções clássicas para escolher os candidatos. O QAOA resolve o subproblema "escolher k entre 22 candidatos promissores", não o problema completo de 88 nós.
- **Status**: adotada.

## D14 — Força bruta como gabarito

- **Contexto**: o QAOA é heurístico; para avaliar a sua qualidade, é preciso conhecer o ótimo verdadeiro.
- **Decisão**: em cada estratégia e k, o gabarito é o ótimo por **busca exaustiva dentro do pool** (C(22, k) combinações), com a função objetivo **original** (o maximin, não a aproximação quadrática). Como referência externa, a curva "88 candidatos" usa força bruta (k ≤ 4) ou busca local (k ≥ 5) no conjunto completo.
- **Evidência**: com 12 sensores, a busca local nos 88 candidatos separa **todos** os 25 vazamentos detectáveis (D_min = 9,3 ≥ τ).
- **Status**: adotada.

## D15 — Escopo: só simulação

- **Decisão**: não usar hardware quântico (IBM). Toda execução é simulação de vetor de estado (Qiskit) no Google Colab.
- **Por quê**: decisão do grupo, para focar na metodologia.
- **Status**: adotada.

## D16 — Formulação da QUBO (em andamento)

- **Contexto**: o objetivo maximin `max min_jk D_jk(x)` **não é quadrático**: o "min" sobre 300 pares não pode ser escrito como Σ a_i x_i + Σ b_ij x_i x_j. O QAOA, porém, precisa de um Hamiltoniano com no máximo termos Z_i Z_j, ou seja, de uma QUBO.
- **Opções**:
  1. **Maximin exato com variáveis auxiliares** (tentativa descartada no exemplo): uma variável t para o pior valor e uma folga s_jk por par, codificadas em bits. Com 300 pares e ~10 bits por folga seriam cerca de **3000 qubits extras**. Inviável.
  2. **Regressão quadrática ponderada** (solução do exemplo): ajustar `Q(x) = c + Σ a_i x_i + Σ b_ij x_i x_j` aos valores verdadeiros do maximin em todas as C(n,k) configurações válidas, com peso maior para as boas. **A regressão não reduz qubits** (os qubits continuam sendo os n candidatos); ela evita os qubits auxiliares da opção 1, trocando o objetivo exato por uma aproximação quadrática.
  3. **Alvo quadrático exato**: como D_jk(x) = Σ_i d_i,jk x_i é linear, `H(x) = Σ_jk (τ − D_jk(x))²` já é uma QUBO, sem regressão. O termo cruzado d_i d_i' x_i x_i' penaliza escolher dois sensores que ajudam os mesmos pares (redundância). Defeito: penaliza também passar do alvo.
- **Restrição de k sensores**: penalidade `λ(Σ x_i − k)²` na QUBO e/ou mixer XY com estado inicial de Dicke (restrição dura na simulação ideal).
- **Teste preliminar** (antes do QAOA, só ordenando as configurações pela função substituta):

  | caso | regressão: posição do ótimo real | regressão: valor da 1ª escolha | alvo (τ−D)²: posição | alvo: valor da 1ª escolha |
  |---|---|---|---|---|
  | rede inteira, k = 3 (1540 configs) | 1º | 100% | 641º | 1% |
  | rede inteira, k = 5 (26 334 configs) | 39º | 23% | 7994º | 4% |
  | setor A, k = 3 | 37º | 92% | 363º | 1% |
  | setor B, k = 3 | 1º | 100% | 605º | 3% |
  | setor C, k = 3 | 1º | 100% | 1338º | 1% |

  O alvo (τ − D)² falha porque pares fáceis têm D na casa das centenas e a penalidade por "passar do alvo" domina. A regressão funciona bem para k = 3 e piora para k = 5.
- **Próximos testes**: alvo com contribuições truncadas (d̃ = min(d, τ)); pesos por par; regressão com mais peso no topo; escolha de λ justificada (maior que a maior variação de −Q ao trocar um bit).
- **Resultado (notebook 01, 19 casos: estratégias × setores × k)**. Medianas:

  | formulação | Spearman | posição do ótimo | casos com o ótimo no top 1% |
  |---|---|---|---|
  | F0 soma (linear) | 0,27 | 912º | 0/19 |
  | F1 regressão ponderada (y/y_max) | 0,83 | **1º** | 14/19 |
  | F2 regressão com peso no topo ((y/y_max)⁴) | 0,82 | **1º** | **17/19** |
  | F3 alvo truncado (τ − D̃)² | 0,16 | 992º | 0/19 |
  | F4 cobertura (Bonferroni) | 0,45 | 708º | 1/19 |

  - As formulações quadráticas "exatas" (F3, F4) falham: o maximin depende do **pior** par, e uma soma sobre pares, mesmo truncada ou corrigida, é dominada pelos muitos pares fáceis.
  - A regressão aprende diretamente o que o maximin valoriza.
  - **Achado teórico**: com Σx = k fixo, os termos lineares e a constante são absorvidos pelos termos de par (a_i x_i = a_i/(k−1) Σ_j x_i x_j). O modelo efetivo é só de pares, b_ij = "valor de ter os sensores i e j juntos", com C(n,2) parâmetros. Para k = 2 o ajuste é exato; a qualidade cai com k porque o maximin deixa de ser decomponível em pares.
  - λ: escolhido como 1,5 × max_i(|a_i| + Σ_j |b_ij|), o que garante que nenhuma configuração inválida vizinha seja melhor que uma válida. Para a rede com k = 3, λ ≈ 7,3, contra 0,01 no exemplo.
  - Conversão QUBO → Ising verificada: erro máximo de 7 × 10⁻¹³ em 2000 configurações aleatórias.
- **Status**: F1/F2 adotadas como candidatas, **mas com a correção de D17** (ajuste em amostra aleatória, não na enumeração completa).

### D16 — Atualização após D20 (QUBO da violação, sem gabarito)

- **Função aproximada**: a violação V(x) = Σ_p max(0, τ − D_p(x)) sobre os 325 pares (25 vazamentos detectáveis + nulo), no pool de 22 qubits.
- **Ajuste**: só em **amostras aleatórias** (3000 configurações). A qualidade é medida numa **amostra de teste independente** (3000), nunca com enumeração completa (D17).
- **Resultados, Opção A (k fixo, k = 8…16)**:
  - Spearman fora da amostra: F1 0,93–0,96; **F2 0,94–0,96**; F3 e F4 ≈ 0 (não servem).
  - Na amostra de teste, configurações viáveis só aparecem a partir de **k = 13** (30 em 3000, 1%). Com k = 12 o menor V encontrado foi 0,3. A F2 coloca 15 das 30 viáveis no seu top 5%, um enriquecimento de ~10× sobre o acaso.
- **Resultados, Opção B (k variável, 6–20; regressão com termos lineares)**:
  - Spearman: F2 0,92; F1 0,90; F3 e F4 −0,90 (pioram quando k cresce e calibram de forma degenerada).
  - Varrendo P (custo de um par-equivalente indistinguível em unidades de sensor), as 1% melhores configurações de H_P = k + P·V̂/τ na amostra de teste têm:
    - P = 1: k ≈ 10, nenhuma viável;
    - P = 2: k ≈ 13, 3% viáveis;
    - P = 4: k ≈ 14, ~30% viáveis.
  - O preço controla o compromisso nº de sensores × distinção, como esperado.
- **λ (Opção A)**: λ = 1,5 · max_i(|a_i| + Σ_j |B_ij + B_ji|), que dá λ ≈ 40,8 para k = 13. QUBO → Ising verificada (erro 3 × 10⁻¹²).
- **Decisão**: **F2 (regressão com peso (1 − V/V_max)⁴, ajustada em amostra aleatória)** para as Opções A e B. F3 e F4 ficam registradas como alternativas testadas e descartadas.
- **Pergunta aberta interessante**: existe uma solução com 12 sensores dentro do pool? O guloso achou 13 e a amostragem aleatória não achou nenhuma com 12. Se o QAOA achar, é um resultado que a heurística clássica não obteve.

## D17 — Circularidade: o gabarito não pode ser usado para construir o problema

- **Contexto**: duas etapas usavam o resultado da força bruta para montar o próprio problema que o QAOA resolve:
  1. O **pool de candidatos** (D13) era montado a partir das melhores configurações da força bruta. O pool "contém o ótimo por construção" justamente porque o ótimo já era conhecido.
  2. A **regressão** (F1/F2), como no exemplo do Net1, é ajustada com o maximin de **todas** as C(n,k) configurações. Quem enumera todas as configurações já sabe qual é a melhor; o QAOA só redescobriria o que a regressão recebeu.
- **Por que importa**: o resultado do QAOA ficaria otimista por construção, e um revisor perguntaria "para que o QAOA, se a força bruta já foi feita?". Esse problema também existe no exemplo do Net1.
- **Decisão**: a força bruta passa a ser usada **somente para avaliar**, nunca para construir:
  - **Pool sem o gabarito**: critério por nó, sem busca combinatória. Testados:
    - *Campeões*: nós que mais vezes estão entre os 3 melhores separadores de um par.
    - *Medoides*: um representante por grupo de nós semelhantes.
    - *Soma*: maior Σ d.
    - *Campeões dos pares difíceis*.
  - **Regressão em amostra aleatória** de m configurações (m = 2 a 5 × C(n,2), entre 0,1% e 30% do total), sem garantia de que o ótimo esteja na amostra. O custo é polinomial, e não C(n,k).
- **Evidência** (pool de 22; ótimo preservado = melhor valor dentro do pool / melhor conhecido):

  | pool | mediana | pior caso |
  |---|---|---|
  | gabarito (antigo, circular) | 100% | 100% |
  | campeões (top 3 por par) | 94% | 60% (setor R, k = 2) |
  | medoides | 89% | 11% (rede, k = 10) |
  | soma Σd | 86% | 34% |
  | campeões dos pares difíceis | 84% | 8% |

  Regressão em amostra aleatória: em todos os casos testados, a melhor configuração entre o 1% mais bem classificado pela regressão vale **≥ 97% do ótimo**, mesmo com amostra de 0,1% das configurações e sem o ótimo na amostra.
- **Status**: em aberto (escolher o critério do pool; testar combinações, como campeões + medoides).

## D18 — Como o QAOA lida com k desconhecido (adotada: A e B testadas separadamente; ver D20)

- **Contexto**: não sabemos qual k usar. Além disso, o maximin **nunca piora** quando acrescentamos um sensor (D_jk só ganha termos não negativos), logo "o melhor k" pelo maximin é sempre "todos". Um k ótimo só existe se houver um **custo por sensor** ou uma **meta** de qualidade.
- **Opção A — varredura de k (principal)**: rodar o QAOA para cada k, cada um com o estado inicial de Dicke |D_k⟩ e o mixer XY (que preserva k). Montar a curva "qualidade × k" e escolher k pela meta (por exemplo, o menor k com D_min ≥ τ, ou seja, todos os vazamentos detectáveis distinguíveis) ou pelo cotovelo. Cada ponto da curva é um problema independente, com o mesmo número de qubits.
- **Opção B — o QAOA escolhe k (experimento)**: retirar a restrição de cardinalidade e cobrar um **preço μ por sensor**:
  `H(x) = −Q(x) + μ Σ_i x_i`,
  com mixer padrão R_X e estado inicial |+⟩^⊗n, que explora todos os k ao mesmo tempo. O k da solução emerge do equilíbrio entre benefício e custo. Variando μ, obtemos a fronteira de Pareto "custo × qualidade". Exige uma regressão válida **para todos os k** (ajustada numa amostra com k variado; os termos lineares passam a ser identificáveis, ver D16).
- **Ajuste após D20 (objetivo = mínimo de sensores)**:
  - **A (decisão por k crescente)**: para k = 1, 2, 3…, o QAOA com Dicke + XY minimiza a **violação** `V(x) = Σ_pares max(0, τ − D_jk(x))`, aproximada por regressão quadrática numa amostra aleatória (D17). As amostras são avaliadas com a função verdadeira. **A resposta é o primeiro k em que aparece uma configuração viável (V = 0).** Limite: não achar uma solução viável em k não prova que ela não existe.
  - **B (preço por sensor)**: `H(x) = Σ_i x_i + P · V̂(x)`, com mixer R_X e todos os k em superposição. A regressão V̂ é ajustada numa amostra com k variado. Varrer P traça a fronteira "nº de sensores × violação"; o menor k viável aparece quando P é grande.
  - Usamos a violação (déficit) e não o maximin porque ela soma **todos** os pares que faltam, é zero exatamente nas soluções viáveis e varia de forma mais suave.
- **Status**: adotada; A e B em notebooks separados. A executada e analisada em D21; B executada e analisada em D23 — com resultado melhor que A (amplificação de até ≈17× contra o sorteio, versus nenhuma amplificação de A em k = 13), com a ressalva de D23 item 5: essa amplificação é medida dentro do pool de 22, que já é construído para conter uma solução de 13.

## D19 — Avaliar o QAOA sem gabarito (proposta)

- **Contexto**: o valor do trabalho está em mostrar o quanto se pode **confiar** no QAOA num problema grande demais para a força bruta. Nesse cenário não existe gabarito.
- **Proposta**:
  1. **Construção sem gabarito** (D17): pool por critério de nó; QUBO por regressão em amostra aleatória.
  2. **Uso prático**: o QAOA gera amostras (shots). Cada configuração amostrada é avaliada com a função **verdadeira**, o que custa O(k × pares) por configuração (barato), e a resposta é a melhor amostrada. Avaliar algumas configurações não é circular; enumerar todas é.
  3. **Comparação justa com o mesmo orçamento**: o QAOA precisa vencer alternativas clássicas que usam o **mesmo número de avaliações** da função verdadeira:
     - amostragem uniforme aleatória com o mesmo número de shots (linha de base mínima: o QAOA amplifica boas soluções?);
     - guloso;
     - busca local.
     Métricas: melhor valor encontrado, E[D] sob a distribuição do QAOA contra a média uniforme, e o fator de amplificação P_QAOA(top 1%) / P_uniforme(top 1%).
  4. **Auditoria separada** (só onde é viável e só **depois** de tudo pronto): a força bruta mede a razão de aproximação real. Ela nunca alimenta nenhuma etapa anterior.
  5. **Escala**: repetir com n = 10, 14, 18, 22 qubits e p = 1, 2, 3 e observar se a qualidade relativa se mantém quando n cresce. É o argumento de confiança para o regime em que a força bruta é impraticável.
- **Limitação a declarar**: com 22 qubits a simulação ainda é clássica. O trabalho mede a **qualidade** das soluções do QAOA, não vantagem de tempo.
- **Status**: proposta.

## D20 — Objetivo redefinido: o MÍNIMO de sensores que detecta e distingue todos os vazamentos

- **Contexto**: requisito do grupo, esclarecido depois de D10–D11: usar o **menor número de sensores** capaz de **detectar** e **distinguir** os vazamentos. Isso muda o problema. Antes: "dado k, maximizar o pior par" (maximin). Agora: "minimizar k sujeito a todos os pares serem distinguíveis".
- **Formulação**:

  $$\min_x \sum_i x_i \quad \text{sujeito a} \quad D_{jk}(x) = \sum_i d_{i,jk}\, x_i \ge \tau \quad \forall\, (j,k)$$

  - **Detecção unificada com distinção**: acrescentamos um cenário fictício **"sem vazamento"** (impressão digital zero). Distinguir o vazamento j do "sem vazamento" é exatamente detectá-lo: D_j,nulo = Σ_{i∈S} A_ij² ≥ τ, ou seja, a resposta conjunta dos sensores passa de 3σ. Assim, uma única família de restrições cobre as duas exigências: 25 vazamentos detectáveis + nulo = 26 cenários e **325 pares**.
  - O problema é da família "cobertura de testes / códigos identificadores", que é NP-difícil. Isso é uma motivação legítima para heurísticas e QAOA.
- **Evidência (exploratória, heurística clássica gulosa submodular + busca local)**:
  - **Rede inteira**: **13 sensores** satisfazem todos os 325 pares (limite superior; o mínimo verdadeiro é desconhecido). 95% dos pares podem ser separados por um único sensor; os outros 5% exigem a soma de vários.
  - **Setorização, com cada vazamento atribuído ao setor onde o seu sinal é maior**: setor A, 6 sensores; setor C, 5; o **setor B sozinho é inviável** (há um par que os sensores de B não separam nem todos juntos). A união A+B+C (11) falha em 10 pares da rede inteira e precisa de reparo, chegando a ~15. B / resto chega a ~20. Para o objetivo "mínimo de sensores", a setorização **custa sensores** porque os pares entre setores e os vazamentos de fronteira dependem de sensores de outros setores.
  - **Pool de candidatos sem gabarito (22 qubits)**:
    - "campeões" (D17): viável, mas o melhor conjunto dentro dele tem **17** sensores (24 qubits: 15);
    - "cobertura redundante" (cobertura gulosa com meta 2τ por par, cortada em 20–22 nós): contém conjunto com **13** sensores.
    O critério do pool importa muito para este objetivo.
- **Consequências**: D10 (maximin com k fixo) deixa de ser o objetivo principal e passa a ser **ferramenta** dentro da Opção A (D18). A curva de D11 continua útil para o artigo.
- **Status**: adotada (objetivo). Critério do pool em aberto.


## D21 — Configuração do QAOA da Opção A

- **Hamiltoniano**: QUBO F2 de cada k (D16), convertida para Ising e **normalizada** pelo maior |coeficiente|. A normalização não muda a melhor configuração, mas deixa γ numa escala O(1), comparável entre k. No exemplo do Net1, coeficientes minúsculos levaram a γ ≈ −9,13.
- **Penalidade λ fora do circuito**: dentro do subespaço de k sensores, λ(Σx − k)² é constante (zero), e o mixer XY nunca sai desse subespaço. Os termos de penalidade só gerariam fase global e portas inúteis.
- **Estado inicial**: estado de Dicke |D_k⟩ carregado como vetor de estado (`SetStatevector`), atalho válido em simulação ideal. Em hardware, usar o circuito de Bärtschi & Eidenbenz (2019), com O(n·k) portas.
- **Mixer**: XY em **cadeia** (como no exemplo), com comparação contra o **anel** em k = 13, p = 1.
- **Otimização dos ângulos**: grade 8 × 8 de (γ, β) ∈ (0, π]² para o ponto inicial em p = 1. O exemplo partiu de (0,5; 0,5) arbitrário. Depois, COBYLA (máx. 80 iterações). Para p > 1, inicialização **INTERP** (Zhou et al., 2020). p máximo = 2, por custo de simulação (~1–2 s por avaliação com 22 qubits no Aer).
- **Faixa de k**: 11–14, em torno do guloso (13). 11 e 12 testam se o QAOA encontra soluções menores que a heurística clássica; a amostragem aleatória do notebook 01 não achou nenhuma viável abaixo de 13.
- **Avaliação**: 2000 shots do estado final, cada um avaliado com a violação **verdadeira**. Linha de base: 2000 configurações uniformes com o mesmo k. Métrica principal: amostras viáveis (V = 0) do QAOA contra o sorteio (amplificação).
- **Simulador**: Qiskit Aer, método `statevector` (22 qubits = 67 MB por vetor).
- **Resultado da 1ª execução (notebook 02, configuração acima)**:

  | k | p | amostras viáveis QAOA / 2000 | sorteio uniforme / 2000 | V mediana QAOA × sorteio |
  |---|---|---|---|---|
  | 11 | 1–2 | 0 | 0 | 16,0 × 16,1 |
  | 12 | 1–2 | 0 | 0 | 11,4 × 11,9 |
  | 13 | 1 / 2 | 11 / 13 | 14 | 8,9 × 9,2 |
  | 14 | 1 / 2 | 123 / **362** | 124 | **1,8** × 6,8 |

  - Só com k = 14 e p = 2 o QAOA amplificou as soluções viáveis (2,9×). Em k = 12–13 a energia ótima ficou praticamente igual à do estado inicial: o otimizador não encontrou ângulos úteis.
  - **Diagnóstico**:
    1. Normalizar pelo maior |coeficiente| deixa a energia com desvio de ~2,4 no subespaço, e a grade de γ começava em π/8, grossa demais para essa escala.
    2. O mixer XY em **cadeia** só troca sensores entre qubits vizinhos na numeração, e com p = 1 mistura muito pouco. Com a normalização pelo desvio-padrão, cadeia e anel melhoram a energia em só 0,02 desvio.
  - **Ajustes em teste**: normalizar H pelo desvio-padrão da energia no estado inicial; grade de γ mais fina perto de zero; mixer XY **completo** (todos os pares, como o 1º teste do exemplo do Net1); mais camadas.
- **Testes de ajuste (k = 13, H normalizado pelo desvio-padrão no subespaço)**:

  | configuração | melhora de ⟨E⟩ | viáveis / 2000 (acaso ≈ 14) |
  |---|---|---|
  | XY cadeia, p = 1 | 0,022 σ | 8 |
  | XY anel, p = 1 | 0,022 σ | 17 |
  | XY completo, p = 1 | 0,086 σ | 11–14 |
  | XY completo, p = 1, objetivo CVaR 5% | 0,084 σ | 13 |
  | XY completo, p = 2 (INTERP) | −0,011 σ | 13 |
  | XY completo, p = 3 (INTERP) | 0,019 σ | 11 |

  - Com 22 qubits e 497 420 configurações válidas, o QAOA de baixa profundidade **não amplifica** as soluções viáveis em k = 13: fica no nível do sorteio aleatório.
  - Aumentar p com COBYLA (60–80 iterações) piorou, o que indica uma paisagem difícil de otimizar, e não falta de expressividade.
  - O único ganho claro foi em k = 14, p = 2 (2,9× mais viáveis que o sorteio).
- **Status**: em revisão. Próximo passo proposto: estudo de **escala** (pools menores, n = 10–18, construídos pelo mesmo critério) para medir como a amplificação do QAOA varia com n e p (D19, item 5).

---

## D22 — Generalidade do algoritmo: QUBO válida para qualquer k (não fixo)

- **Contexto**: o enunciado do desafio exige que a metodologia **não dependa da rede/benchmark específico** e seja geral o bastante para outras topologias. Isso vale também para o número de sensores k: até aqui (D18, D21), o QAOA rodou na **Opção A**, uma QUBO diferente para cada k fixo (estado inicial de Dicke, mixer XY que preserva cardinalidade, penalidade λ(Σx−k)² que só serve para esse k). Trocar de rede ou de k exige reajustar a regressão e repetir todo o pipeline por valor de k.
- **Decisão**: o algoritmo final deve ser **geral em k** — uma única QUBO/Ising válida para **qualquer** número de sensores, não uma família de QUBOs por k fixo. Na prática, isso aponta para a **Opção B** (D18): sem restrição de cardinalidade, com custo por sensor `H(x) = Σ_i x_i + P·V̂(x)`, mixer padrão R_X e estado inicial |+⟩^⊗n, deixando o próprio otimizador decidir quantos sensores usar.
- **Por quê**: um algoritmo que só funciona varrendo k manualmente, um QUBO por vez, não atende ao requisito de generalidade do enunciado — ele embute k como hiperparâmetro externo em vez de deixar o problema resolver isso.
- **Consequência para o pipeline (pontos a seguir daqui para frente)**:
  1. **Amostragem de treino da regressão**: as configurações usadas para ajustar V̂(x) (D17) precisam variar o **número total de sensores**, não só variar quais sensores entre um k fixo. Isto é, não dá mais para amostrar só dentro de C(n,k); a amostra precisa cobrir toda a faixa de k relevante.
  2. **Termos lineares deixam de ser degenerados**: D16 já registrou que, com Σx = k fixo, os termos lineares (a_i) se confundem com os termos de par (o modelo efetivo vira só de pares). Com k livre, essa degenerescência desaparece e os a_i passam a ser identificáveis e a carregar informação real (o "custo" de ligar cada sensor individualmente).
  3. **Sem estado de Dicke, sem mixer XY**: como a cardinalidade não é mais uma restrição dura a preservar durante o circuito, o mixer padrão (R_X) e o estado inicial uniforme (|+⟩^⊗n) bastam — simplifica o circuito.
  4. **Avaliação muda de "curva por k" para fronteira de Pareto**: em vez da tabela "k fixo → viáveis em 2000 shots" (D21), o resultado principal passa a ser a fronteira **nº de sensores × violação**, variando o preço P (como já esboçado em D16/D18 para a Opção B).
  5. **Filtragem de dados**: qualquer corte de nós ou de cenários (D04–D09) continua valendo antes da QUBO, mas nenhum corte pode assumir um k específico — a filtragem tem que ser válida para a faixa inteira de k que o preço P for explorar.
- **Status**: adotada (decisão de desenho). Opção B ainda **não foi executada** (ver seção 9 do relatório, `03_QAOA_opcao_B_Net3.py`); esta decisão prioriza terminar essa execução em vez de aprofundar a Opção A.

---

## D23 — Configuração e resultados do QAOA da Opção B (notebook 03, executado)

- **Contexto**: a Opção B (D18-B) ficava escrita desde a formulação da QUBO "válida para qualquer k" (D16, atualização pós-D20), mas nunca tinha sido executada — o notebook 03 salvava `qaoa_opcao_B.pkl`, mas esse arquivo não existia. Esta entrada registra a primeira execução real, nos 22 qubits do pool (D13/D17), com a QUBO F2 da Opção B (D16) já recalibrada pelos notebooks 00/01 atuais.
- **Hamiltoniano**: `H_P(x) = Σ_i x_i + (P/τ)(α·S(x) + β)`, com S(x) a QUBO F2 da Opção B (termos lineares identificáveis porque k varia) e (α, β) a calibração V ≈ αS + β do notebook 01. Convertido para Ising pelas mesmas fórmulas da Opção A (D21) e normalizado pelo maior |coeficiente|.
- **Circuito**: estado inicial |+⟩^⊗22 (todas as configurações, qualquer k), camada de custo RZ/RZZ, **mixer R_X padrão** (ao contrário do mixer XY da Opção A, aqui ele é o desejado, porque o número de sensores deve poder variar). p = 1 e 2, grade 8×8 inicial + COBYLA (80 iterações), INTERP para p = 2, como na Opção A.
- **Preços testados**: P ∈ {1, 2, 4} (D16: P=1 → k baixo; P=2 → k≈13; P=4 → k≈14, na amostragem clássica prévia).
- **Avaliação**: 2000 shots por (P, p), violação verdadeira; linha de base = 2000 configurações sorteadas uniformemente com k também uniforme em [6, 20] (equivale ao QAOA com p = 0).
- **Resultado**:

  | P | p | k esperado ⟨k⟩ | amostras viáveis / 2000 | menor k viável | V mediana |
  |---|---|---|---|---|---|
  | 1 | 1 | 10,9 | 25 | 13 | 9,65 |
  | 1 | 2 | 10,2 | 1 | 14 | 10,08 |
  | 2 | 1 | 13,0 | 222 | 13 | 3,78 |
  | 2 | 2 | 13,3 | 326 | 13 | 2,08 |
  | 4 | 1 | 13,9 | 448 | 13 | 2,15 |
  | 4 | 2 | 14,6 | **851** | 13 | **0,49** |
  | uniforme (sorteio, p = 0) | — | ≈13 (faixa 6–20) | 49 | 13 | 17,33 |

  Figura `30_qaoa_opcao_B.png`.
- **Leitura**:
  1. **P = 1 (sensor "caro") é pior que o sorteio**: o preço empurra o QAOA para k ≈ 10–11, abaixo do mínimo viável (13), então quase nenhuma amostra passa a ser aceitável (25 e depois só 1 em 2000, contra 49 do sorteio). Preço baixo demais não serve ao objetivo "mínimo de sensores que funciona", só a "poucos sensores".
  2. **P = 2 e, principalmente, P = 4 amplificam fortemente a taxa de soluções viáveis**: 222–326 (P=2) e 448–851 (P=4) contra 49 do sorteio, um fator de amplificação de até **≈17×** (851/49) em P = 4, p = 2. A violação mediana cai de 17,33 (sorteio) para 0,49.
  3. **O mínimo encontrado continua sendo 13 sensores**, em todos os preços e também no sorteio — o mesmo valor da heurística gulosa (notebook 00) e da Opção A (notebook 02). Nenhuma amostra, do QAOA ou do sorteio, achou uma configuração viável com 12 ou menos.
  4. **Diferença em relação à Opção A**: com k fixo (D21/D18-A), o QAOA ficou no nível do sorteio em k = 13 (nenhuma amplificação) e só ganhou de fato em k = 14. Aqui, com k livre e um preço bem calibrado (P = 4), o QAOA ganha de forma clara e consistente — porque ele pode "gastar" um pouco mais de sensores (⟨k⟩ ≈ 14,6) exatamente onde o mixer XY de k fixo da Opção A não tinha essa liberdade.
  5. **Ressalva importante — circularidade residual do pool (ver D13, D17)**: o pool de 22 **não** vem de enumeração exaustiva (a circularidade "forte" que D17 proibiu), mas vem da **mesma função gulosa** (`guloso_cobertura`) usada para achar os 13 sensores, só que chamada com uma meta mais exigente (2τ em vez de τ) e parada em 22 nós. Isso garante, **por construção**, que o pool contém uma solução de 13 — e de fato, rodar o guloso de novo só dentro do pool já devolve 13 (notebook 00, seção 11). Por isso, "o QAOA achou 13 dentro do pool" prova menos do que parece: o pool foi moldado para conter essa resposta. O que o experimento desta entrada mostra **sem depender dessa circularidade** é mais estreito, mas ainda real: dado o pool (que já sabidamente contém uma solução viável), o QAOA da Opção B amostra essas soluções muito mais vezes que um sorteio uniforme no mesmo espaço — um resultado sobre a **eficiência da busca quântica dentro de um espaço dado**, não uma confirmação independente de que 13 é o mínimo do problema completo de 88 candidatos (isso continua sendo só uma conjectura da heurística clássica, D20).
- **Status**: adotada — D18-B concluída. P = 4 (p = 2) é a configuração recomendada desta formulação, com a ressalva do item 5 registrada para a seção de limitações do artigo.

## D24 — Pool estático (sem etapa adaptativa) testado e descartado: a compressão para ~22 qubits exige um critério adaptativo

- **Contexto**: a ressalva de D23 (item 5) levanta a pergunta de fundo: o pool de 22 precisa mesmo vir de um guloso **adaptativo** (a mesma família de algoritmo que resolve o problema final, só que com meta 2τ), ou dá para montá-lo com uma estatística **estática** por nó — calculada uma vez, sem olhar o que os outros nós já cobrem — e assim justificar o pool por "análise de dados" em vez de "limite de hardware"?
- **Experimento**: implementado um critério de ranking estático combinando (a) soma da contribuição de cada nó a todos os 325 pares e (b) frequência do nó como "campeão" (um dos `top_k` melhores separadores) entre os pares mais difíceis (menor D_jk usando os 88 candidatos inteiros). O ranking é calculado **uma única vez**; o pool é o prefixo desse ranking, e o **tamanho** do pool também é decidido por dados: para assim que o próprio prefixo, usado por inteiro, já cobre todos os pares com folga R·τ (sem nenhum corte por hardware).
- **Resultado**:

  | critério | tamanho natural (sem corte de hardware) | viável se truncado em 22? | sensores necessários dentro do pool |
  |---|---|---|---|
  | atual — guloso **adaptativo** (`pool_cobertura_redundante`, R=2, limite 22) | 22 (o corte é o próprio critério de parada) | sim | **13** (= gabarito dos 88 candidatos) |
  | estático (soma + campeões dos pares difíceis), R ∈ {1,5; 2,0; 2,5; 3,0} | **29 a 85** | **não** — nem usando o pool inteiro dá para cobrir todos os pares | 13–14, quando não truncado |
  | estático, variando quantil de "pares difíceis" e `top_k` (R=2) | 34 a 39 | não testado truncado | 13–14 |

  Em nenhuma variação testada o ranking estático chegou perto de 22 nós; truncar qualquer um deles em 22 produz um pool **inviável** (nem todos os 22 juntos separam todos os pares).
- **Leitura**: cobrir os pares de vazamento com sensores depende muito de **complementaridade** entre nós — dois sensores medianos juntos podem cobrir um par que nenhum dos dois cobre sozinho. Uma estatística por nó, calculada isoladamente, não enxerga essa complementaridade; só um critério **adaptativo** (que escolhe o próximo nó olhando o que falta cobrir dado o que já foi escolhido) consegue comprimir a cobertura em poucos nós. Isso é uma propriedade estrutural do problema, não uma escolha arbitrária de implementação.
- **Conclusão**: a circularidade fraca do pool (D23, item 5) **não é evitável mantendo o orçamento de qubits em ~22** — é o preço de caber na simulação. A narrativa correta para o artigo não é "o pool foi escolhido por análise de dados, sem limite de hardware", e sim: *testamos um critério sem nenhuma etapa adaptativa, e ele exige mais do que o dobro dos candidatos que cabem em 22 qubits (29–85, e inviável se cortado); isso mostra que comprimir para poucos qubits exige uma etapa que já "raciocina" sobre cobertura, então aceitamos a circularidade fraca do pool atual como necessária — e a mitigamos relatando-a explicitamente (D23) e validando a qualidade do pool contra o gabarito clássico (D17)*.
- **Status**: adotada — mantém `pool_cobertura_redundante` (D13/D20) como critério de pool. Resolve parcialmente a pendência "critério do pool" (abaixo): descarta a alternativa "estática sem gabarito nem adaptação" como estratégia viável para caber em ~22–26 qubits.

## D25 — Reconstrução reprodutível do critério estático e confirmação independente de 13 sensores

- **Contexto**: o critério estático de D24 foi explorado fora dos notebooks commitados (código não ficou no repositório, só os resultados em texto). Esta entrada reconstrói o critério com código versionado em `00_base_Net3.py` (seção 11.1, logo após o pool adaptativo), para que o experimento seja reprodutível e para checar se a circularidade fraca (D23, item 5) pode ser evitada caso mais qubits estejam disponíveis no futuro.
- **Critério** (parâmetros do ranking fixados *a priori*, antes de rodar): ranking por nó = soma normalizada (min-max) de **(a)** Σ_pares d_i,jk sobre os 325 pares + **(b)** frequência normalizada como "campeão" (um dos `TOP_K_CAMPEAO = 3` melhores separadores) entre os pares do quartil inferior de D_jk (`QUANTIL_PARES_DIFICEIS = 0,25`), usando os 88 candidatos inteiros. **Não inclui** uma medida de redundância/correlação entre sensores (D13 já testou pura redundância e descartou: só ela deixava 35 candidatos e piorava o ótimo para 60% do valor sem corte). O pool é o prefixo desse ranking; o tamanho é o menor prefixo que cobre todos os 325 pares com folga `R · τ`, testado para R ∈ {1,0; 1,10; 1,25; 1,5; 2,0; 2,5; 3,0}.
- **Resultado** (reprodução em `00_base_Net3.py`, função `tamanho_natural_pool`):

  | R | tamanho natural | viável truncado em 22? | sensores necessários dentro do pool (sem truncar) |
  |---|---|---|---|
  | 1,00 | **25** | não | 14 |
  | 1,10 | 25 | não | 14 |
  | 1,25 | 30 | não | 14 (13 em parte das ordens — ver D27) |
  | 1,50 | 32 | não | **13** |
  | 2,00 | 37 | não | 13 |
  | 2,50 | 48 | não | 13 |
  | 3,00 | 85 | não | 13 |

  Os números diferem um pouco dos citados informalmente em D24 (29 a 85), porque o código original daquela exploração não foi salvo; esta é a primeira versão com código reprodutível. A conclusão qualitativa é a mesma: nenhum R chega perto de 22, e truncar qualquer um desses prefixos em 22 nós é inviável.

  **Correção (reexecução de 05/12/2026)**: a primeira versão desta tabela trazia, para R ≤ 1,25, valores que não se reproduzem com o código versionado (R = 1,00 → 26 nós e 26 sensores, "nenhuma folga"; R = 1,10 → 27; R = 1,25 → 29). Rodando de novo o notebook 00 (cenário de sensor "bom", σ = 0,1 m), R = 1,00 e 1,10 dão o mesmo pool de **25 nós** e **14 sensores**, e R = 1,25 dá 30 nós e 14 sensores (a D27 mostra que esse 14 depende da ordem das linhas: o pool de 30 também contém uma solução de 13). As linhas de R ≥ 1,5 se reproduzem iguais. A causa da diferença não foi identificada (provavelmente uma versão anterior do código). A tabela acima já traz os valores reexecutados.
- **Escolha do R "oficial" — correção de um viés**: a primeira versão deste experimento escolhia o **menor R da lista testada** (R = 1,5) só por dar o menor pool, sem checar se o pool continuava bom — exatamente o tipo de escolha post-hoc que D17 pede para evitar. Testar R < 1,5 expôs o problema: **R pequeno não é de graça**. R = 1,0–1,10 (sem folga ou quase) dá o pool mais compacto (25 nós), mas o melhor que se consegue dentro dele são 14 sensores; R = 1,25 cresce para 30 nós e, na ordem padrão das linhas, continua em 14. Só R = 1,5 chegou a 13 nessa ordem. **Ressalva (D27)**: esse diagnóstico usa uma única ordem das linhas, e o guloso depende dela; testando 150 ordens, o pool de 30 nós (R = 1,25) também chega a 13 (em 23% das ordens), e o de 32 chega a 13 em 59%. Com o diagnóstico robusto, a regra de escolha daria R = 1,25. Existe um compromisso real entre **tamanho do pool** e **qualidade da melhor solução contida nele**. Por isso o critério de escolha do R passou a ser: **o menor R, na grade testada, cujo diagnóstico recupera o mesmo nº de sensores da linha de base da rede inteira** (13) — e não simplesmente o menor R testado. Nesta grade, isso dá **R = 1,5** (o mesmo valor da primeira versão, mas agora por um motivo real, não por conveniência).
- **O que R e τ significam, em linguagem simples**:
  - **τ (o limiar)** é a regra que diz quando os sensores conseguem diferenciar dois vazamentos: a diferença que eles enxergam entre os dois precisa ser pelo menos três vezes maior que a oscilação normal (ruído) do sensor. Abaixo disso, a diferença pode ser só ruído. Essa regra vale para a resposta final e **não muda** com R.
  - **R** só atua numa etapa anterior: a montagem do pool de candidatos. Ele diz quanta **sobra** o pool precisa ter. Com R = 1, o pool para de crescer assim que, juntando **todos** os seus nós, cada par de vazamentos mal passa do limiar. Com R = 1,5, só para quando todos os nós juntos passam do limiar com 50% de folga. Analogia: antes de escalar os titulares (os sensores finais), convoca-se um elenco (o pool). Um elenco sem reservas não deixa escolha; um elenco com sobra deixa escolher um time menor. R controla o tamanho dessa sobra.
- **O ranking avalia cada nó isoladamente — e é por isso que R importa**: a nota de cada nó (contribuição total aos pares + frequência como "campeão" dos pares difíceis) é calculada **para o nó sozinho**, sem olhar quais outros nós já estão no pool. Ela mede o mérito **individual**, não o quanto o nó **completa** os outros. Por construção, os pools de R diferentes são prefixos da mesma lista, então cada um contém os menores (o de 25 nós está inteiro dentro do de 32). Mesmo assim, o de 25 não contém nenhuma solução de 13, e o de 32 contém. A reexecução mostra por quê: os 13 sensores encontrados no pool de 32 ocupam, no ranking, as posições 1, 8, 9, 10, 17, 18, 20, 21, 24, 25, **29, 31 e 32** (nós 253, 15, 243, 127, 217, 219, 129, 257, 209, 131, **113, 143 e 184**). Três deles estão no fim da lista. Tirando esses três, **6 pares** de vazamentos ficam sem separar; e nenhum dos três resolve esses pares sozinho (o 113 separa 1 dos 6, o 184 separa 1, o 143 nenhum) — os 6 pares só passam do limiar com os três **combinados**. São nós de nota individual mediana, mas **complementares** ao resto do grupo. Um ranking individual não enxerga essa complementaridade, então coloca esses nós tarde, e o pool precisa crescer (R maior) até alcançá-los. É isso que fundamenta o uso de R: ele é o mecanismo que deixa o pool estático ir além dos nós individualmente melhores até incluir os complementares, sem recorrer a uma etapa adaptativa (que traria de volta a circularidade fraca).
- **Achado novo**: no R escolhido por esse critério (R = 1,5 nesta grade), o guloso dentro do pool estático (usado por inteiro, sem truncar) encontra exatamente **13 sensores** — o mesmo número da linha de base da rede inteira (D20) e do pool adaptativo (D23). Como o critério estático não é a mesma família de algoritmo que resolve o problema final, isso é uma confirmação **independente** de que 13 sensores bastam, livre da circularidade fraca que afeta o pool adaptativo. Continua **não** sendo uma prova de que 13 é o mínimo absoluto entre os 88 candidatos (D20 permanece uma conjectura da heurística clássica), mas deixa de ser plausível que "13" seja um artefato do guloso que constrói o pool de 22: um critério independente, calculado sem olhar a resposta, chega ao mesmo número.
- **Plumbing**: `base_net3.pkl` passa a salvar também `pool_estatico`, `d_pool_estatico`, `tabela_pool_estatico` e `diagnostico_pool_estatico`. O notebook 01 ganhou um interruptor `FONTE_POOL ∈ {"adaptativo", "estatico"}` (padrão: `"adaptativo"`, comportamento inalterado) que decide qual pool alimenta a regressão QUBO e, por efeito cadeia (`qubos.pkl`), os notebooks 02/03. Os notebooks 02/03 não foram alterados.
- **Limitação que permanece**: mesmo o pool estático escolhido pela qualidade (32 nós, R = 1,5) excede o orçamento de ~22-26 qubits viável em simulação de vetor de estado exata (D13) nos recursos usados neste trabalho. Rodar o QAOA dentro dele é **plumbing pronto, mas não executado nesta entrega** — ficaria como trabalho futuro condicionado a mais memória/GPU (ver discussão de precisão simples / backend GPU do Aer). Também testamos se rodar em GPU no Colab resolveria: não sozinho — o laço de otimização da Opção B (`03_QAOA_opcao_B_Net3.py`) enumera classicamente todos os 2ᴺ estados para calcular a energia exata (arrays `BITS`/`PESO`/`E`), o que em N=32 exigiria mais de 200 GiB de RAM do sistema (não de GPU) só para esses arrays — um gargalo clássico anterior ao simulador quântico, que precisaria ser reescrito para amostragem por shots antes de qualquer tentativa de rodar em 30+ qubits.
- **Status**: adotada — fortalece a confiança em "13" sem custar nenhuma execução quântica adicional. Não resolve a circularidade fraca do pool usado pelo QAOA (que continua sendo o adaptativo de 22), só fornece evidência clássica independente a favor do mesmo número.

---

## D26 — Segundo cenário de sensor: "melhor do mercado" (σ = 0,04 m), cadeia 00–03 completa

- **Contexto**: o σ = 0,1 m de D08 corresponde a um sensor bom, mas não ao melhor disponível. A pesquisa de fichas técnicas (D08) achou ±0,04% FS (≈ ±0,04 m em 0–10 bar) como melhor exatidão. Como σ define a matriz A, e dela saem os detectáveis, os pares, o pool, a QUBO e o QAOA, mudar σ muda o problema inteiro.
- **Decisão**: manter σ = 0,1 m como cenário **principal** ("bom", saídas em `saidas/`) e rodar um **segundo cenário** ("melhor", σ = 0,04 m, saídas em `saidas_melhor/`) com a mesma cadeia e os mesmos parâmetros. O cenário é escolhido por `CENARIO_SENSOR` na célula de configuração de cada notebook (ou pela variável de ambiente de mesmo nome). Os notebooks 01–03 conferem que o `base_net3.pkl` lido é do mesmo cenário.
- **Ajustes de código para o cenário não depender de "13"**: as faixas de k passam a ser centradas no guloso do notebook 00 (`K_BASE = len(baseline_rede)`): `K_TESTE = K_BASE−5 … K_BASE+3` (01) e `K_FAIXA = K_BASE−2 … K_BASE+1` (02). No cenário "bom" isso reproduz exatamente as faixas antigas (8–16 e 11–14). No 01, só entram os k com C(22, k) ≥ 2 × 3000 configurações distintas, porque a amostragem por rejeição trava quando há menos combinações que amostras (com K_BASE = 16 a faixa ia até 19, e C(22,19) = 1540). Os preços P da Opção B (03) foram mantidos em {1, 2, 4}, sem recalibrar.
- **Por quê**: o σ é a suposição mais frágil do trabalho (D08). Mostrar a cadeia inteira com o melhor sensor responde à pergunta "e se a companhia comprar o melhor equipamento?" sem descartar a linha de base já analisada.
- **Resultados** (σ = 0,04 m × σ = 0,1 m):

  | | bom (0,1 m) | melhor (0,04 m) |
  |---|---|---|
  | vazamentos detectáveis | 25 | **32** (13 G, 15 M, 4 P) |
  | pares (com o nulo) | 325 | **528** |
  | guloso, rede inteira | 13 | **16** |
  | pool adaptativo de 22 viável? | sim | sim |
  | pool estático (D25), R escolhido | 32 nós (R = 1,5) | **70 nós** (R = 1,5) |
  | pool coletivo (D27) | 29 nós | **70 nós** (não encolhe) |
  | campeões por par, todos os empatados (D28) | 32 nós | 38 nós |
  | **mínimo exato, rede inteira** (auditoria, notebook 00b) | 13 | **15** |
  | mínimo exato dentro do pool adaptativo de 22 | 13 | **16** |
  | mínimo exato dentro do estático / coletivo | 13 / 13 | 15 / 15 |
  | mínimo exato dentro dos campeões (D28) | 13 | **25** |
  | QUBO F2, Spearman fora da amostra (Opção B) | 0,92 | 0,875 |
  | Opção A: menor k com amostra viável (QAOA / sorteio) | 13 / 13 | 16 / 16 |
  | Opção A: melhor amplificação de viáveis sobre o sorteio | 2,9× (k = 14, p = 2) | 2,1× (k = 16, p = 1) |
  | Opção B: melhor nº de viáveis em 2000 (QAOA / sorteio) | 851 / 49 (P = 4, p = 2) | 10 / 4 (P = 4, p = 2) |
  | Opção B: menor k viável amostrado | 13 | **17** (pior que o guloso) |
  | tempo (02 + 03, esta máquina) | — | 39 min + 19 min |

- **Leitura**:
  1. **O sensor melhor pede mais sensores, não menos.** Ele torna 7 vazamentos a mais visíveis, e o objetivo (D20) exige detectar e distinguir todos os visíveis. O problema fica maior (528 pares) e o mínimo sobe de 13 para **15** (ótimo exato, auditoria do notebook 00b). O guloso acha 16, ou seja, neste cenário ele não é ótimo; no cenário "bom" ele era.
  2. **A compressão para 22 qubits ainda funciona** (o pool adaptativo contém uma solução de 16), mas o critério estático de D25 piora muito (70 nós), reforçando que a compressão exige um critério adaptativo (D24).
  3. **O ganho do QAOA encolhe.** Na Opção A, a amplificação cai e p = 2 fica pior que p = 1 em k = 16 e 17. Na Opção B, os preços calibrados para o cenário "bom" empurram o QAOA para k ≈ 12–13, abaixo do mínimo viável (16): quase nenhuma amostra é viável e o menor k viável amostrado (17) é pior que o guloso. Isso **não** mostra que a Opção B falha neste cenário; mostra que P precisa ser recalibrado quando o número de pares muda (V̂/τ cresce com o nº de pares).
  4. **Neste cenário o pool adaptativo de 22 perde o ótimo**: a melhor solução dentro dele tem 16 sensores, contra 15 na rede inteira. Isso põe um teto em qualquer resposta do QAOA (que só escolhe entre os 22): a Opção A chegou a k = 16, que é o melhor possível dentro do pool, e não ao ótimo global. Os pools que mantêm o 15 (estático e coletivo, 70 nós) estão muito acima de `MAX_QUBITS`.
  5. **Os critérios de pool sem circularidade pioram com o sensor melhor** (detalhe em D28). D25: com R = 1,00 / 1,10 / 1,25 / 1,50 os prefixos têm 49 / 51 / 53 / 70 nós e o diagnóstico guloso acha 40 / 21 / 21 / 16 sensores; só R = 1,5 recupera o guloso. D27: os rankings coletivos não encolhem os 70 nós sem perder qualidade (insubstituibilidade com R = 1,25: 65 nós, 19 sensores; com R = 1,5: 70 nós, 15 sensores em só 48% das ordens), então a regra mantém o pool estático. D28: os campeões ficam em 38 nós, mas a melhor solução dentro deles tem 25 sensores: com 528 pares e vazamentos menores, o melhor nó de cada par isolado é um mau time.
- **Reprodução**: `cd trabalho/notebooks && CENARIO_SENSOR=melhor ../../.venv/bin/python <notebook>.py`, na ordem 00 → 01 → 02 → 03 (ou trocar `CENARIO_SENSOR` na célula de configuração, no Colab). Os logs desta execução estão em `saidas_melhor/log_*.txt`. Observação: o `saidas_melhor/base_net3.pkl` desta execução foi gerado **antes** dos pools de D27/D28 entrarem no notebook 00; para o notebook 00b, rodar o 00 de novo neste cenário. Isso leva **≈ 1 hora** (não segundos): o diagnóstico de D27 roda o guloso em 150 ordens para cada prefixo, e com pools de 50–70 nós cada ordem custa ≈ 1 s. O pool adaptativo e a matriz `d` não mudam, então os resultados de QAOA acima continuam válidos. Os números de pool e de mínimo exato desta tabela vêm de uma execução do 00 atual (seções 11.1–11.3) nos dois cenários, seguida do 00b.
- **Status**: adotada como cenário de sensibilidade. Recalibrar P da Opção B para o cenário "melhor" fica pendente.

## D27 — Ranking por contribuição coletiva (Shapley e insubstituibilidade) dentro do pool estático

- **Contexto**: o ranking estático de D25 avalia cada nó **isoladamente**, e por isso deixa no fim da lista nós de mérito individual mediano mas complementares ao grupo (D25, nós 113, 143 e 184). A pergunta é se, partindo dos 32 nós do pool estático, um ranking pela **contribuição ao grupo** encolhe o pool sem perder a solução de 13 sensores e sem reintroduzir circularidade.
- **Fronteira da circularidade**: o pool adaptativo (D13/D20) é circular porque escolhe o próximo nó olhando os que **já escolheu** — isso é montar uma solução. Os dois critérios abaixo calculam a nota de **todos** os nós de uma vez, sem depender de uma escolha anterior e sem usar a linha de base nem o gabarito. Eles olham combinações, mas não constroem nenhuma.
- **Valor de um conjunto de sensores**: F(S) = Σ_pares min(D_jk(S), τ), quanto de cada par já está separado, contando só até o limiar.
- **Critérios** (definidos antes de rodar):
  1. **Shapley (Monte Carlo)**: sorteia uma ordem dos 32 nós, liga-os um a um e anota quanto cada um acrescentou a F; a nota é a média sobre muitas ordens. Um nó que repete o que outros já fazem acrescenta pouco na maioria das ordens; um nó que fecha um buraco acrescenta muito. Conferência: a soma das notas é igual a F(pool) = 2925.
  2. **Insubstituibilidade**: para cada par, a fatia da separação (até τ) que o nó segura entre todos os nós do pool; soma sobre os pares. Um par que poucos nós separam dá fatias grandes a esses nós. Determinística e sem parâmetros.
  - Novo pool = prefixo de cada ranking, com o tamanho decidido pela mesma regra de folga R de D25 (grade inteira reportada).
- **Ajuste de precisão do Shapley (não de resultado)**: o plano era 2000 ordens, mas o ranking não convergiu (erro-padrão de até ≈9 nas notas, contra diferenças de 0,1 entre vizinhos; com sementes diferentes, a correlação de postos com a referência de 50 000 ordens ficou entre 0,66 e 0,87). Subimos para `N_PERMUTACOES_SHAPLEY = 50000` (≈3 s). Mesmo assim, os nós do fim da lista têm notas quase empatadas (ex.: 195 = 73,8 e 129 = 73,7), e a ordem entre eles ainda varia com a semente.
- **Achado metodológico — o diagnóstico depende da ordem das linhas**: o guloso + busca local (seção 10) desempata pelo primeiro nó da tabela. O **mesmo conjunto** de nós pode dar 13 ou 14 sensores conforme a ordem em que os nós aparecem. Ex.: os 32 nós do pool estático dão 13 em 59% de 150 ordens aleatórias e 14 nas demais; o pool de 30 (R = 1,25), que D25 registrava como "14", chega a 13 em 23% das ordens. Por isso o diagnóstico passou a ser feito em `N_ORDENS_DIAGNOSTICO = 150` ordens, reportando o menor número e a fração de ordens que o atinge. Isso também afeta a escolha do R de D25 (ver ressalva lá).
- **Resultado** (`00_base_Net3.py`, seção 11.2; 150 ordens por linha):

  | ranking | R | tamanho | sensores (melhor ordem) | fração das ordens |
  |---|---|---|---|---|
  | individual (D25) | 1,00–1,10 | 25 | 14 | 100% |
  | individual (D25) | 1,25 | 30 | 13 | 23% |
  | individual (D25) | 1,50 | 32 | 13 | 59% |
  | Shapley | 1,00 | 27 | 25 | 100% |
  | Shapley | 1,10 | 28 | 14 | 100% |
  | Shapley | 1,25 | 30 | 13 | 62% |
  | Shapley | 1,50 | 32 | 13 | 66% |
  | insubstituibilidade | 1,00 | 27 | 25 | 100% |
  | insubstituibilidade | 1,10 | 28 | 14 | 100% |
  | insubstituibilidade | 1,25 | **29** | **13** | **100%** |
  | insubstituibilidade | 1,50 | 32 | 13 | 63% |

  - Os dois rankings coletivos concordam entre si e reordenam muito a lista individual (correlação de postos com o ranking individual ≈ 0,2). O nó 143, 31º no ranking individual, vira 1º no Shapley e 2º na insubstituibilidade; o 15 vira 1º–2º; o 215 (28º individual) vira 6º. Já o 113 e o 184 continuam no terço final.
  - **Melhor pool**: insubstituibilidade com R = 1,25, **29 nós**, que contém uma solução de 13 em **todas** as ordens testadas. Ficam de fora 189, 193 e 195. Com o Shapley de semente 0, o prefixo de 29 é o mesmo; com a semente 42, o 129 troca de lugar com o 195 (empate dentro do erro).
  - **Nenhum ranking chega a 22**: prefixos de 22 nós não separam todos os pares em nenhum dos três rankings. Qualquer lista fixa precisa de 24 a 27 nós só para ser viável (sem folga), e de 29 a 30 para conter 13.
- **Leitura**: medir a contribuição coletiva ajuda — o pool cai de 32 para 29 e o diagnóstico fica estável —, mas o ganho é pequeno. O limite está na forma "prefixo de uma lista fixa": uma lista ordena nós, mas não consegue representar que um par difícil precisa de **uma combinação** específica. Chegar a ~22 sem circularidade exigiria outro formato (ex.: escolher por par ou por grupo de pares, ou cortes exatos como dominância dentro do pool), não apenas uma ordem melhor.
- **Plumbing**: `base_net3.pkl` passa a salvar `shapley_pool_estatico`, `insubstituibilidade_pool_estatico`, `tabela_pool_coletivo` e `pool_coletivo` (29 nós). Nenhum notebook posterior usa o pool coletivo ainda.
- **Status**: adotada como análise; o pool coletivo de 29 substitui o estático de 32 como "menor pool sem circularidade com 13 sensores". Continua maior que `MAX_QUBITS` = 22. Ressalva herdada de D25: a regra que escolhe o R ainda usa o número da linha de base (13) como alvo.

---

## D28 — Campeões por par: escolher o pool pelo par, e não por uma lista; e comparação com σ = 0,04 m

- **Caminho até aqui (resumo)**: D25 ordena os 88 candidatos por mérito **individual** e corta um prefixo com folga R (32 nós). D27 reordena esses 32 pela contribuição **ao grupo** (Shapley e insubstituibilidade) e chega a 29 nós (insubstituibilidade, R = 1,25), ainda com 13 sensores. As duas são listas: nenhuma lista fica viável com 22 nós, porque uma lista não representa que um par difícil precisa de uma combinação específica de nós.
- **Critério novo**: olhar **cada par separadamente**. Para cada um dos pares, fica o nó com a maior nota `d_i,jk` naquele par (o **campeão**). O pool é o conjunto de todos os campeões. Não há R, limiar, ranking nem sorteio; cada par é decidido sozinho, sem depender de outra escolha, e sem linha de base ou gabarito: fica do lado seguro da fronteira de circularidade de D27.
- **Escopos testados** (quem pode concorrer a campeão): a rede inteira (88), o pool estático de D25 (32) e o pool coletivo de D27 (29).
- **Empates**: há nós com notas iguais em alguns pares; há até nós com linhas idênticas em todos os pares (217, 219 e 225; 35 e 181), que se comportam como o mesmo ponto hidráulico. Na exploração inicial o desempate ficou por conta do ruído de ponto flutuante, o que deu pools que pareciam viáveis (29 nós com 13 sensores na rede inteira; 24 dentro do estático; 21 dentro do coletivo). Com regra explícita (`TOL_EMPATE = 1e-9`), testamos duas variantes:
  - **menor número**: fica só o empatado de menor número. Todos os pools ficam **inviáveis**: falham em 1 a 3 pares, sempre pares cujo campeão sozinho não chega a τ. O motivo é que nós idênticos às vezes são necessários **juntos** (o modelo soma as notas de sensores com ruído independente, então dois sensores no mesmo ponto valem mais que um).
  - **todos os empatados** (adotada): ficam todos os nós empatados no topo. Justificativa: nós empatados são intercambiáveis naquele par, e escolher um pelo número é arbitrário. **Ressalva de transparência**: esta regra foi adotada depois de ver que "menor número" deixava pares sem separar.
- **Limite do critério**: ele não garante viabilidade por construção. Um par cujo melhor nó sozinho não chega ao limiar (16 dos 325 pares com σ = 0,1; 2 dos 528 com σ = 0,04) só fica separado se outros campeões ajudarem por acaso. Por isso cada pool é conferido com `pares_faltando`.
- **Resultados** (`00_base_Net3.py`, seção 11.3; auditoria exata em `00b_comparacao_pools_sensor_Net3.py`, programação inteira, só depois de construídos os pools — D17). "Qubits" desconta os nós obrigatórios (sem eles algum par não se separa nem com o resto do pool; podem ser fixados em 1 fora do circuito):

  | pool | σ = 0,10: nós / qubits / mínimo exato | σ = 0,04: nós / qubits / mínimo exato |
  |---|---|---|
  | ótimo global (88 candidatos) | 88 / — / **13** | 88 / — / **15** |
  | adaptativo (D20) | 22 / 21 / 13 | 22 / 18 / 16 |
  | estático (D25) | 32 / 32 / 13 | 70 / 70 / 15 |
  | coletivo (D27) | 29 / 28 / 13 | 70 / 70 / 15 |
  | campeões na rede inteira, menor número | 28, inviável | 34, inviável |
  | campeões no estático, menor número | 22, inviável | 34, inviável |
  | campeões no coletivo, menor número | 19, inviável | 34, inviável |
  | campeões na rede inteira, todos empatados | 32 / 32 / 13 | 38 / 31 / 25 |
  | campeões no estático, todos empatados | 27 / 27 / 13 | 38 / 31 / 25 |
  | **campeões no coletivo, todos empatados** | **24 / 23 / 13** | 38 / 31 / 25 |

- **Leitura**:
  - Com σ = 0,10 m, os campeões dentro do pool coletivo (com todos os empatados) dão o menor pool estático até agora que ainda contém o ótimo: **24 nós, 23 qubits, 13 sensores**. Fica a 1 qubit de `MAX_QUBITS`. Mas o número depende da regra de empate, o que torna o resultado frágil.
  - Com σ = 0,04 m, o quadro muda: o pool estático de D25 cresce para 70 nós (R = 1,5) e o coletivo de D27 não consegue encolhê-lo (nenhum prefixo coletivo contém uma solução de 16 ou menos em todas as ordens testadas, então a regra mantém os 70). Os campeões ficam em 38 nós, mas a melhor solução dentro deles é **25** sensores, contra o ótimo de 15: com mais pares e mais vazamentos pequenos, os campeões são bons em pares isolados e ruins em conjunto.
  - Só o pool adaptativo (D20) cabe em 22 qubits nos dois cenários. Com σ = 0,04 m ele perde 1 sensor (16 contra o ótimo de 15).
- **Ajuste em D27 feito junto**: a regra que escolhe o pool coletivo exigia "sensores **iguais** aos da linha de base"; passou a "**no máximo** os da linha de base". No cenário σ = 0,04 m o diagnóstico encontra 15, abaixo do guloso de 16, e a regra antiga rejeitava esse caso. Não muda nenhum resultado (σ = 0,1: igual; σ = 0,04: nenhum prefixo atinge isso em 100% das ordens).
- **Custo**: o notebook 00 com σ = 0,04 m leva cerca de 1 hora (o diagnóstico em 150 ordens com pools de 50–70 nós custa ≈ 1 s por ordem).
- **Plumbing**: `base_net3.pkl` passa a salvar `tabela_campeoes`, `campeoes` (todos os escopos e regras) e `pool_campeoes` (rede inteira, todos os empatados). O notebook `00b_comparacao_pools_sensor_Net3` lê `saidas/` e `saidas_melhor/` (ambos precisam ter sido gerados pelo notebook 00 atual) e grava `saidas/comparacao_pools_sensor.pkl`. Nenhum notebook de QAOA usa esses pools ainda.
- **Status**: adotada como análise. Os campeões não substituem o pool adaptativo: são viáveis só com a regra de empate adotada depois, e no cenário σ = 0,04 m perdem muita qualidade.

---

## D29 — Poda por regressão: do pool coletivo (29) para 22 nós sem circularidade

- **Contexto**: os pools sem circularidade (D25: 32 nós, D27: 29, D28: 24) contêm a solução de 13 sensores, mas nenhum cabe em `MAX_QUBITS` = 22. D27 e D28 mostraram que nem uma lista melhor nem a escolha por par chegam a 22 sozinhas. A pergunta aqui é se dá para **descartar** nós de um desses pools, escolhendo quais por um critério que não use o gabarito, sem perder a solução de 13.
- **Ideia**: a regressão F2 (D16), a mesma que monta a QUBO no notebook 01, aproxima a violação por `V̂(x) = c + Σ aᵢxᵢ + Σ bᵢⱼxᵢxⱼ`. Os coeficientes dizem duas coisas: `aᵢ` é quanto ligar o nó i reduz a violação; `bᵢⱼ > 0` indica que i e j fazem o mesmo trabalho (juntos ajudam menos que a soma dos dois). A **nota marginal** de cada nó, `gᵢ = aᵢ + p·Σⱼ bᵢⱼ` (p = fração média de sensores ligados na amostra), mede quanto ele reduz a violação numa configuração típica. Uma nota perto de zero indica um nó redundante com o resto do pool.
- **Decisão** (`00_base_Net3.py`, seção 11.4; parâmetros fixados antes de rodar):
  1. Pool de partida: o coletivo de D27 (29 nós com σ = 0,10 m).
  2. Os nós **obrigatórios** (D28; aqui só o 113) nunca são cortados e ficam **fora** da regressão.
  3. Sortear `N_AMOSTRA_PODA = 30000` configurações aleatórias dos 28 nós livres, com k sorteado em `K_FAIXA_PODA = (6, 20)` (a mesma faixa da Opção B no notebook 01), e calcular a V verdadeira de cada uma.
  4. Ajustar a F2 (mínimos quadrados com peso (1 − V/V_max)^`POTENCIA_PESO_F2` = 4, com termos lineares e de par: 407 coeficientes) e calcular g.
  5. Cortar os `len(pool) − MAX_QUBITS` = 7 nós livres de **maior** g. O pool podado tem 22 nós, com o obrigatório 113 como qubit comum (os notebooks 01–03 não precisam de lógica para nós fixos).
  6. A semente oficial é `SEMENTE` = 42. `N_SEMENTES_PODA = 5` sementes (42 a 46) são rodadas só para medir a estabilidade do corte.
- **Por que não é circular (D17)**: a amostra é aleatória, a regressão é ajustada uma única vez e não monta nenhuma solução. O pool adaptativo (D13/D20), por outro lado, escolhe cada nó olhando os já escolhidos. O tamanho do corte vem só do limite de qubits. O gabarito e o mínimo exato não entram na construção; aparecem só na auditoria abaixo. **Ressalva herdada de D27**: o pool de partida foi escolhido por uma regra que usa a linha de base (13) como alvo.
- **Resultado** (σ = 0,10 m; o notebook 00 completo leva ≈ 6 min, ≈ 11 s por semente na poda):

  | semente | nós cortados | diagnóstico guloso (150 ordens) | mínimo exato (auditoria) |
  |---|---|---|---|
  | **42 (oficial)** | 229, 237, 239, 241, 243, 247, 251 | 13 em 100% | **13** |
  | 43 | 229, 237, 239, 241, 243, 249, 251 | 13 em 100% | 13 |
  | 44 | 229, 237, 239, 241, 243, 247, 249 | 13 em 100% | 13 |
  | 45 | 229, 237, 239, 241, 243, 249, 251 | 13 em 100% | 13 |
  | 46 | 229, 237, 239, 241, 243, 249, 251 | 13 em 100% | 13 |

  - **Pool podado oficial (22 nós)**: 15, 50, 113, 127, 129, 131, 143, 184, 209, 211, 213, 215, 217, 219, 225, 231, 249, 253, 255, 257, 259, 263.
  - **Comparação com o acaso** (auditoria): cortando 7 dos 28 nós livres ao acaso, 300 vezes, o mínimo continua 13 em só **19%** dos cortes, e o pool fica **inviável em 47%**. A regressão acerta nas 5 sementes.
  - **Quem sai**: todos os cortes são do aglomerado do sudeste (229–251), onde vários nós vizinhos veem os mesmos vazamentos. 229, 237, 239, 241 e 243 saem em todas as sementes. Os outros 2 cortes vêm de 247, 249 e 251, que têm notas quase empatadas (≈ −2,2) e trocam de lugar conforme a semente, sem efeito no mínimo. Os nós mais úteis pela nota são 15 e 143 (g ≈ −33), seguidos de 263, 259, 257 e 184 (≈ −14).
- **Testes exploratórios antes da implementação** (script fora do repositório, mesma lógica, auditoria com `milp`):
  - Com 3000 configurações, o corte no pool de 29 também manteve 13 nas 5 sementes, mas no pool estático de 32 (10 cortes, 529 coeficientes) só em 2 de 5; com 30000 subiu para 4 de 5. Por isso `N_AMOSTRA_PODA = 30000`.
  - No pool dos campeões (24 nós, 1 corte) a regressão manteve 13, mas o acaso também mantém em 75%: o teste diz pouco.
  - **Fixar em 1 os nós de g mais negativo** (em vez de cortar os de g maior) perde a solução ótima: 14 sensores no pool de 29 e 15 no de 32. A nota mede utilidade média em configurações aleatórias, não pertencer ao ótimo; serve para descartar redundantes, não para garantir quem fica.
- **Alternativas consideradas**:
  - Incluir os obrigatórios ligados em todas as configurações sorteadas (em vez de deixá-los fora da regressão): não testada. Foi mantida a versão testada antes da implementação para não escolher o desenho depois de ver resultados.
  - Descida de gradiente para ajustar a regressão: desnecessária. O problema de mínimos quadrados é convexo e linear nos coeficientes, e `lstsq` dá o mínimo exato. Melhorar a regressão exigiria mudar o modelo ou o critério de erro, não o método de minimização.
- **Limitações**:
  - O critério não garante viabilidade nem qualidade por construção: se dois nós redundantes forem necessários **juntos** para algum par, a nota pode apontá-los como descartáveis. A auditoria com o mínimo exato continua obrigatória.
  - Só o cenário principal (σ = 0,10 m) foi analisado. No cenário σ = 0,04 m (D26) o pool coletivo tem 70 nós (2486 coeficientes), e a poda não foi rodada nem avaliada.
  - A auditoria (mínimo exato e cortes aleatórios) foi feita por script avulso; o notebook `00b_comparacao_pools_sensor_Net3` ainda não inclui o pool podado.
  - Os textos de "Leitura" dos notebooks 01–03 descrevem os números do pool adaptativo; numa execução com `FONTE_POOL = "podado"` os números valem os desta entrada e dos logs em `saidas/pool_podado/`.
- **Plumbing**: `base_net3.pkl` passa a salvar `pool_podado`, `cortados_poda`, `nota_poda` e `tabela_poda`; `parametros` inclui `OBRIGATORIOS_COLETIVO`, `POOL_PODADO` e `CORTADOS_PODA`.
- **QUBO e QAOA no pool podado (notebooks 01–03, `FONTE_POOL = "podado"`)**:
  - **Plumbing**: o interruptor `FONTE_POOL` de D25 ganhou a opção `"podado"` e passou a valer nos três notebooks 01–03 (também pela variável de ambiente `FONTE_POOL`). Com uma fonte diferente de `"adaptativo"`, `qubos.pkl`, `qaoa_opcao_A.pkl`, `qaoa_opcao_B.pkl`, as figuras e os logs vão para a subpasta `saidas/pool_<fonte>/`, e os resultados do pool adaptativo em `saidas/` ficam intactos. `qubos.pkl` registra a fonte, e 02/03 conferem que ela bate. Nenhum outro parâmetro dos notebooks 01–03 foi mudado (mesmos K_TESTE, tamanhos de amostra, faixa de k, P ∈ {1, 2, 4}, p ≤ 2, 2000 shots).
  - **Qualidade da QUBO F2 (notebook 01, amostra de teste)**: a F2 imita melhor a violação no pool podado. Opção A, k = 13: Spearman 0,97 (adaptativo 0,95), precisão no top 5% 64% (38%). Opção B: Spearman 0,93 (0,92). Em compensação, configurações viáveis são mais raras: com k = 13, 5 em 3000 sorteios (adaptativo 30), porque o pool adaptativo foi montado com folga 2τ por par e o podado é enxuto.
  - **Opção A (notebook 02, ≈ 24 min)**:

    | k | p | viáveis em 2000 shots: QAOA / aleatório (podado) | idem (adaptativo) |
    |---|---|---|---|
    | 13 | 1 | 2 / 2 | 11 / 14 |
    | 13 | 2 | 2 / 2 | 13 / 14 |
    | 14 | 1 | 58 / 36 (1,6×) | 123 / 124 (1,0×) |
    | 14 | 2 | 75 / 36 (2,1×) | 362 / 124 (2,9×) |

    O QAOA acha configuração viável com **13 sensores** (o ótimo), mas com k = 13 não amplifica: as configurações viáveis são tão raras (≈ 0,1%) que 2000 shots não distinguem o QAOA do acaso. A energia, porém, cai bem abaixo da do estado uniforme (k = 13, p = 2: −0,08 contra 0,51), e a mediana de V cai de 8,5 para 6,8: o QAOA concentra a probabilidade em configurações melhores, só não o bastante para chegar às viáveis com 2000 shots.
  - **Opção B (notebook 03, ≈ 15 min)**: o melhor caso continua sendo P = 4, p = 2: **301 shots viáveis contra 23 do estado uniforme (13×)**, k mediano 14, menor k viável 13 (o ótimo). No pool adaptativo eram 851 contra 49 (17×), k mediano 15. Com P = 2, p = 2: 113 contra 23 (adaptativo 326 contra 49).
  - **Nós escolhidos (Opção B)**: o notebook 03 passou a gravar as configurações medidas (`amostras`, `amostras_uniforme`) e a tabela das viáveis (`configs_viaveis`, com os nós de cada uma) em `qaoa_opcao_B.pkl`, e lista as viáveis e a frequência de cada nó (seção 5). A reexecução reproduziu a tabela acima. Nas 6 execuções (P, p), o QAOA mediu **9 configurações viáveis com 13 sensores, todas diferentes** (1 shot cada). Seis nós estão em todas as 9: **15, 113, 127, 129, 131, 143**; 263 está em 8 e 253 em 7. Os outros 5 sensores variam entre grupos de nós equivalentes (217/219/225, que têm linhas idênticas em `d`; 209/211/213/215; 249/253/255; 50, 184, 257). Ou seja: o problema tem muitas soluções ótimas com um núcleo fixo de 6 nós, e o QAOA encontra várias delas, sem preferir uma. Exemplo (P = 4, p = 2): 15, 113, 127, 129, 131, 143, 211, 215, 217, 225, 249, 255, 263.
  - **Leitura**: no pool sem circularidade, a cadeia QUBO → QAOA funciona: as duas opções encontram a solução ótima de 13 sensores e a Opção B amplifica as configurações viáveis 13 vezes sobre o acaso. Os números absolutos são menores que no pool adaptativo porque o problema é mais difícil (menos soluções viáveis), não porque a QUBO seja pior. Essa comparação é a mais honesta das duas: o pool adaptativo "facilita" o problema por ter sido construído com a mesma lógica gulosa da resposta (D23, item 5).
  - **O que não foi ajustado** (resolvido em D30 por varredura de P): os preços P da Opção B foram calibrados para o pool adaptativo. No notebook 01, com P = 4, só 7% das melhores 1% configurações da amostra são viáveis no pool podado (27% no adaptativo), então P maiores podem ajudar. Pela regra de D17, um P novo deve ser escolhido pela amostragem do notebook 01, não pelo resultado do QAOA.
- **Status**: adotada como critério de redução para 22 nós sem circularidade no cenário principal. É o primeiro pool sem circularidade que cabe em `MAX_QUBITS` e contém a solução de 13 sensores, e a cadeia 01–03 já rodou nele. O pool adaptativo continua sendo o padrão dos notebooks 01–03 (`FONTE_POOL = "adaptativo"`); qual dos dois vira o resultado principal do artigo fica para decidir.

---

## D30 — Preço P da Opção B no pool podado: calibração a priori (falhou) e varredura ampliada

- **Contexto**: os preços P ∈ {1, 2, 4} da Opção B foram escolhidos para o pool adaptativo. No pool podado (D29), a amostragem do notebook 01 indicava que P = 4 ainda era baixo: só 7% das melhores 1% configurações pela F2 eram viáveis (27% no adaptativo). P não é otimizado pelo QAOA (o QAOA otimiza só os ângulos γ, β): ele faz parte da definição de H = k + P·V̂/τ e é o tamanho da multa pela violação, então é escolhido por nós.
- **Tentativa 1 — calibração a priori (regra fixada antes de rodar)**: no notebook 01, grade de P ampliada para {0,25; 0,5; 1; 2; 4; 8; 16} e `P_CALIBRADO` = o **menor** P cujas melhores 1% configurações da amostra de teste (menor H_P pela F2) têm pelo menos `FRACAO_VIAVEL_MIN_P` = 50% de viáveis pela V verdadeira. Usa só a amostra aleatória e a QUBO (D17).
  - **Resultado no pool podado**: nenhum P atinge 50% (P = 4: 7%, k típico 14; P = 8: 23%, k 15; P = 16: 43%, k 16), então `P_CALIBRADO = None`. A regra **não** foi afrouxada depois de ver o resultado. A tabela também mostra o custo de P alto: o k típico das configurações preferidas sobe junto com a viabilidade.
- **Tentativa 2 — varredura com seleção pela violação verdadeira (adotada)**: rodar o QAOA com vários P e ficar com a configuração viável de **menos sensores** encontrada em qualquer execução. É válido porque o critério é a V verdadeira de cada shot (D19), que se calcula para qualquer configuração sem conhecer a resposta. O que D17 proíbe é escolher P porque ele chegou ao 13 já conhecido. Duas condições:
  1. **Mesmo orçamento**: a comparação com o acaso usa um sorteio uniforme com o **mesmo total** de shots de todas as execuções somadas.
  2. **Transparência**: no artigo, isto é "varredura de P", não "P calibrado a priori".
- **Decisão**: `PRECOS_EXTRA = [8, 16]` no notebook 03, além de {1, 2, 4}. Com `REAPROVEITAR = True`, o 03 reusa as amostras de (P, p) já gravadas em `qaoa_opcao_B.pkl` da mesma pasta e simula só os P novos; a tabela é recalculada a partir das amostras. O 03 ganhou a tabela `ORCAMENTO` (QAOA somado × sorteio uniforme de mesmo total, `rng` separado com semente `SEMENTE + 1`).
- **Resultado (pool podado, σ = 0,10 m; P = 8 e 16 em ≈ 9 min)**:

  | P | p | k mediano | shots viáveis (de 2000) | menor k viável |
  |---|---|---|---|---|
  | 1 | 1 / 2 | 11 / 10 | 20 / 2 | 13 / 14 |
  | 2 | 1 / 2 | 12 / 13 | 57 / 113 | 14 / 13 |
  | 4 | 1 / 2 | 13 / 14 | 129 / 301 | 13 / 13 |
  | 8 | 1 / 2 | 13 / 15 | 158 / **516** | **13** / 14 |
  | 16 | 1 / 2 | 16 / 15 | **623** / 455 | 14 / 14 |
  | uniforme | — | 11 | 23 | 13 |

  | orçamento igual (20 000 shots) | shots viáveis | menor k viável | shots viáveis com k = 13 |
  |---|---|---|---|
  | QAOA, 10 execuções somadas | 2374 | 13 | 10 |
  | sorteio uniforme | 288 | 13 | 2 |

- **Leitura**:
  - P alto aumenta muito a fração de shots viáveis (P = 16, p = 1: 623 de 2000, 27× o uniforme), mas o QAOA passa a preferir 14–16 sensores, e nenhuma execução com P = 16 encontrou 13.
  - As soluções com 13 sensores vêm de P entre 1 e 8. A nova é de P = 8, p = 1 (15, 50, 113, 127, 129, 131, 143, 184, 211, 215, 219, 255, 263), com o mesmo núcleo de 6 nós de D29.
  - Com o mesmo orçamento total, o QAOA produz **8× mais** shots viáveis que o acaso e **5× mais** shots viáveis com o mínimo de 13 sensores (10 contra 2). Os dois chegam ao mesmo menor k (13).
  - Não existe um único P bom para tudo: P baixo explora poucos sensores (encontra 13, com poucos viáveis); P alto garante viabilidade com sensores sobrando. A varredura cobre os dois lados.
- **Limitações**: a varredura multiplica o custo (10 execuções); a vantagem sobre o acaso em k = 13 é de poucos shots (10 contra 2), estatisticamente frágil; a regra a priori dos 50% foi definida antes e falhou, e não foi testada outra regra a priori. No pool adaptativo, P = 8 e 16 não foram rodados (`saidas/` continua com P ∈ {1, 2, 4}).
- **Status**: adotada para o pool podado. `P_CALIBRADO` continua sendo calculado no notebook 01 e entra na grade do 03 quando existir.

## D31 — Notebook único da pipeline oficial para a entrega (`pipeline_Net3`)

- **Contexto**: a cadeia 00 → 01 → 02/03 tem vários estudos, alternativas e interruptores (`CENARIO_SENSOR`, `FONTE_POOL`) e depende de `.pkl` intermediários num Google Drive. O avaliador vai rodar no Colab, onde vários notebooks separados e uma pasta no Drive atrapalham.
- **Decisão**: um notebook novo, `trabalho/notebooks/pipeline_Net3.py` / `.ipynb`, com **só a pipeline oficial**, do começo ao fim, sem ler nenhum `.pkl`. Os notebooks 00–03 ficam como estão, como registro dos estudos.
  1. **Dados** (D01–D10): leitura, episódios, mapa, referência sem ciclo diário, ΔP, A = ΔP/σ, detectabilidade (com a tabela de σ), matriz d com o cenário nulo e a violação V.
  2. **Algoritmo clássico** (D14, D19): guloso de cobertura + busca local, 13 sensores. Usado só para comparação.
  3. **Pool sem circularidade**: ranking individual (D25, R = 1,5, 32 nós) → insubstituibilidade (D27, R = 1,25, 29 nós) → poda por regressão (D29, 22 nós). A folga R é escolhida pela qualidade do diagnóstico, com o **tamanho** da solução clássica como referência. A decisão do grupo é que isso **não é circularidade**: a nota de cada nó é individual, e bons nós individuais não são necessariamente bons coletivamente, então a folga é o que permite alcançar os nós complementares. A regra nunca usa os nós da solução clássica. O Shapley de D27 não entra (não passou na exigência de 13 em todas as ordens) e a poda roda só na semente oficial (a estabilidade em 5 sementes está em D29).
  4. **QUBO com k livre** (D16, D18-B, D22): F2 com termos lineares ajustada numa amostra com k uniforme em 6–20, calibração V ≈ α·V̂ + β, validação numa amostra nova e a tabela do que cada P favorece.
  5. **QAOA da Opção B** (D23, D30): |+⟩^⊗22, mixer R_X, p ≤ 2, varredura P ∈ {1, 2, 4, 8, 16}, avaliação de cada shot pela V verdadeira, configurações viáveis e nós escolhidos, mapa da solução e comparação com o acaso de mesmo orçamento.
- **Para o Colab**: instala `qiskit>=2,<3` e `qiskit-aer` se faltarem; baixa `main_dataset.csv` e `Net3.inp` do repositório público no GitHub se não os achar localmente; grava figuras e `resultado_pipeline.pkl` em `saidas/pipeline/`. `MODO_RAPIDO = True` roda só P ∈ {2, 4, 8} (≈ 60% do tempo).
- **Ficaram de fora** (por pedido do grupo): Opção A, formulações F1/F3/F4, pool adaptativo (D20), campeões (D28), setorização, cenário σ = 0,04 m, auditoria exata e verificação QUBO = Ising. (A auditoria exata voltou depois, em D32, a pedido do grupo para o artigo.)
- **Diferença em relação ao notebook 01**: o pool é idêntico ao de D29, mas a QUBO não. No 01, as amostras de ajuste vêm do mesmo gerador aleatório que antes sorteou as amostras da Opção A; aqui o gerador começa direto na Opção B. As duas QUBOs são estatisticamente equivalentes (Spearman 0,92 na amostra de teste; fração viável no topo 1%: 7% em P = 4, 27% em P = 8 e 33% em P = 16, contra 7%, 23% e 43% no 01), mas os ângulos e as medições mudam. Cada execução (P, p) agora tem sorteio próprio (`default_rng([SEMENTE, 100·P, p])`), então o modo rápido reproduz exatamente as execuções correspondentes da varredura completa.
- **Resultado (σ = 0,10 m, QAOA em 22 min com 12 núcleos)**:

  | P | p | k mediano | shots viáveis (de 2000) | menor k viável |
  |---|---|---|---|---|
  | 1 | 1 / 2 | 10 / 9 | 3 / 2 | 14 / 14 |
  | 2 | 1 / 2 | 12 / 13 | 58 / 107 | 14 / **13** |
  | 4 | 1 / 2 | 13 / 14 | 110 / 336 | 14 / 14 |
  | 8 | 1 / 2 | 13 / 15 | 163 / 507 | 14 / 14 |
  | 16 | 1 / 2 | 16 / 15 | **663** / 455 | 14 / 14 |
  | uniforme | — | 11 | 33 | 13 |

  | orçamento igual (20 000 shots) | shots viáveis | menor k viável | viáveis com k = 13 | viáveis com k = 14 |
  |---|---|---|---|---|
  | QAOA, 10 execuções somadas | 2404 | 13 | 2 | 136 |
  | sorteio uniforme | 249 | 14 | 0 | 32 |

  As duas soluções de 13 sensores medidas (P = 2, p = 2, um shot cada) são (15, 113, 127, 129, 131, 143, 184, 211, 215, 225, 253, 255, 259) e (15, 113, 127, 129, 131, 143, 209, 213, 219, 225, 249, 253, 263). Ambas contêm o núcleo 15, 113, 127, 129, 131, 143 de D29/D30.
- **Leitura**: o QAOA chega ao mesmo número de sensores da solução clássica (13) e produz ≈ 10× mais configurações viáveis que o acaso com o mesmo orçamento; no mesmo k = 14, 136 contra 32. A vantagem em k = 13 é pequena e frágil: 2 shots, contra 10 com a QUBO do notebook 01, e o 13 apareceu em um só (P, p) aqui, contra cinco lá. A diferença vem só da amostra aleatória que ajusta a QUBO. Por isso o modo rápido inclui P = 2.
- **Limitações**: o resultado em k = 13 depende da amostra da regressão (acima); o modo rápido foi definido depois de ver que P = 1 e 16 não acharam 13 em nenhuma das duas rodadas registradas, então serve só para encurtar a execução, e a resposta oficial é a da varredura completa; o tempo no Colab gratuito (2 núcleos) não foi medido.
- **Status**: adotada como notebook de entrega.

## D32 — Auditoria exata e figuras do artigo dentro da pipeline oficial

- **Contexto**: os resultados do artigo passam a vir só da pipeline oficial (D31). O artigo precisa mostrar a solução clássica **exata** na rede, a solução do QAOA na rede (a melhor medida e a preferência entre as boas medições), uma tabela com o menor número de sensores de cada método e as tabelas intermediárias da construção do pool. D31 tinha deixado a auditoria exata de fora.
- **Decisão**:
  1. **Seção 7 da pipeline, "Auditoria: o mínimo exato"**: o problema de D20 é uma programação linear inteira (min Σx_i com Σ_i d_i,jk x_i ≥ τ por par), resolvida com `scipy.optimize.milp` (HiGHS) na rede inteira (88 candidatos) e dentro do pool de 22. Ela roda **depois** do QAOA e nada antes a usa (D17). Responde: o guloso achou o ótimo? o pool preservou o ótimo? o QAOA chegou nele?
  2. **Tabela-resumo (seção 8)**: método, candidatos, menor nº de sensores, tempo e quantas configurações atingiram esse mínimo (guloso, exato na rede, exato no pool, QAOA, sorteio uniforme de mesmo orçamento).
  3. **Figuras novas**: `09_solucao_exata.png` (solução da programação inteira) e `08_solucao_qaoa.png` com dois painéis: (a) a configuração viável de menos sensores medida (em empate, a mais medida) e (b) a frequência de cada nó do pool nos shots viáveis com k ≤ k_min + `FOLGA_K_FREQUENCIA` (= 1). O painel (b) não depende de uma única medição. Os mapas ganharam legenda e as figuras passam a ser gravadas com `DPI_FIGURAS` = 200.
  4. **Tabelas intermediárias do pool**: a pipeline mostra as duas notas do ranking individual (soma e campeão, top 10 de cada), os 32 do pool estático, a insubstituibilidade dos 29 do pool coletivo e a nota g da poda. O artigo traz essas tabelas escritas diretamente no `.tex`.
- **Por quê**: sem o mínimo exato, "13 sensores" é só um limite superior do guloso; com ele, a tabela do artigo diz se cada método chegou ao ótimo. A frequência por nó mostra a preferência do QAOA de forma mais robusta que uma configuração medida 1 vez.
- **Resultado (σ = 0,10 m)**: mínimo exato = 13 na rede inteira (≈ 1 s) e 13 dentro do pool; o guloso é ótimo nesta instância, o pool preserva o ótimo e o QAOA o alcança (2 de 20 000 shots). Uma solução exata: (15, 50, 109, 127, 129, 131, 139, 143, 184, 209, 219, 225, 241). Guloso, exato e QAOA compartilham 15, 127, 129, 131 e 184. Os nós mais frequentes nas boas medições do QAOA (113 em 100%; 129, 127, 131, 143, 15 em 86–96%) são o obrigatório e os de g mais negativo na poda (D29).
- **Status**: adotada.

## D33 — Termo de complementaridade pairwise no ranking estático: primeiro critério não-adaptativo viável em 22 qubits

- **Contexto**: D24/D25 mostraram que um ranking **por nó isolado** nunca chega perto de 22 — o menor pool viável, mesmo escolhido só pelo tamanho (R=1,0), precisa de 26 nós, e nenhum prefixo de 22 cobre os 325 pares. A leitura de D25 atribuiu isso a **complementaridade**: pares de sensores que juntos cobrem um par de vazamento que nenhum dos dois cobre sozinho, invisível a uma estatística por nó. Esta entrada testa se acrescentar essa informação ao ranking (ainda sem nenhuma etapa adaptativa/sequencial) resolve o problema.
- **Termo de complementaridade**: para um subconjunto de pares de cenários *P* e um par de candidatos (i, j), `C_ij = #{(ℓ,ℓ') ∈ P : d_i,ℓℓ' < τ ∧ d_j,ℓℓ' < τ ∧ d_i,ℓℓ' + d_j,ℓℓ' ≥ τ}` — quantos pares de *P* nenhum dos dois cobre sozinho, mas cobrem juntos. A complementaridade do nó *i* é `Σ_j C_ij`. É uma estatística de **pares** (O(n²) sobre os 88 candidatos), calculada uma única vez — não depende de nenhum conjunto já selecionado, então não reintroduz a etapa sequencial do guloso adaptativo (D13/D20).
- **Primeira tentativa (testada e descartada): *P* = todos os 325 pares.** Somar a complementaridade total (sobre os 87 outros candidatos) ao ranking de D25 não mudou a conclusão: nenhum R chegou perto de 22 (tamanho natural entre 28 e 84), e no R que recupera a qualidade de 13 sensores o pool ficou **maior** (69 nós, pior que os 32 de D25) — o sinal de complementaridade ficou diluído pelos ~95% de pares "fáceis" que já têm algum separador sozinho (seção 8/D09 do notebook 00).
- **Segunda tentativa (adotada): *P* = só os pares difíceis** — o mesmo quartil inferior de D_jk usado no termo "campeão" de D25. Resultado (código em `00_base_Net3.py`, seção 11.5, função `ranking_estatico_complementar`):
  - Pool (top-22 do ranking com complementaridade): `[15, 50, 127, 129, 131, 184, 185, 193, 211, 217, 219, 225, 229, 231, 237, 239, 243, 251, 253, 255, 259, 263]`.
  - **Viável truncado em 22? Sim** — `pares_faltando(d_total, pool) == 0`, cobre os 325 pares. É o primeiro critério **sem etapa adaptativa** que cabe no orçamento de 22 qubits.
  - Guloso + busca local dentro do pool: **14 sensores** (um a mais que o gabarito de 13 da rede inteira, D20).
  - Interseção com o pool adaptativo (D13/D20): 13/22 nós em comum.
- **Leitura**: restringir a complementaridade aos pares difíceis foi a mudança decisiva — complementaridade "em geral" (primeira tentativa) é ruído; complementaridade "onde a sensibilidade isolada já falha" é sinal. Isso **atenua, mas não elimina**, a conclusão de D24/D25 de que a circularidade fraca do pool adaptativo "não é evitável dentro de ~22 qubits": um critério pairwise, ainda estático (sem olhar o que já foi escolhido, sem compartilhar a família de algoritmo do guloso adaptativo), **consegue** caber em 22 qubits, pagando um custo pequeno de qualidade (14 em vez de 13). O preço é maior custo computacional (O(n²) em vez de O(n)) e mais um grau de liberdade de implementação (qual subconjunto de pares entra na complementaridade — aqui, o mesmo quartil já usado no termo "campeão", não um novo hiperparâmetro livre).
- **Plumbing**: `base_net3.pkl` passa a salvar também `pool_estatico_complementar`, `d_pool_estatico_complementar` e `diagnostico_pool_estatico_complementar`. O notebook 01 ganhou a opção `FONTE_POOL = "estatico_complementar"` (padrão continua `"adaptativo"`, comportamento inalterado); testado de ponta a ponta (QUBO F1–F4, Ising) sem erros com 22 qubits.
- **Status**: adotada como alternativa documentada, **não substitui o pool adaptativo por padrão** nesta entrega — trocar o pool mudaria todos os resultados de QAOA das seções 7–9 (D21–D23) e exigiria rerodar os notebooks 02/03. Fica como candidato natural para uma rodada futura de QAOA com um pool genuinamente mais livre de circularidade.

---

## Decisões ainda pendentes

- Critério do pool de candidatos para o objetivo "mínimo de sensores" (D17, D20, D24, D25, D33): campeões × cobertura redundante × pool estático maior (32+ qubits) × pool estático com complementaridade (22 qubits, D33, 14 sensores) — o pool adaptativo continua o único usado de fato pelo QAOA nesta entrega.
- Rerodar o QAOA (Opções A e B, notebooks 02/03) com `FONTE_POOL = "estatico_complementar"` (D33) e comparar amplificação/qualidade contra o pool adaptativo — pool genuinamente não-sequencial, mesmo orçamento de 22 qubits.
- Papel da setorização diante de D20 (ela custa sensores).
- Mixer (XY em cadeia × anel), profundidade p, otimizador e inicialização dos parâmetros — Opção A (D21) continua em revisão.
- Varrer P mais fino perto de 4 (e acima) na Opção B (D23), para ver se a amplificação continua subindo ou satura.
- Rodar o QAOA de fato no pool estático de D25 (32+ qubits) — exige mais memória/GPU do que os recursos usados até aqui, e reescrever o laço de otimização da Opção B para amostragem por shots (ver D25, limitação sobre `BITS`/`PESO`/`E` em O(2ᴺ)).
- Testar se incluir uma medida de redundância/correlação entre nós no ranking estático (D25) reduz o tamanho natural do pool sem perder a qualidade (hoje R < 1,5 encolhe o pool mas perde a solução de 13).
- Formatos além do "prefixo de uma lista fixa" para chegar a ~22 sem circularidade (D27, D28; **resolvido para σ = 0,10 m pela poda por regressão, D29**): a escolha por par (campeões, D28) chega a 24 nós com σ = 0,1, mas depende da regra de empate e falha com σ = 0,04. A cobertura local por par (adicionar o 2º, 3º… melhor nó de cada par até ele atingir τ, viável por construção) foi testada só em protótipo: 38 nós na rede inteira e 29 dentro do pool de 32, com 13 sensores, sem regra de empate explícita. Cortes por dominância não reduzem nada (nenhum nó dominado no pool de 32 nem na rede inteira).
- Varrer R mais fino entre 1,25 e 1,50 no critério estático (D25), para localizar com mais precisão onde a qualidade (recuperar 13) começa a se sustentar.
- Testar se um limiar diferente de `QUANTIL_PARES_DIFICEIS` (D33) reduz ainda mais o número de sensores necessários dentro do pool de 22 com complementaridade (hoje 14, não 13).
- Poda por regressão (D29) no cenário σ = 0,04 m (pool coletivo de 70 nós) e inclusão do pool podado na auditoria do notebook 00b.
- Pool principal do artigo: adaptativo (D20) ou podado (D29). No podado, decidir se vale aumentar os shots da Opção A com k = 13 (viáveis ≈ 0,1%). A calibração a priori de P falhou e foi substituída por varredura (D30).
- Recalibrar os preços P da Opção B no cenário "melhor" (D26): com 528 pares, P ∈ {1, 2, 4} leva o QAOA a k ≈ 12–13, abaixo do mínimo viável (16). Testar P maiores (8, 16), escolhidos pela amostragem clássica do notebook 01 e não pelo resultado do QAOA (D17).
