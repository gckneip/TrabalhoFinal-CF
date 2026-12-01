---
tags: [discipline/cf, type/trabalho-final, type/estudo]
---

# Seleção de nós relevantes no grafo

Notas de trabalho sobre como reduzir o conjunto de nós candidatos a sensor para um tamanho viável de simular (poucos qubits), sem perder a qualidade da solução. Objetivo: anotar a lógica que o grupo vai usar para identificar os "melhores" nós antes de rodar o otimizador quântico.

---

## 1. Como chegamos nos 22 nós atuais (trabalho do colega, rede Net3)

Contexto completo em `entrega_grupo_Net3/DECISOES.md` (D04, D13, D17, D20). Resumo da lógica:

### 1.1 Por que 22 (restrição, não escolha)

É um limite de memória da simulação, não algo que vem da análise dos dados: um vetor de estado de 2²² amplitudes complexas ocupa **67 MB**, valor que cabe com folga nos 12 GB de RAM do Colab (mesmo somando as cópias internas do Qiskit Aer durante a otimização). Esse teto de qubits simuláveis é o que define o tamanho do pool, não o contrário.

### 1.2 Ponto de partida: 92 → 88 nós (corte por física do sistema, não por otimização)

Antes de qualquer heurística combinatória, 4 nós já saem da lista de candidatos por análise direta dos dados de pressão: os nós junto às bombas (10, 60, 61, 601), onde a pressão salta quando a bomba liga/desliga (σ ≈ 13 m) — um sensor ali mediria a operação da bomba, não o vazamento. Esse corte é "gratuito": não depende de nenhuma solução candidata, só da física do nó.

Tentativas de cortes adicionais "exatos" (nós **surdos** — não separam nenhum par em mais de 1σ — e nós **dominados** — existe outro nó sempre igual ou melhor em todos os pares) quase não cortaram nada na rede inteira: só 1 nó dominado foi encontrado, e mesmo assim dentro de um subconjunto (setor B), não na rede toda. Com muitos vazamentos detectáveis, quase todo nó acaba sendo o melhor em algum par específico.

### 1.3 De 88 para 22: heurística de cobertura redundante (`pool_cobertura_redundante`)

Essa etapa **não é mais corte por propriedade dos dados** — é seleção por um algoritmo guloso, com cuidado para não "colar a resposta" no pool:

1. Roda o mesmo algoritmo guloso usado para montar a solução final de sensores, mas com uma meta **mais exigente**: em vez de pedir D_jk ≥ τ (limiar normal de distinção entre dois vazamentos), pede **D_jk ≥ 2τ** para cada par.
2. Para assim que a lista de nós acrescentados atinge 22.
3. Ponto importante: usa só a matriz de contribuição por par (d_i,jk) para decidir a *ordem* de entrada dos nós — não usa a solução final do guloso. Isso evita circularidade (o pool "já conter a resposta" por ter sido montado olhando o resultado da força bruta).

**Nós do pool (22):** 15, 50, 103, 111, 121, 125, 127, 129, 131, 139, 141, 184, 195, 209, 217, 219, 225, 231, 243, 253, 255, 257.

**Validação feita:**
- O problema continua viável dentro desses 22 nós (ainda dá para satisfazer todos os pares usando só candidatos desse conjunto).
- Rodando o guloso só dentro do pool, a solução encontrada tem **13 sensores** — o mesmo valor obtido com os 88 candidatos completos. O pool não perdeu qualidade.

**Alternativa testada e descartada:** pool de "campeões" (nós que mais aparecem entre os 3 melhores separadores de cada par individual). Também viável, mas a melhor solução dentro dele tem **17 sensores** — pior. Por isso a cobertura redundante (meta 2τ) foi o critério adotado.

### 1.4 Limitação explícita a herdar na nossa análise

O pool é construído com um critério de cobertura que ainda depende de rodar o guloso (ainda que com meta mais dura, não com a resposta final) — ou seja, não é uma poda 100% livre de qualquer busca. O corte "de graça", baseado só em propriedade física/estatística do dado, parou nos 88 nós (item 1.2). Vale ter isso em mente ao decidir o que vamos chamar de "análise de dados" vs. "heurística de seleção" no nosso próprio método.

---

## 2. Nossa lógica de escolha de nós (a construir)

> Espaço para anotar, à medida que o grupo decide, os critérios que vamos usar — podem ser os mesmos do colega, uma variação, ou algo novo adequado ao Grover Adaptive Search.

### 2.1 Perguntas a responder antes de definir o critério
- [x] Qual é o nosso limite de qubits (statevector local, `GroverOptimizer`, etc.)? **Decisão provisória: sem limite fixo por enquanto** ("por hora" — vamos deixar em aberto e tratar como parâmetro a revisitar quando soubermos o tamanho real da rede de teste e o custo prático do `GroverOptimizer`/simulação local).
- [x] Vamos usar as mesmas definições de sensibilidade/diagnosticabilidade do `Estudo.md` (S_{i,ℓ} = |H_i^ℓ − H_i^0|, distinção via diferença entre pares de cenários) ou adaptar? **Decisão: manter as mesmas definições do `Estudo.md`.**
- [x] O corte "de graça" (por física do sistema, tipo nós de bomba) existe na nossa rede de teste, ou é específico da Net3? **Decisão provisória: por enquanto, sem corte.** O corte de bombas do colega é um artefato físico específico da topologia da Net3 (bombas controladas por horário/nível de tanque); o benchmark de 4 nós do enunciado não tem bomba, só reservatório alimentando direto. Não vamos assumir esse tipo de corte até sabermos se a nossa rede de teste (ainda a definir — benchmark do PDF, grafo sintético maior, ou outra) tem elementos ativos equivalentes.
- [x] Vamos herdar o cuidado do colega com circularidade (D17)? **Decisão: sim, e de forma mais estrita** — critério restrito a sensibilidade + redundância (2.2), sem nenhum guloso/busca, nem a versão "cobertura redundante" do colega.

### 2.2 Critério adotado

- **Contexto**: precisávamos de um critério para rankear/selecionar nós que não incorresse na circularidade descrita em 2.6 (não usar pertencimento a soluções quase-ótimas, nem rodar nenhum guloso/busca sobre o objetivo real — nem a versão "mais segura" do colega, cobertura redundante, que ainda é um guloso).
- **Decisão**: usar **só análise de dados** — as tabelas de **sensibilidade** (matriz A, ou d_i,jk) e **redundância** (correlação entre as assinaturas de sensibilidade dos nós), nas definições já fixadas em `Estudo.md`. Nenhum algoritmo de busca/otimização sobre conjuntos de sensores entra nesta etapa.
- **Como calcular** (tudo "tipo 1": por nó ou por par, nunca por conjunto):
  1. **Pontuação de sensibilidade** do nó *i*: agregado da contribuição desse nó para distinguir pares, direto da matriz A — por exemplo, Σ sobre todos os pares (j,k) de d_i,jk = (A_ij − A_ik)². É uma soma simples sobre pares já conhecidos, não uma busca — nunca avalia um conjunto candidato de sensores.
  2. **Redundância entre nós**: correlação (ou 1 − |cos|, como o colega usou para a setorização) entre os vetores de sensibilidade de cada par de nós candidatos, ao longo de todos os cenários de vazamento. Dois nós são redundantes se a correlação ultrapassar um limiar (o colega testou > 0,98 em uma tentativa descartada — ver D13).
  3. **Ranking final**: ordenar os nós pela pontuação de sensibilidade (1); ao percorrer a lista do melhor para o pior, descartar/rebaixar um nó se ele for redundante (2) com algum nó de pontuação maior já mantido. O resultado é uma lista ordenada de nós "bons e não redundantes entre si" — sem nunca ter avaliado D_jk(S) para nenhum conjunto S.
- **Por quê**: sensibilidade mede "o nó enxerga vazamentos", redundância mede "o nó não está duplicando informação de outro nó melhor". Juntas aproximam a lógica de "cobrir muitos pares, sem desperdiçar sensores em nós parecidos" — sem precisar resolver nenhum subproblema combinatório.
- **Limitação conhecida (ser honesto no relatório)**: o próprio colega testou algo parecido (D13, "alternativa testada e descartada" — redundância por correlação > 0,98) e mediu perda de qualidade: na Net3, reduziu de 75 para 21 candidatos mas, em k = 3, o ótimo caiu para 60% do valor sem o corte. Ou seja, um critério puramente de dados **não tem garantia** de preservar o ótimo verdadeiro — é o preço de evitar circularidade. Isso só pode ser **medido depois**, nunca usado para construir o critério: uma auditoria a posteriori por força bruta/busca local (D17, D19) é permitida justamente porque não alimenta a seleção, só avalia o que ela perdeu.
- **Status**: adotada.

### 2.4 Impacto da decisão D22 (algoritmo geral em k) na seleção de nós

`DECISOES.md` D22 fixou que a QUBO final deve valer para **qualquer k**, não uma família de QUBOs por k fixo (Opção B: custo por sensor, sem Dicke/mixer XY). Isso muda a seleção de nós em três pontos:

1. **A heurística de pool do colega (seção 1.3) já era, por sorte, k-agnóstica no critério** — ela ordena nós por contribuição ao par (d_i,jk) contra um limiar fixo (2τ), que é propriedade do ruído do sensor/detecção, não do número de sensores. Isso significa que, se algum dia precisarmos de um corte por limite de qubits, essa lógica continua aproveitável mesmo com D22 — **mas a validação dela não pode mais ser "o pool preserva a solução de um k só"** (como o colega fez, checando só k=13). Com k livre, validar um pool/corte exige checar que ele preserva a qualidade em **vários pontos da fronteira de Pareto** (alguns valores de P/k baixos, médios, altos), não um único k.
2. **Novo sinal de importância por nó, antes inexistente**: D16/D22 mostraram que com k fixo os termos lineares (a_i) da regressão ficam degenerados (absorvidos pelos termos de par); com k livre eles se tornam identificáveis e passam a representar a contribuição marginal real de cada sensor **sozinho**, independente de quem mais está ligado. Isso dá uma métrica adicional (e mais barata) de "importância do nó" que pode servir de critério de seleção/corte — algo que o colega não tinha disponível na Opção A.
3. **Amostragem para qualquer critério data-driven de seleção de nós** (se formos além da heurística gulosa de cobertura) precisa, como já vale para a regressão da QUBO (D22, item 1), cobrir configurações com **número total de sensores variável** — nunca amostrar só dentro de um k fixo, senão a análise de importância de nó herda o mesmo viés que os termos lineares tinham na Opção A.

### 2.5 Redes de teste: `net2_9nodos` (inicial) e `main_dataset` (foco)

Resolve a pendência "qual rede de teste" (2.1/2.3): adotamos **duas redes**, com papéis diferentes —

- **`entrega_grupo_Net3/trabalho/datasets/net2_9nodos.csv`** (9 nós, 8 641 horas): teste inicial/rápido, para validar o pipeline de ponta a ponta antes de rodar na rede grande.
- **`entrega_grupo_Net3/trabalho/datasets/main_dataset.csv`** (92 nós, 794 972 linhas): **foco principal** do trabalho — é a rede Net3 que todo o resto deste documento e do `DECISOES.md`/`RELATORIO_GRUPO_Net3.md` descreve.

**Nota sobre nomenclatura (histórico):** esses dois arquivos chegaram com nomes trocados em relação ao combinado — o CSV de 9 nós estava salvo como `main_dataset.csv` e o de 92 nós como `dataset_vazamentos_12meses_Net3.csv`. Renomeamos para alinhar com a convenção acordada (confirmado nesta sessão): o de 92 nós é `main_dataset.csv`, o de 9 é `net2_9nodos.csv`. O caminho do CSV no `00_base_Net3.py`/`.ipynb` foi corrigido de acordo (`datasets/main_dataset.csv`), e as referências em `DECISOES.md`/`RELATORIO_GRUPO_Net3.md` foram atualizadas.

**Identidade da rede de 9 nós**: os IDs (10, 11, 12, 13, 21, 22, 23, 31, 32) coincidem com os da rede **Net1** oficial do EPANET (o mesmo "exemplo" citado em `PLANO_Net3.md`/`RELATORIO_GRUPO_Net3.md` §1), que tem um reservatório, um tanque e **uma bomba** (ligando o reservatório ao nó 10).

**Checagem rápida de corte físico nesse dataset**: calculamos média/desvio da pressão por nó em `net2_9nodos.csv`. O nó 10 (provável nó de recalque da bomba) tem σ ≈ 5,16 m, dentro da mesma faixa dos demais nós (σ ≈ 2,7–5,2 m) — nada parecido com o σ ≈ 13 m que isolava os nós de bomba na Net3 (D04). **Conclusão provisória**: não há evidência forte, nesse dataset, para excluir o nó 10 a priori — coerente com a decisão "sem corte por enquanto" (2.1). Vale reconferir se/quando tivermos o `.inp` dessa rede (não está no pacote; só temos o `Net3.inp`).

### 2.6 Circularidade, especificamente na seleção de nós

Distinção central: existem dois tipos de informação para decidir se um nó é "importante".

1. **Informação de nó/par (segura)**: estatísticas calculadas direto da matriz de sensibilidade, tipo "quanto o nó *i* separa o par *(j,k)*" (d_i,jk) ou "o nó *i* está entre os 3 melhores separadores individuais de algum par". Custa O(nós × pares), nunca exige resolver o problema de otimização combinatória — nenhuma informação sobre *qual conjunto* de sensores é bom entra aqui.
2. **Informação de conjunto/solução (circular)**: "o nó *i* aparece na melhor configuração de k sensores encontrada" ou "aparece nos ótimos locais de uma busca". Essa informação **só existe depois de já ter resolvido (ou quase resolvido) o problema real** — "qual é a melhor configuração" é exatamente a pergunta que o otimizador quântico deveria responder.

**Onde isso mordeu o colega**: a 1ª versão do pool (D13) foi montada rodando força bruta/busca local no problema real e extraindo quais nós apareciam nas melhores soluções — puro tipo 2. Rodar QAOA depois, dentro desse pool, e "achar" uma boa solução não provava nada: a informação de que esses nós eram bons já tinha sido extraída da própria solução.

**Correção (D17)**: critérios "campeões", "medoides", "soma Σd", "campeões dos pares difíceis" — todos tipo 1, calculados par a par/nó a nó, nunca olhando para conjuntos.

**Caso intermediário (a versão realmente adotada, "cobertura redundante")**: roda um guloso com meta mais dura (2τ em vez de τ) para montar o pool. Não é puramente tipo 1 (é incremental, não uma estatística direta), mas também não reusa a solução real do problema (τ, k conhecido) — usa um alvo artificialmente mais difícil, auto-contido. Ainda assim, registrado em 1.4 como uma zona cinzenta: "não é uma poda 100% livre de qualquer busca".

**Implicação para o nosso critério**: qualquer critério de seleção de nós que decidirmos adotar precisa justificar explicitamente se usa só informação tipo 1 (par a par, direto da matriz de sensibilidade) ou se depende de rodar algum algoritmo de busca sobre o problema real — e, se depender, se esse algoritmo usa um alvo/parametrização diferente da resposta final (como a cobertura redundante), não a resposta em si.

### 2.3 Decisões em aberto

*(lista viva — igual ao padrão usado em `Estudo.md` e `DECISOES.md` do colega)*

- [x] ~~Qual rede de teste vai validar o método~~ — resolvido em 2.5: `net2_9nodos` (inicial) e `main_dataset` (foco, 92 nós).
- [x] ~~Circularidade (D17/2.6): qual critério concreto usar~~ — resolvido em 2.2: só sensibilidade + redundância, sem busca/guloso.
- [ ] **Limiar de redundância**: que valor de correlação (ou 1 − |cos|) conta como "nó redundante"? O colega usou > 0,98 numa tentativa descartada (D13); precisamos testar esse e outros valores nas nossas redes de teste e documentar o trade-off (nº de candidatos restantes × perda de qualidade medida só por auditoria a posteriori, 2.2).
- [ ] Quantificar, via auditoria a posteriori (força bruta/busca local, nunca usada para construir), quanto o critério de sensibilidade+redundância perde de qualidade nas nossas redes de teste (`net2_9nodos`, `main_dataset`) — repetir a checagem que o colega fez no D13 para a Net3.
- [ ] Confirmar topologia/`.inp` de `net2_9nodos` para validar em definitivo se o nó 10 precisa de corte físico (2.5).
