---
tags: [discipline/cf, type/trabalho-final, type/estudo]
---

# Estudo — Trabalho Final CF (Detecção de Vazamentos, ODS 6.4)

Notas de estudo do grupo, construídas em conversa com o Claude. Objetivo: entender cada parte do problema e justificar cada escolha de modelagem antes de implementar.

---

## 0. O que é a "Pressão Nominal" de cada nó?

A **pressão nominal** $H_i^0$ do nó $i$ é a pressão (head hidráulico) que esse ponto da rede teria em **operação normal, sem vazamento** — a condição saudável/baseline do sistema.

### De onde ela vem
Não é um valor arbitrário nem medido "ao vivo" neste trabalho: ela é o resultado de **simular a rede no estado estacionário, sem vazamentos**, resolvendo as equações hidráulicas do sistema (conservação de massa em cada nó + perda de carga ao longo dos tubos, alimentada pela carga do tanque). O enunciado cita exatamente esse tipo de simulação na referência [5] (Todini et al., "Pressure Flow–Based Algorithms for Pressure-Driven Analysis of Water Distribution Networks").

Ou seja: antes de simular qualquer vazamento, primeiro se roda a rede "saudável" uma vez, e os $H_i^0$ resultantes (Tabela 1) viram a **referência/baseline** contra a qual tudo depois é comparado.

### Por que os valores diferem entre nós
Olhando a Figura 1 (tanque → Node1 → Node2/Node3 → Node4): a pressão cai conforme a água se afasta do tanque e atravessa tubos (perda de carga por atrito). Por isso:
- **Node1** (mais próximo do tanque) tem a maior pressão nominal: 2.230.
- **Node2, Node3, Node4** (mais distantes / a jusante) têm pressões nominais bem menores e parecidas entre si (~0.96–1.06), porque estão numa posição topológica mais parecida na rede.

### Por que ela é importante pro nosso problema
$H_i^0$ não entra na otimização diretamente — ela é a **referência para calcular o resíduo** quando um vazamento acontece:
$$S_{i,\ell} = |H_i^\ell - H_i^0|$$
Esse resíduo $S_{i,\ell}$ (quanto a pressão no nó $i$ se afastou do normal, durante o vazamento $\ell$) é o dado bruto que toda a modelagem de diagnosticabilidade e redundância vai usar. Sem a nominal, não dá pra saber se uma leitura de pressão indica vazamento ou é só o comportamento normal daquele nó.

### Implicação para a generalização do nosso algoritmo
Como nosso código precisa funcionar em qualquer rede (não só a do PDF), ele vai **receber a pressão nominal como dado de entrada** (não vamos simular hidraulicamente do zero — não temos um simulador hidráulico tipo EPANET no projeto). Isso significa que qualquer rede de teste que a gente gerar sinteticamente depois precisa vir com (a) pressões nominais e (b) pressões sob vazamento já simuladas/geradas, nos mesmos moldes da Tabela 1 e 2.

---

## 1. Sensibilidade vs. Diagnosticabilidade vs. Redundância

Distinção central do problema, fácil de confundir: **sensibilidade ≠ diagnosticabilidade**.

### Dados (médias das 3 repetições de cada cenário, Tabela 2)

| Cenário | Node1 | Node2 | Node3 | Node4 |
|---|---|---|---|---|
| Nominal | 2.2301 | 1.0604 | 0.9633 | 1.0415 |
| Leak 1 | 1.8336 | 0.6640 | 0.5669 | 0.6451 |
| Leak 2 | **1.6396** | 0.4293 | 0.3467 | 0.4179 |
| Leak 3 | **1.6396** | 0.4457 | 0.3292 | 0.4230 |
| Leak 4 | **1.6396** | 0.4376 | 0.3433 | 0.4136 |
| Leak 5 | **1.6396** | 0.4093 | 0.3239 | 0.3891 |
| Leak 6 | **1.6396** | 0.4230 | 0.3022 | 0.3965 |

**Observação chave:** Node1 tem o maior desvio em relação ao nominal (2.23 → ~1.64–1.83) — pareceria o "melhor sensor" se o critério fosse só magnitude de resposta. Mas para os vazamentos 2 a 6, Node1 dá **exatamente o mesmo valor (1.6396)**. Fisicamente: Node1 está mais perto do tanque, então "satura" — qualquer vazamento a jusante dele parece igual visto dali.

Conclusão: **Node1 sozinho detecta bem "existe vazamento?" mas é cego para "qual vazamento, entre 2 e 6?"**. Quem carrega essa informação fina são Node2, Node3, Node4 (seus valores variam mais entre os cenários 2–6).

Isso justifica por que o problema não pode ser resolvido só maximizando sensibilidade — precisa de um critério de **capacidade de distinguir pares de cenários** (diagnosticabilidade/isolabilidade, conceito de FDI — Fault Detection and Isolation, de onde vem o paper [4]).

### Definições formais a usar

1. **Sensibilidade** do nó $i$ ao vazamento $\ell$: $S_{i,\ell} = |H_i^\ell - H_i^0|$. Dá o sinal "tem vazamento".

2. **Diagnosticabilidade/isolabilidade** entre um par de vazamentos $(\ell, \ell')$, via o nó $i$: distinguíveis nesse nó se $|H_i^\ell - H_i^{\ell'}| > \epsilon$ (limiar que separa sinal de ruído — pode ser estimado pelo desvio entre as 3 repetições de cada cenário, que é o ruído de medição disponível nos dados). Um conjunto de sensores $x$ diagnostica o par $(\ell,\ell')$ se **pelo menos um** sensor selecionado o distingue (condição de OR lógico — importa pra forma do termo no QUBO, não é soma simples).

3. **Redundância** entre dois nós candidatos $i,j$: o quanto os vetores de resíduo deles (ao longo de todos os $\ell$) são parecidos — ex. correlação de Pearson entre as colunas $i$ e $j$ da matriz de sensibilidade.

### Decisões em aberto (documentar quando decididas)
- [ ] $\epsilon$ fixo para todos os sensores, ou $\epsilon_i$ por nó (baseado no ruído específico — dispersão entre Test 1/2/3 daquele nó)?
- [ ] Como linearizar a condição de OR (pelo menos um sensor distingue o par) em termo quadrático do QUBO — variável auxiliar? penalidade por pares não cobertos?

---

## 1.5 O que é QUBO, exatamente?

**Q**uadratic **U**nconstrained **B**inary **O**ptimization — o formato "padrão universal" ao qual se traduz um problema combinatório antes de entregar pra um otimizador quântico (annealer, QAOA, Grover Adaptive Search).

### Decompondo o nome
- **Binary**: cada variável é $x_i \in \{0,1\}$ (sensor no nó $i$ ou não).
- **Quadratic**: a função objetivo só tem termos de grau ≤ 2 (lineares $x_i$ e produtos de pares $x_i x_j$, nunca grau 3+). É por isso que tivemos que achatar o OR de diagnosticabilidade numa soma linear na Parte 2 — pra caber nessa restrição de grau.
- **Unconstrained**: não significa "sem restrições de verdade" — significa que **toda restrição vira penalidade dentro da mesma função objetivo**, em vez de um `subject to` separado. Exemplo: forçar exatamente $k$ sensores (restrição dura) via $\lambda(\sum_i x_i - k)^2$, que vale 0 só quando a soma é $k$ e cresce em qualquer outro caso. Expandindo (com $x_i^2=x_i$), isso vira mais termos lineares/de pares — cabe de volta no mesmo $Q$, com $\lambda$ grande o bastante pra violar a restrição sempre custar mais caro.
- **Optimization**: achar $x$ que minimiza $H(x)=x^TQx$ (maximizar = inverter sinal).

### Por que importa pra parte quântica
Com $x_i = \frac{1+s_i}{2}$ (spin $s_i\in\{-1,+1\}$), um QUBO vira exatamente um **Hamiltoniano de Ising** — a mesma energia que annealers quânticos minimizam fisicamente, e que QAOA/Grover Adaptive Search codificam como Hamiltoniano de custo/oráculo. Por isso QUBO é a "língua franca": qualquer problema combinatório espremido nesse formato ganha acesso a todo ferramental quântico de otimização.

### Por que é difícil (conecta com a motivação do PDF)
QUBO geral é **NP-difícil** (generaliza Max-Cut). É exatamente a reclamação da seção 2 do enunciado — $2^n$ subconjuntos possíveis de sensores. Formular como QUBO não torna o problema fácil; torna ele **elegível** pros métodos quânticos que a disciplina explora.

### Conectando com o que já construímos
Nosso $H(x)$ da Parte 2 já é um QUBO, e já é "unconstrained" de verdade — não declaramos nenhuma restrição dura (tipo "exatamente $k$ sensores"). O termo $\gamma \sum_i x_i$ empurra suavemente pra menos sensores, sem forçar um número exato. Se decidirmos impor um orçamento rígido de sensores depois, é aí que entraria a penalidade quadrática do exemplo acima.

---

## 2. Construindo o QUBO de verdade

### Forma geral
QUBO = **Q**uadratic **U**nconstrained **B**inary **O**ptimization: minimizar
$$H(x) = \sum_i Q_{ii}\, x_i + \sum_{i<j} Q_{ij}\, x_i x_j, \qquad x_i \in \{0,1\}$$

Isso é exatamente $x^T Q x$ em forma matricial (convenção triangular superior). A identidade que torna tudo isso "quadrático" em vez de precisar de termos de grau maior é $x_i^2 = x_i$ para variável binária — por isso termos "lineares" (custo de um sensor sozinho) sempre acabam na **diagonal** de $Q$, e só interações entre pares de variáveis é que viram **fora da diagonal**.

Como o Grover Adaptive Search e o QAOA **minimizam**, cada termo que queremos *maximizar* (diagnosticabilidade) entra com sinal negativo, e cada termo que é penalidade (redundância, nº de sensores) entra com sinal positivo.

### Termo 1 — Custo (nº de sensores): trivial
$$\text{custo}(x) = \sum_i x_i$$
Puramente diagonal, incentiva usar poucos sensores.

### Termo 2 — Diagnosticabilidade: a parte não trivial
A definição "correta" é um **OR lógico**: um par de vazamentos $(\ell,\ell')$ está coberto se **pelo menos um** sensor escolhido o distingue. OR de duas variáveis binárias tem uma identidade exata e já quadrática:
$$\text{OR}(a,b) = a + b - ab$$
(confere: $a=b=1 \to 1+1-1=1$; $a=1,b=0\to 1$; $a=b=0\to0$ — bate com a tabela-verdade). Para mais de 2 sensores cobrindo o mesmo par, o OR geral vira grau $k$ (não quadrático), e exigiria variáveis auxiliares para linearizar — complexidade real que vocês vão decidir se vale a pena pagar.

**Simplificação que recomendo (e por quê):** em vez do OR exato, usar uma **soma linear por sensor**: para cada nó $i$, somar quantos pares de vazamento ele distingue sozinho,
$$d_i = \sum_{(\ell,\ell')} a_{i,\ell,\ell'}, \quad a_{i,\ell,\ell'} = \mathbb{1}\big[|H_i^\ell - H_i^{\ell'}| > \epsilon\big]$$
e usar $\text{diag}(x) = \sum_i d_i x_i$ — **linear, cai direto na diagonal**. A objeção óbvia é que isso "conta duas vezes" quando dois sensores cobrem o mesmo par — mas é exatamente esse excesso que o **termo de redundância** (abaixo) penaliza. Dado o prazo de 2 semanas, essa simplificação é defensável e deve ser **documentada como escolha consciente** no relatório (citando o trade-off).

**Números reais (benchmark do PDF, $\epsilon=0.02$, 15 pares de vazamento possíveis entre os 6 cenários):**

| Nó | $d_i$ (pares distinguidos) |
|---|---|
| Node1 | 5 |
| Node2 | 8 |
| Node3 | 10 |
| Node4 | 10 |

Resultado batendo com a intuição da Parte 1: **Node1, apesar de ter a maior sensibilidade bruta, é o que menos diagnostica** (só separa Leak1 dos demais; não distingue nada entre Leak2–Leak6).

### Termo 3 — Redundância: cuidado com a armadilha da correlação "crua"
Tentativa óbvia: correlação de Pearson entre os vetores de pressão de cada nó ao longo dos 6 cenários. **Fizemos essa conta com os dados reais e deu uma armadilha**: a correlação ficou **~0.99 entre TODOS os pares de nós** (Node1-Node2, Node2-Node3, Node3-Node4, etc.) — porque o Leak1 produz um valor muito maior que Leak2–6 em todo mundo, e essa diferença de escala domina o cálculo de correlação, mascarando as diferenças finas entre Leak2–Leak6 que são justamente o que importa.

**Correção:** computar redundância não sobre as pressões brutas, mas sobre o **mesmo vetor binário de distinguibilidade $a_{i,*}$** usado no termo de diagnosticabilidade (similaridade de Jaccard = |interseção| / |união| dos pares que cada nó distingue). Isso reaproveita o trabalho já feito e não é dominado por escala.

**Números reais (mesmos $a_{i,*}$ de cima):**

| Par | Jaccard |
|---|---|
| Node1–Node2 | 0.625 |
| Node1–Node3 | 0.5 |
| Node1–Node4 | 0.5 |
| Node2–Node3 | 0.5 |
| Node2–Node4 | **0.8** |
| Node3–Node4 | 0.667 |

Muito mais informativo que o ~0.99 uniforme da correlação crua: aqui dá pra ver que **Node2 e Node4 são o par mais redundante** (0.8) — escolher os dois juntos desperdiça sensor.

### Juntando tudo
$$H(x) = \underbrace{-\alpha \sum_i d_i x_i}_{\text{maximizar diagnóstico}} + \underbrace{\beta \sum_{i<j} J_{ij}\, x_i x_j}_{\text{penalizar redundância}} + \underbrace{\gamma \sum_i x_i}_{\text{penalizar \# sensores}}$$

Reagrupando por simetria de $x_i^2=x_i$, isso vira direto a matriz $Q$:
- Diagonal: $Q_{ii} = \gamma - \alpha d_i$
- Fora da diagonal: $Q_{ij} = \beta J_{ij}$ para $i<j$

Com os números do benchmark (simbolicamente em $\alpha,\beta,\gamma$):

$$Q = \begin{pmatrix} \gamma-5\alpha & 0.625\beta & 0.5\beta & 0.5\beta \\ & \gamma-8\alpha & 0.5\beta & 0.8\beta \\ & & \gamma-10\alpha & 0.667\beta \\ & & & \gamma-10\alpha \end{pmatrix}$$

### Decisões em aberto (documentar quando decididas)
- [ ] $\epsilon$ fixo para todos os sensores, ou $\epsilon_i$ por nó (baseado no ruído específico — dispersão entre Test 1/2/3 daquele nó)?
- [x] ~~Como linearizar a condição de OR~~ → decidido usar soma linear $d_i$ + penalidade de redundância via Jaccard, em vez de reconstruir o OR exato (trade-off documentado acima)
- [ ] Valores de $\alpha, \beta, \gamma$ — vão exigir testes empíricos (rodar a força bruta com várias combinações e ver se o resultado faz sentido: ex. não deveria escolher Node2 **e** Node4 juntos sem motivo forte)

---

## 3. Grover Adaptive Search (GAS)

Ponte direta com a apresentação de Grover que o grupo já fez — o "giro do vetor" (oráculo = reflexão em `|s'⟩`, difusão = segunda reflexão) continua idêntico; o que muda é que o alvo não é mais um item fixo `w`, e sim "qualquer estado melhor que o recorde atual".

### Ideia central: otimização como sequência de buscas
Loop externo clássico:
1. Limiar inicial $T$ (ex.: $H$ de um $x$ aleatório).
2. Grover procura qualquer $x$ com $H(x) < T$ (oráculo marca **todos** esses estados, não um só).
3. Se achou melhor: $T \leftarrow H(x)$, guarda $x$, repete com limiar mais apertado.
4. Sem melhora após algumas tentativas: para — retorna o melhor $x$ guardado.

O nome "adaptive" vem desse encolhimento progressivo de $T$ a cada rodada.

### O oráculo agora precisa *calcular* $H(x)$
Diferente do Grover clássico (oráculo é caixa-preta dada), aqui o circuito precisa:
- **Registro de valor** (qubits extras): acumula $H(x)=x^TQx$ via somadores quânticos — um por termo linear (diagonal) e um controlado por par de qubits por termo quadrático (fora da diagonal).
- **Comparador quântico**: verifica se o valor acumulado é $<T$; se sim, inverte a fase (= oráculo = mesma reflexão em `|s'⟩` de sempre).
- **Difusão**: idêntica à do Grover clássico, não muda.
- $H(x)$ pode ser negativo (termo de diagnosticabilidade tem sinal negativo) → registro de valor precisa de representação com sinal (complemento de dois); nº de qubits desse registro = parâmetro `num_value_qubits` do Qiskit.

### Não sabemos $M$ (quantos estados estão marcados) a cada rodada
No Grover clássico, $k \approx \frac{\pi}{4}\sqrt{N/M}$ exige saber $M$. Aqui $M$ varia a cada rodada e é desconhecido. Solução (Boyer–Brassard–Høyer–Tapp 1998): sortear o nº de iterações dentro de um intervalo que **dobra a cada tentativa sem sucesso** (1→2→4→8...) — ainda dá vantagem quadrática, mas em expectativa/probabilística, não exata.

### Síntese
GAS = loop externo clássico (ajusta $T$) + Grover com iterações aleatórias/crescentes (BBHT, por $M$ desconhecido) sobre oráculo que computa $H(x)$ on-the-fly. Referência exata implementada pelo Qiskit: Gilliam et al., *"Grover Adaptive Search for Constrained Polynomial Binary Optimization"* (2021) — citar no relatório.

### Escala no benchmark (4 nós)
$N=2^4=16$ configurações — trivial de enumerar por força bruta, ótimo para validar que o GAS converge pro mesmo ótimo exato.

### Uso prático (Qiskit)
```python
from qiskit_optimization.algorithms import GroverOptimizer
optimizer = GroverOptimizer(num_value_qubits=..., num_iterations=..., sampler=...)
result = optimizer.solve(qp)  # qp = QuadraticProgram da Parte 2
```
`num_value_qubits` precisa cobrir a faixa de $H(x)$; `num_iterations` limita o crescimento da busca exponencial por rodada.

### Custo de qubits (relevante pra Parte 5)
Além dos $n$ qubits de variável, o circuito usa qubits extras pro registro de valor e ancillas dos somadores/comparador — cresce rápido com $n$ e com a precisão do registro. É o principal limite prático de quantos nós dá pra simular localmente.

---

## Próximos tópicos a estudar
- [ ] Parte 4 — QAOA (Hamiltoniano de custo/misturador)
- [ ] Parte 5 — Generalização para redes arbitrárias
