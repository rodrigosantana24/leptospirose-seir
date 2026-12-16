# Efeitos das enchentes na leptospirose: modelo SEIR com reservatório ambiental

## Descrição do projeto

A leptospirose é uma zoonose associada ao contato com água ou solo contaminados pela urina de animais infectados. Chuvas intensas e enchentes podem espalhar essa contaminação e aumentar a exposição humana. Este projeto investiga, por simulação, uma pergunta epidemiológica: **como a intensidade e a duração de um pulso de contaminação ambiental após uma enchente podem alterar a dinâmica de casos de leptospirose?**

O programa implementa um modelo compartimental determinístico **SEIR** para a população humana — **Suscetível (S), Exposto (E), Infectado (I) e Recuperado (R)** — acoplado a uma variável contínua que representa o nível relativo de contaminação no ambiente. Em vez de modelar transmissão entre pessoas, a força de infecção depende da exposição ao ambiente contaminado. O reservatório recebe uma fonte de contaminação de fundo e um pulso configurável que representa a enchente; a contaminação decai ao longo do tempo.

Esse modelo é relevante como exercício de epidemiologia computacional porque representa um mecanismo zoonótico e ambiental, distinto dos modelos hospedeiro–vetor e das doenças abordadas nos temas de referência da atividade. Permite experimentar cenários e observar como exposição, incubação e recuperação se refletem nas classes humanas. **Não é uma previsão de casos, diagnóstico clínico ou ferramenta de decisão em saúde pública.** Os parâmetros são didáticos, não calibrados com dados de uma cidade.

## Modelo matemático

Sejam `N = S + E + I + R` a população humana e `C` um índice não negativo de contaminação ambiental. A força de infecção humana usa uma resposta saturante:

```text
λ(t) = β C / (K + C)
q(t) = q₀ + qf, se t₀ ≤ t < t₀ + D
       q₀,      caso contrário

dS/dt = -λ(t) S
dE/dt =  λ(t) S - σ E
dI/dt =  σ E - γ I
dR/dt =  γ I
dC/dt =  q(t) - δ C
```

`β` é a taxa máxima de exposição; `K` controla a saturação; `σ` é a taxa de progressão após incubação; `γ` é a taxa de recuperação; `q₀` representa a fonte ambiental de fundo; `qf`, `t₀` e `D` representam, respectivamente, a intensidade, o início e a duração do pulso associado à enchente; e `δ` é a taxa de remoção/decaimento da contaminação. A população humana é constante. O sistema é integrado pelo método de Runge–Kutta de quarta ordem (RK4).

## Como executar

Requer Python 3.9 ou superior e não usa dependências externas.

```bash
python leptospirose_seir.py
```

O programa grava `resultados_leptospirose.csv` com o dia, os quatro compartimentos humanos e a contaminação ambiental. Os parâmetros principais do pulso podem ser alterados pela linha de comando:

```bash
python leptospirose_seir.py --dias 180 --passo 0.25 --inicio-enchente 20 --duracao-enchente 30 --intensidade-enchente 0.15 --saida cenario.csv
```

Para executar os testes automatizados:

```bash
python -m unittest discover -s tests -v
```

## Arquivos e links

- [Código-fonte do modelo](https://github.com/rodrigosantana24/epidemio/blob/main/leptospirose_seir.py)
- [Testes automatizados](https://github.com/rodrigosantana24/epidemio/tree/main/tests)
- [Prompt de IA utilizado](https://github.com/rodrigosantana24/epidemio/blob/main/PROMPT.md)
- [Repositório do projeto](https://github.com/rodrigosantana24/epidemio)

## Fundamentação

- Albuquerque, J. **Fundamentals of Computational Epidemiology**. Material didático, 2016. [Página da disciplina](https://jonesalbuquerque.blogspot.com/2016/03/ComputationalEpidemiology.html).
- Centers for Disease Control and Prevention (CDC). **About Leptospirosis**. Transmissão por urina de animais infectados e exposição a água ou solo contaminados. [CDC](https://www.cdc.gov/leptospirosis/about/index.html).
- Centers for Disease Control and Prevention (CDC). **Preventing Leptospirosis after Hurricanes or Flooding**. Risco de contato com água contaminada após enchentes. [CDC](https://www.cdc.gov/leptospirosis/prevention/index.html).

As fontes fundamentam a relevância epidemiológica do tema. O sistema de equações, a implementação e o texto são próprios deste projeto; não foi copiado código dos repositórios citados na atividade.

## Limitações

`C` é um índice relativo, não uma concentração medida de bactérias. A fonte ambiental é externa ao modelo e representa de forma agregada a contaminação por animais; não há população animal explícita, variação espacial, dados de chuva, comportamento humano, sazonalidade, intervenções ou calibração. A enchente é representada como um pulso retangular simplificado. Assim, os resultados servem para explorar o comportamento do modelo, não para estimar casos reais.
