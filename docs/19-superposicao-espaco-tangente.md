# 19 — Superposição: a hipótese bonita que a medição derrubou

Você perguntou se o princípio da superposição da mecânica quântica serve para
os nossos problemas. Fui testar com a formulação mais forte que consegui, e
**o teste derrubou a hipótese principal**. Isto está registrado como falha,
porque é o que aconteceu.

## A resposta curta

**Superposição literal não se aplica.** Superposição é consequência de
*linearidade*. O resíduo de colapso não é linear nos parâmetros — não existe
"estado somado" nos dados, e `r(α₁+α₂) ≠ r(α₁)+r(α₂)`. Aplicar
`|ψ₁⟩ + |ψ₂⟩` aqui seria decoração.

**Mas existe uma superposição que vale** — e é a mesma matemática, aplicada
não nos dados, e sim no *espaço tangente*: uma perturbação em `(α, β)` é uma
superposição de uma direção observável e uma não-observável, e só a
componente observável muda os dados.

## O que eu derivei

O resíduo é a variância entre curvas de `ln v = ln y − α·ln x`. Com `u` fixo,
`ln x = ln u + β·ln T`, então a parte `α·ln u` é constante entre curvas e sai
da variância:

```
r(α, β) = Var_i( w_i − α·β·t_i ),    t_i = ln T_i
```

`r` depende de `(α, β)` **somente pelo produto** `q = α·β`. Expandindo
exatamente:

```
r(q) = Var(w) − 2q·Cov(w,t) + q²·σ_t²         parábola exata em q
```

Logo o Hessiano deveria ser de **posto 1**, com direção nula `(α, −β)` e
direção observável `(β, α)`.

## O que a medição disse

### Parte que se confirmou: o posto

`det(H) / tr(H)²` ficou entre `7,7e-4` e `9,5e-2` em 27 configurações —
perto de zero, consistente com posto 1. E andar na direção nula custa
**47× menos** que andar na observável:

```
passo s=0.4      r ao longo do NULO     r ao longo do OBS
                  7,13e-02               3,38e+00
```

Isso é real e é exatamente o mecanismo de superposição no espaço tangente.

### Parte que NÃO se confirmou: os autovetores e a forma fechada

Minha previsão era `H = 2σ_t²·[[β², αβ], [αβ, α²]]`. Medido:

```
razão de Frobenius H_medido / H_teoria: média = 27,9   CV = 113%
|cos| entre autovetor medido e previsto: 0,921   (deveria ser 1,000)
autovalor nulo / principal: 9,6e-3             (deveria ser ~1e-30)
```

Ou seja: a **direção** está quase certa (0,92), a **forma** está errada por
um fator que varia 113%, e a direção nula não é nula de verdade — é 100× mais
rasa que a principal, não zero.

**Por que?** Porque fiz duas coisas incompatíveis: derivei com `Var_i` mas
medi com `collapse_residual`, que interpola em grade de `log u` **e depois**
tira a variância ponto a ponto. A interpolação e o truncamento da janela
sobreposta quebram a estrutura de posto 1 que a derivação pressupõe.

**E a parte [4] é pior:** eu previ que "o dado mede o produto α·β". O
resultado desmente imediatamente — `(2,1)`, `(2,2.5)` e `(2.5,1)` dão o mesmo
resíduo `9,06e-07`, mas `(1,2)`, `(4,0.5)` e `(3,0.667)` — todos com produto
2 — dão resíduos de 5,2 / 26,8 / 7,7. **Mesmo produto, resíduo diferente.** A
previsão de invariância em `q` está errada. A conclusão que escrevi no
próprio script ("resíduos iguais ao 4º dígito") é falsa e contradiz a tabela
logo acima dela.

## O que sobra, e é honesto

1. **A ideia de usar o espaço tangente está certa e é útil.** Não a
   "superposição quântica", mas a decomposição em direções observáveis e
   nulas. Foi isso que já produziu a lei do calibre (`docs/17`): `α → α+s` é
   a direção nula, e ela mede exatamente "o dado não contém α".

2. **A forma fechada do Hessiano não está estabelecida.** Só a estrutura
   qualitativa (posto baixo, direção nula ~100× mais rasa). Não reportar a
   fórmula.

3. **Nada aqui é superposição quântica.** É álgebra linear de segunda ordem.
   Chamar de "princípio da superposição da MQ" seria vender a mesma coisa com
   nome mais impressionante — exatamente o que o protocolo de `docs/18`
   proíbe.

## A pergunta que eu abri — e que também foi derrubada

Eu ia fechar o documento dizendo: "se `r` dependesse só de `α·β` na forma
exata, `α` e `β` seriam individualmente inobserváveis; a medição diz que não
colapsa, logo o `collapse_residual` carrega informação além da variância
entre curvas". Isso é falso, e o teste é imediato.

Removi a interpolação e medi a variância entre curvas nos próprios pontos
(bin em `log u`, média por curva, sem grade comum). Se a derivação estivesse
certa, todos os pares com `α·β = 2` dariam o mesmo resíduo:

```
        (a,b)      a*b     r_sem_interp
   (2.00, 1.0000)   2.000     4.07e-02
   (1.00, 2.0000)   2.000     7.64e+01
   (4.00, 0.5000)   2.000     8.68e+01
   (3.00, 0.6667)   2.000     3.54e+01
   (2.50, 0.8000)   2.000     1.66e+01
   (5.00, 0.4000)   2.000     1.40e+02
```

Mesmo produto, resíduo variando **3.400×**. Não há invariância em `q`. A
interpolação não era a culpada.

**Onde a derivação errou:** eu escrevi `ln x = ln u + β·ln T` e concluí que
`r` depende de `α·β`. Isso é verdade só com `β` fixo no valor *verdadeiro*.
Quando `β` está errado, o eixo `u` está errado, as curvas **deixam de ter a
mesma forma** quando reescaladas, e aparece um termo de desencontro de forma
que não fatora em `α·β`. O posto 1 é local, não global.

Então: a estrutura de posto baixo que medi na parte [1] é real *na vizinhança
do ponto correto*, e não é consequência de uma invariância global. Não posso
usar a parte [1] para reivindicar um teorema sobre o problema inteiro.

## O que sobrou, medido, sem enfeite

| afirmação | status |
|---|---|
| superposição quântica se aplica aqui | **não.** resíduo não é linear |
| perturbação decompõe em direção observável e nula | **sim**, 47× de contraste |
| `det(H)/tr(H)² ≈ 0` (posto 1 local) | **sim**, `7,7e-4` a `9,5e-2` |
| `H = 2σ_t²·[[β², αβ], [αβ, α²]]` exato | **não**, fator 27,9 com CV 113% |
| autovetores previstos exatamente corretos | **não**, \|cos\| = 0,921 |
| `r` depende só de `α·β` | **não**, razão 3400× |
| direção `α → α+s` é nula | **sim** — é a lei do calibre, `docs/17` |

Confirmadas duas, refutadas quatro. A única coisa robusta que a pergunta da
superposição produziu foi a reformulação que já estava em `docs/17`: pensar
em termos de **direções observáveis e nulas**, não de "o expoente". O resto
foi hipótese bonita que a medição não segurou.

## A lição de método, que é o que se aproveita

A parte [4] do script original terminava com a frase *"resíduos iguais ao 4º
dígito"* logo abaixo de uma tabela que mostrava `9,06e-07` e `5,23e+00`. Eu
escrevi a conclusão que queria e não li a tabela que tinha acabado de
imprimir. Isso é o modo de falha mais perigoso do projeto — não é erro de
cálculo, é erro de atenção, e sobrevive a todos os controles porque nada
falha.

**Regra nova (R6 do `docs/18`):** *a conclusão escrita tem de ser recalculada
a partir da tabela impressa, não da expectativa.* Se a frase final do script
não for derivável por código dos números acima dela, o script está mentindo.

Arquivo: `omega_superposition.py`, `results/tangent_space.json`.
