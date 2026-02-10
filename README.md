# Studio delle Molteplicità Algebrica e Geometrica degli Autovalori

Questo progetto MATLAB studia numericamente la **struttura spettrale** di una matrice quadrata, con particolare attenzione al problema della **diagonalizzabilità**.  
L’obiettivo è unire teoria dell’algebra lineare e metodi numerici stabili per analizzare in modo affidabile autovalori e molteplicità.

---

## Obiettivo del progetto

Data una matrice quadrata `A` (reale o complessa), vogliamo:

- Calcolare la **molteplicità geometrica** di un autovalore  
- Stimare la **molteplicità algebrica**  
- Valutare la **funzione caratteristica** in modo numericamente stabile  
- Stabilire se la matrice è **diagonalizzabile**

Il progetto evita operazioni instabili come il calcolo esplicito del polinomio caratteristico.

---

## Struttura del codice

Il progetto è composto da tre funzioni principali.

---

### 1. `multgeo(A, λ, toll)`

Calcola la **molteplicità geometrica** dell’autovalore `λ`.

**Idea matematica**

La molteplicità geometrica è:

```
mult_geo(λ) = dimensione del kernel di (A - λI)
            = n - rank(A - λI)
```

**Idea numerica**

Si usa la **fattorizzazione LU** di `(A - λI)`.  
Pivot numericamente piccoli indicano dipendenze lineari → aumento della dimensione del nucleo.

**Input**
- `A` — matrice quadrata  
- `λ` — autovalore  
- `toll` — soglia per considerare un valore nullo  

**Output**
- `k` — molteplicità geometrica

---

### 2. `myobjective(z, A)`

Valuta la funzione caratteristica in forma stabile:

```
f_A(z) = det(A - zI)
```

e la quantità:

```
g_A(z) = -f_A(z) / f_A'(z)
```

Questa espressione è utile nei metodi di Newton per autovalori multipli, perché evita instabilità nel calcolo diretto della derivata.

**Input**
- `z` — numero complesso  
- `A` — matrice quadrata  

**Output**
- `f` — valore di `det(A - zI)`  
- `g` — valore di `g_A(z)`

---

### 3. `multalg(A, l0, toll, it, maxit)`

Stima la **molteplicità algebrica** di un autovalore tramite un **metodo di Newton modificato**.

**Idea teorica**

Se `λ` è radice di molteplicità `m`, l’ordine di convergenza del metodo di Newton cambia. Analizzando l’andamento degli errori si può stimare `m`.

**Procedura numerica**
- Iterazioni di Newton su `f_A(z)`
- Analisi del rapporto tra errori successivi
- Stima dell’ordine di convergenza → stima della molteplicità

**Input**
- `A` — matrice  
- `l0` — stima iniziale  
- `toll` — tolleranza  
- `it` — iterazioni minime  
- `maxit` — iterazioni massime  

**Output**
- `l` — autovalore calcolato  
- `m` — molteplicità algebrica stimata  
- `flag` — 1 = successo, 0 = errore

---

## Criterio di diagonalizzabilità

Una matrice è diagonalizzabile se e solo se, per ogni autovalore `λ`:

**molteplicità geometrica = molteplicità algebrica**

Il progetto verifica numericamente questa condizione confrontando i risultati di `multgeo` e `multalg`.

---

## Test numerici consigliati

Per validare il codice si suggerisce di costruire matrici simili a matrici di Jordan:

```
A = Q' * J * Q
```

dove:
- `Q` è ortogonale/unitaria (ad esempio da fattorizzazione QR)
- `J` è a blocchi di Jordan

Test utili:

| Caso | Descrizione |
|------|-------------|
| Autovalori distinti | Matrice diagonalizzabile |
| Autovalori vicini (cluster) | Test di stabilità numerica |
| Molteplicità 1–2 | Casi semplici |
| Molteplicità 3–7 | Casi più delicati |

---

## Aspetti numerici importanti

- Il polinomio caratteristico **non viene mai costruito esplicitamente**  
- L’uso di **LU** migliora la stabilità numerica  
- La tolleranza `toll` è fondamentale per distinguere tra zero teorico e zero numerico

---

## Requisiti

- **MATLAB**
- Supporto per:
  - Fattorizzazione LU  
  - Operazioni con numeri complessi  
- Nessun toolbox esterno richiesto

---

## Riferimenti teorici

- Autovalori e autospazi  
- Forma di Jordan  
- Molteplicità algebrica vs geometrica  
- Metodo di Newton per radici multiple  
- Stabilità numerica nel calcolo del determinante

