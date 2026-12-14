# SDRE Library – blocchi Simulink per il calcolo del guadagno K

Libreria Simulink (`SDRE_Lib.slx`) con un blocco mascherato per ciascun metodo di
risoluzione della State-Dependent Riccati Equation (SDRE), in forma "frozen-time":
a ogni passo, date le matrici della fattorizzazione SDC `A(x)`, `B(x)`, `Q(x)`, `R(x)`,
il blocco calcola `P` e restituisce il guadagno `K`.

| Blocco | Metodo | Dimensioni | Generazione di codice |
|---|---|---|---|
| **SDRE Autovalori** | autovettori stabili dell'Hamiltoniana, `P = X2/X1` | n×n, m ingressi (ereditate) | sì |
| **SDRE Schur** | forma di Schur reale ordinata (Laub), `P = U21/U11` | n×n, m ingressi (ereditate) | sì con riordino Bai-Demmel; no con `ordschur` |
| **SDRE ICARE** | `icare` (Control System Toolbox) | n×n, m ingressi (ereditate) | no (chiamata extrinsic) |
| **SDRE Test Forma Chiusa** | test delle 8 soluzioni in forma chiusa, da usare prima di sceglierne una | **solo 2×2** | sì (parte in simulazione) |
| **SDRE Closed Form P1** | forma chiusa (Ferrari), soluzione P(1,1) | **solo 2×2** | sì |
| **SDRE Closed Form P2** | forma chiusa (Ferrari), soluzione P(1,2) | **solo 2×2** | sì |

## Porte

- Ingressi: `A` (n×n), `B` (n×m), `Q` (n×n), `R` (m×m)
- Uscite dei blocchi soluzione: `K` (m×n), `t_calc` (tempo di calcolo del blocco, in secondi)
- Uscite del blocco Test: `K`, `valide_sim` (8×1), `canonica` (vedi sotto)

Nei blocchi generici le dimensioni sono ereditate dai segnali collegati: lo stesso
blocco funziona per 2, 3, 4… stati senza modifiche.

I blocchi in forma chiusa hanno dimensioni fisse (A 2×2, B 2×1, Q 2×2, R 1×1) e valgono
sotto le ipotesi della formula: `a22 = 0`, `b21 = 0`, `Q` diagonale, `a21 ≠ 0`, `b11 ≠ 0`.
Un ingresso di dimensioni diverse genera un errore in compilazione del modello.

## Parametri della maschera

- **Convenzione del guadagno** (tutti i blocchi)
  - `u = K*x` con `K = -inv(R)*B'*P` (predefinita)
  - `u = -K*x` con `K = inv(R)*B'*P`
- **Riordino della forma di Schur** (solo SDRE Schur)
  - `Bai-Demmel`: scambio dei blocchi diagonali scritto a mano, compatibile con codegen (predefinito)
  - `ordschur`: funzione di MATLAB, solo simulazione
- **Test analitico** (solo SDRE Test Forma Chiusa), vedi sotto

## Forma chiusa 2×2: le 8 soluzioni

La quartica in `p22` ha 4 radici e `p21` ha due rami (`±c3`): in tutto 8 soluzioni
P(i,j). La numerazione è quella del paper (Theorem 1, eq. (9) e (15)), con indice
del blocco `s = 4*(i-1) + j`:

| s | P(i,j) | p21 | p22 |
|---|---|---|---|
| 1 | P(1,1) | `(a12*r11 + c3)/b11^2` | `-c13/4 + SR1/2 + SR2/2` |
| 2 | P(1,2) | `(a12*r11 + c3)/b11^2` | `-c13/4 + SR1/2 - SR2/2` |
| 3 | P(1,3) | `(a12*r11 + c3)/b11^2` | `-c13/4 - SR1/2 + SR2/2` |
| 4 | P(1,4) | `(a12*r11 + c3)/b11^2` | `-c13/4 - SR1/2 - SR2/2` |
| 5…8 | P(2,1)…P(2,4) | `(a12*r11 - c3)/b11^2` | come sopra |

con `p11 = -(a11*p21 + a21*p22)/(a12 - b11^2*p21/r11)`.

Le formule (15) sono usate anche quando `c18 = 0`, al posto della (14): così il
numero di una soluzione non cambia a seconda che `c18` sia nullo. Corrispondenza
con la numerazione della (14) (verificata sul pendolo): (15) j = 1, 2, 3, 4 ↔ (14)
j = 1, 3, 4, 2.

Nota: se `c18 = 0` e `c19 < 0`, la (15) dà `SR1 = 0` e le soluzioni coincidono a coppie
(j = 1 con j = 3, j = 2 con j = 4). Nell'esempio dei test con `a21 = th - 1`, a
`th = 0.3` nessuna delle 8 risolve la CARE (residuo 9.3) e il test non trova una
canonica. Nel pendolo `c19 > 0` su tutto il dominio.

I coefficienti `c13 … c25` sono quelli di `closed_form2_K.m` e del modello
`Closedform.slx`, non quelli dell'appendice del paper.

Per il pendolo P(1,1) è la soluzione canonica (coincide con `icare`) e P(1,2) è una
soluzione spuria (non risolve la CARE, P non definita positiva) che però stabilizza
l'anello chiuso. In generale la canonica può essere un'altra delle 8, oppure mancare
(es. pendolo a θ = 90°, dove `b11 = 0`).

### Requisiti

Per ogni soluzione e in ogni punto (`src/sdre_cf2x2_valida.m`), scritti come nei file
di analisi:

| Requisito | Espressione | Origine |
|---|---|---|
| Ass. 1 | `Q` semidefinita positiva, `R` definita positiva | paper, Assumption 1 |
| Ass. 2 | `b11 ~= 0` | RegioniAmmissibili / mah.m |
| Ass. 3 | `a12*r11 ~= b11*(b11*p21 + b21*p22)` | RegioniAmmissibili / mah.m |
| Ass. 4 | `a12^2*r11 + b11^2*q22 + 2*a22*b11^2*p22 - 2*a12*b11*b21*p22 ~= 0` | RegioniAmmissibili / mah.m |
| Ass. 5 | `a21*b11^2 + (a22 - a11)*b11*b21 - a12*b21^2 ~= 0` | RegioniAmmissibili / mah.m |
| Ass. 6 | `real(a12^2*r11 + b11^2*q22 - 2*b11*c11*p22) > 0`, `c11 = a12*b21 - a22*b11` | RegioniAmmissibili / mah.m |
| p22 reale | se `abs(c18) < 1e-6`: `delta = c17^2 - 4*c19 >= -tol` e `c17 <= ±sqrt(max(0,delta)) + tol` (radici 1,2 / 3,4 della (14)); altrimenti `abs(imag(±SR1 ±SR2)) < 1e-6` | RegioniAmmissibili / mah.m (OPZIONE 1 / 2) |
| residuo | `norm(A'*P + P*A - P*B*(B'/R)*P + Q) < 1e-6` | TESTRICCATI |
| P def. pos. | `P(1,1) > 0 && det(P) > 0` | TESTRICCATI |
| Hurwitz | `all(real(eig(A - B*(B'/R)*P)) < 0)` | TESTRICCATI |

- **Stabilizzante**: Ass. 1–6, p22 reale, Hurwitz.
- **Canonica**: stabilizzante, e in più residuo e P definita positiva.

Nella OPZIONE 1 le condizioni della (14) sono associate alla radice j della (15)
cercando la radice della (14) più vicina.

## Blocco SDRE Test Forma Chiusa

Si usa prima di scegliere la soluzione:

1. inserisci il blocco Test nel tuo modello sugli ingressi `A`, `B`, `Q`, `R`;
2. nella scheda *Test analitico* scrivi:
   - `A` e `B` come function handle delle variabili che cambiano: `@(th) [...]`, oppure `@(th, w) [...]` con più variabili;
   - `Q` e `R`;
   - il dominio, un intervallo `[min, max]` per ogni variabile, es. `{[0, pi]}`;
   - la soglia di validità;
3. avvia la simulazione (o premi **Esegui test analitico ora**);
4. scegli una soluzione valida, cancella il blocco Test e metti sugli stessi ingressi
   il blocco della soluzione scelta.

Il blocco dà due risultati.

### Test analitico

Il test analitico è indipendente dalla simulazione. Parte all'avvio (StartFcn,
disattivabile) o con il pulsante. Richiede il **Symbolic Math Toolbox**.

**Descrizione analitica delle condizioni.** `A`, `B`, `Q` e `R` vengono scritti in
forma simbolica: i decimali diventano frazioni esatte, es. `23.98899 → 2398899/100000`.
Poi i coefficienti della forma chiusa vengono semplificati. Con `a22 = 0` e `b21 = 0`
i requisiti dipendono solo da queste espressioni:

| Espressione | Requisito |
|---|---|
| `q11`, `q22`, `r11` | Ass. 1 |
| `b11` | Ass. 2, Ass. 5: `b11 ≠ 0` |
| `a21` | Ass. 5; segno per Hurwitz |
| `K = a12^2*r11 + b11^2*q22` | Ass. 3, 4, 6: `K > 0` (`c3 = sqrt(r11*K)`) |
| `c18` | OPZIONE 1 dove `c18 = 0`, OPZIONE 2 altrove |
| `c17`, `c19`, `delta = c17^2 - 4*c19` | p22 reale (OPZIONE 1) |
| `Delta0`, `Disc` (solo se `c18` non è nullo) | p22 reale (OPZIONE 2) |

Per la condizione di Hurwitz si usa `y_j = p22 + c13/4`, cioè la radice j della quartica
ridotta `y^4 + c17*y^2 + c18*y + c19 = 0`. Con `A_cl = A - B*inv(R)*B'*P`:

```
det(A_cl)   =  a21*c3/r11            (i = 1)      -a21*c3/r11           (i = 2)
trace(A_cl) = -a21*b11^2*y_j/c3      (i = 1)       a21*b11^2*y_j/c3     (i = 2)
```

Quindi P(1,j) è Hurwitz se `a21 > 0` e `y_j > 0`, e P(2,j) se `a21 < 0` e `y_j > 0`.
Questa formula è verificata nei test sugli autovalori di sistemi casuali.

**Una variabile: insieme di validità esatto.**

- Il test trova i punti critici, cioè i punti in cui un'espressione critica si annulla o
  non è definita. Li cerca in forma esatta con `solve` (es. `th = pi/2`). Se non è
  possibile, li cerca con `vpasolve` a 50 cifre e li segnala come numerici.
- Tra due punti critici consecutivi nessun requisito cambia valore. Ogni soluzione viene
  valutata nei punti critici e in 7 punti di ogni intervallo, sempre a 50 cifre. Se
  compare un cambio non previsto, viene localizzato per bisezione.
- Risultati per ogni soluzione:
  - l'**insieme di validità** esatto, es. `[0, pi/2) U (pi/2, pi]`, anche in gradi;
  - la **percentuale del dominio**: lunghezza dell'insieme diviso lunghezza del dominio;
  - il booleano **valida**: percentuale ≥ soglia (predefinita 95%);
  - dove è la canonica.
- Per ogni espressione critica il test riporta anche la formula semplificata e il segno
  sul dominio. Esempio: `b11 > 0 in [0, pi/2); < 0 in (pi/2, pi]; = 0 in {pi/2}`.

**I punti isolati non influiscono sulla percentuale.** Hanno misura nulla. Vengono
elencati in `isolati` e segnalati con un warning; l'insieme di validità li mostra come
lacune. Per il pendolo P(1,1) e P(1,2) valgono `[0, pi/2) U (pi/2, pi]`, cioè il 100%:
l'unico punto escluso è `th = pi/2`, dove `b11 = 0`.

**Più variabili.** Le condizioni analitiche sono le stesse. La validità viene valutata a
50 cifre su una griglia: 11 punti per ogni intervallo `[min, max]`, oppure il vettore
dato. I punti in cui un'espressione critica si annulla o non è definita sono insiemi di
misura nulla: sono esclusi dalla percentuale e riportati in `isolati`.

Il test stampa il riepilogo e, con una variabile, disegna il grafico. Salva tutto nel
workspace base in `sdre_test_risultato`, con questi campi:

- `valide`, `percentuale`;
- `insieme`, `intervalli` (estremi simbolici esatti), `chiusi`;
- `isolati`, `canonica`;
- `condizioni`: espressioni, ruolo, zeri, segno;
- `punti` e `stab_celle`: la decomposizione del dominio.

Il calcolo simbolico è più lento di un test numerico: circa 15 s per il pendolo.

### Test in simulazione

Lungo la traiettoria simulata:

- `valide_sim` (8×1): 1 per le soluzioni stabilizzanti in tutti i passi fin qui;
- `canonica`: indice `s` della soluzione canonica al passo corrente (0 = nessuna);
- `K`: guadagno della soluzione canonica, per far proseguire la simulazione. Se al
  passo corrente non c'è una canonica, `K = 0` e viene dato un warning (una volta,
  con l'istante).

Il test in simulazione lavora in doppia precisione. Vicino a `b11 = 0` i coefficienti
crescono come `1/b11^k`. Gli errori di arrotondamento fanno allora fallire le tolleranze
assolute (1e-6) in una piccola fascia attorno al punto: per il pendolo circa 0.01°
attorno a 90°. Il test analitico non ha questo problema.

Da script:

```matlab
Af  = @(th) [-0.26043, 23.98899*sin(th)/th; 1, 0];
Bf  = @(th) [2.44623*cos(th); 0];
rep = sdre_test_matematico(Af, Bf, diag([10 100]), 1.222, {[0, pi]}, 0.95);
rep.valide          % 8 booleani
rep.insieme{2}      % '[0, pi/2) U (pi/2, pi]'
rep.condizioni      % espressioni critiche semplificate
```

In θ = 0 l'espressione `sin(th)/th` viene valutata al limite.

![Esempio di test delle 8 soluzioni sul pendolo](docs/test_forma_chiusa_esempio.png)

## Installazione

### Un blocco solo (nessuna installazione)

Ogni blocco è anche un file `.slx` autonomo nella cartella [`blocchi/`](blocchi):

| File | Blocco |
|---|---|
| `SDRE_Autovalori.slx` | metodo degli autovettori, n x n |
| `SDRE_Schur.slx` | metodo di Schur (Laub), n x n |
| `SDRE_ICARE.slx` | icare, n x n |
| `SDRE_ClosedForm_P1.slx` | forma chiusa 2x2, P1 = P(1,1) |
| `SDRE_ClosedForm_P2.slx` | forma chiusa 2x2, P2 = P(1,2) |
| `SDRE_Test_FormaChiusa.slx` | test delle 8 soluzioni in forma chiusa |

1. Scarica il file del blocco che ti serve (su GitHub: apri il file → *Download raw file*).
2. Aprilo in Simulink e copia il blocco nel tuo modello.
3. Collega `A(x)`, `B(x)`, `Q(x)`, `R(x)`; l'uscita è `K(x)`.

Il blocco contiene tutto il suo codice: non servono altri file sul path, né la libreria.
Doppio clic sul blocco: schede **Parametri**, **Aiuto** (introduzione, ingressi, uscite)
e **Informazioni** (link a questo repository). Le dimensioni n e m non si impostano: sono
ereditate dai segnali collegati. Il blocco Test incorpora anche il codice del test
analitico, che all'avvio viene scritto in `tempdir/SDRE_Lib_test` e aggiunto al path.

### Libreria completa (Library Browser)

1. Scarica o clona il repository.
2. In MATLAB aggiungi la cartella al path:
   ```matlab
   addpath('percorso/Librerie')
   addpath('percorso/Librerie/src')   % funzioni MATLAB e test della forma chiusa
   savepath   % opzionale, per renderlo permanente
   ```
3. Apri il Library Browser di Simulink: la libreria compare come **SDRE Library**
   (se non appare, clic destro nel Library Browser → *Refresh Library Browser*).
   In alternativa: `open_system('SDRE_Lib')`.
4. Trascina il blocco nel modello e collega `A`, `B`, `Q`, `R`.

Richiede Simulink; il blocco SDRE ICARE e il riordino `ordschur` richiedono anche il
Control System Toolbox / MATLAB; il test analitico del blocco Test richiede il Symbolic
Math Toolbox. Testato con MATLAB R2025b.

## Struttura del repository

```
Librerie/
├── SDRE_Lib.slx                 libreria generata (pronta all'uso)
├── blocchi/                     un .slx autonomo per ogni blocco
├── slblocks.m                   registrazione nel Library Browser
├── build_sdre_library.m         rigenera SDRE_Lib.slx e blocchi/ dai sorgenti
├── src/                         codice dei metodi (usabile anche da script MATLAB)
│   ├── sdre_eigen.m
│   ├── sdre_schur.m
│   ├── sdre_icare.m
│   ├── sdre_closedform2x2_p1.m  blocco P1 = P(1,1)
│   ├── sdre_closedform2x2_p2.m  blocco P2 = P(1,2)
│   ├── sdre_cf2x2_coeff.m       coefficienti comuni c13...c25 (double e sym)
│   ├── sdre_cf2x2_core.m        P(i,j) in forma chiusa
│   ├── sdre_cf2x2_valida.m      requisiti in un punto
│   ├── sdre_cf2x2_tutte.m       le 8 soluzioni in un punto
│   ├── sdre_test_cf2x2.m        parte in simulazione del blocco Test
│   ├── sdre_test_matematico.m   test analitico sul dominio (Symbolic Math Toolbox)
│   └── sdre_test_blocco.m       callback del blocco Test (StartFcn e pulsante)
├── docs/
└── tests/
    ├── test_sdre_functions.m    confronto delle funzioni con icare, test analitico
    ├── test_sdre_blocks.m       simulazione dei blocchi della libreria
    └── test_sdre_standalone.m   blocchi di blocchi/ copiati da soli, senza libreria sul path
```

Il codice dentro i blocchi è copiato dai file in `src/` (i blocchi in forma chiusa
includono le funzioni di supporto come funzioni locali). Per modificare un metodo:
modifica il file `.m` corrispondente, poi esegui `build_sdre_library` e i test.

## Uso da MATLAB

```matlab
addpath('Librerie/src')
[K, t] = sdre_schur(A, B, Q, R);              % u = K*x, riordino Bai-Demmel
[K, t] = sdre_closedform2x2_p1(A, B, Q, R);   % forma chiusa 2x2, P(1,1)
[stab, canon, Kall] = sdre_cf2x2_tutte(A, B, Q, R);   % le 8 soluzioni in un punto
```

## Test

```matlab
cd Librerie/tests
test_sdre_functions   % pendolo 2x2 su 25 angoli, 8 soluzioni, test analitico, sistemi casuali 3x3…6x6
test_sdre_blocks      % simula ogni blocco (2x2 e 4x4 con 2 ingressi) e il blocco Test
test_sdre_standalone  % come un utente: ogni blocchi/*.slx copiato in un modello nuovo
```

## Licenza

MIT, vedi [LICENSE](LICENSE).
