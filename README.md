# Analisi Strutturale FEM 2D — Ponte ad Arco in Pasta
Risolutore agli elementi finiti (*2D Truss*) sviluppato in **MATLAB** e relazione tecnica per l'analisi statica e la verifica a instabilità euleriana (*buckling*) del ponte ad arco realizzato dal **Pasta al Dente Bridge Team** (Politecnico di Torino).
---
## Contesto del Progetto e Scelte Progettuali
Lo sviluppo del modello numerico e la costruzione del prototipo sono stati fortemente condizionati dai **tempi ristretti della competizione**, che hanno guidato tutte le scelte di modellazione e fabbricazione:
* **Limitazione al dominio 2D:** per rispettare le scadenze, la simulazione agli elementi finiti è stata impostata esclusivamente nel piano (X, Y), trascurando gli effetti tridimensionali fuori piano.
* **Geometria reale vs. discretizzazione MATLAB:** nella struttura reale il ponte raggiunge un'altezza complessiva di **60 cm** dal punto più basso al vertice dell'arco, suddivisa in un **arco alto 50 cm** e un **impalcato spesso 10 cm** irrigidito da una travatura reticolare a **triangoli equilateri** (angoli di circa 60°).
Per evitare la complessità geometrica di generare le coordinate di tutti i singoli nodi dei triangolini dell'impalcato, il solutore MATLAB è stato concentrato sull'arco e sulla macro-struttura equivalente.
* **Uso degli ziti e incollaggio ai soli nodi:** per realizzare l'arco sono stati impiegati **ziti** (sezione cava a corona circolare) incollati **esclusivamente in corrispondenza delle giunzioni nodali**.
---

## Formulazione Matematica

* **Discretizzazione e vincoli:** grafo reticolare piano isostatico composto da **16 nodi**, **29 aste** e **32 gradi di libertà** totali. Rimuovendo i 3 gradi di libertà bloccati dagli appoggi esterni (cerniera a sinistra e carrello a destra), il sistema si riduce a **29 gradi di libertà liberi**.
* **Omogeneizzazione conservativa:** somma diretta di aree e momenti d'inerzia dei singoli ziti senza collaborazione a taglio lungo la campata:

$$
A_{\text{fascio}} = n \, A_{\text{zito}}, \qquad I_{\text{fascio}} = n \, I_{\text{zito}}
$$

* **Risoluzione SPD:** calcolo degli spostamenti nodali tramite fattorizzazione di Cholesky della matrice di rigidezza ridotta (simmetrica e definita positiva):

$$
[K_{ff}] \mathbf{U}_f = \mathbf{F}_f, \qquad [K_{ff}] = [R]^T [R]
$$

* **Verifica a Buckling nel piano:** controllo del carico critico euleriano sugli elementi compressi:

$$
P_{cr,e} = \frac{\pi^2 E I_e}{L_e^2}, \qquad FS_{\text{buck},e} = \frac{P_{cr,e}}{|N_e|}
$$

---

## Risultati Numerici e Post-Mortem Sperimentale

### Riscontro durante la Prova di Carico
Il confronto tra la simulazione numerica e il test reale ha messo in luce due aspetti fondamentali:

1. **Collasso per svirgolamento fuori piano (3D):** durante la prova sperimentale **l'impalcato ha retto il carico senza cedere**, mentre **la rottura è avvenuta nell'arco per svirgolamento** (instabilità flesso-torsionale nella terza dimensione). Avendo limitato il codice MATLAB al solo piano 2D per motivi di tempo, questa modalità di instabilità laterale era stata sottovalutata: per impedirla sarebbe stato necessario inserire un sistema di **controventi superiori (*antivento*)** per vincolare lateralmente i conci compressi dell'arco — un accorgimento strutturale che verrà integrato nelle prossime edizioni.
2. **Tolleranze di fabbricazione manuale:** trattandosi di un prototipo assemblato interamente a mano con pasta alimentare, lo scostamento rispetto al modello teorico risente inevitabilmente delle imperfezioni geometriche iniziali, della variabilità nella quantità di colla ai nodi e delle micro-eccentricità di montaggio, nonostante la massima cura posta in fase costruttiva.

----
