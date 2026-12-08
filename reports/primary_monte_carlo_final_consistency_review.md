# Verifica complessiva della prima fase Monte Carlo

Data della verifica: 8 dicembre 2026 (Europe/Rome)  
Repository: `andreabz/missing_data_values_below_loq`  
HEAD esaminato: `a04528e95de966824a149ae8def9eed238fac79e`  
Branch: `codex/primary-monte-carlo-final-review`

## 1. Obiettivo e perimetro

Questa revisione verifica la coerenza tra protocollo, implementazione, disegno Monte Carlo, risultati primari, analisi, revisione scientifica, audit di qualità, indagine SHA-256 e figure. È una verifica documentale e di integrità: non è stata eseguita una nuova simulazione, un bootstrap o una nuova analisi statistica. I file RDS sono stati caricati e controllati in memoria; non sono stati modificati o riserializzati.

La sola modifica apportata in questa fase è il presente rapporto. I rapporti preesistenti, il protocollo, il codice, i risultati e le figure non sono stati corretti.

## 2. Fonti esaminate

- `protocol/experimental_protocol.md`.
- `R/00_config.R`, `R/01_generate_sample.R`, `R/02_method_results.R`, `R/03_methods_simple.R`, `R/04_method_ros.R`, `R/05_method_mle.R`, `R/06_method_reverse_km.R`, `R/07_inference.R`, `R/08_single_replication.R`, `R/09_evaluation.R`, `R/12_primary_monte_carlo.R`, `R/13_validate_primary_monte_carlo.R`, `R/14_analyze_primary_monte_carlo.R` e `simulations/run_primary_monte_carlo.R`.
- `reports/primary_monte_carlo_analysis.md`, `reports/primary_monte_carlo_data_quality.md`, `reports/primary_monte_carlo_scientific_review.md` e `reports/primary_monte_carlo_hash_investigation.md`.
- Manifest, sei checkpoint e `results.rds` in `results/primary_monte_carlo_lognormal_seed_20261122/`.
- I 19 PNG in `reports/figures/primary_monte_carlo/`; codice di generazione e un controllo visivo diretto di una figura boxplot rappresentativa.
- Stato Git in sola lettura e output dell'esecuzione di `Rscript R/13_validate_primary_monte_carlo.R`.

## 3. Verifica protocollo-codice

### Disegno e appaiamento

Il codice configura `X ~ Lognormal(meanlog = 0, sdlog = 1)`, con n = 30, 100 e 500 e LOQ fissati ai quantili teorici 0,10 e 0,40 della distribuzione generatrice. Il runner crea sei scenari, usa 2.000 repliche per scenario e seed master `20261122L`; deriva un seed deterministico per ogni coppia scenario/replica. I LOQ sono assegnati dalla configurazione e non ricalibrati sul campione. Il generatore registra numero e proporzione empirica dei censurati.

Per ogni replica viene generato un campione latente; le statistiche complete sono calcolate in `evaluate_replication`, mentre i metodi ricevono il medesimo campione osservato censurato. Il runner conserva separatamente `sample_truth` e `population_target` e calcola errori distinti rispetto a entrambi. La sequenza corrisponde al disegno appaiato previsto. I valori latenti non sono però conservati nei file finali, quindi il calcolo originario di `sample_truth` non è ricostruibile indipendentemente dai risultati archiviati.

### Metodi e inferenza

Sono implementati i sette metodi previsti: complete case, sostituzione con zero, LOQ/2 e LOQ, ROS logaritmico via `NADA2::ros` con trasformazione log/exp, MLE censurata lognormale via `NADA::cenmle`, e Reverse KM via `NADA::cenfit`/quantili. Non risultano metodi di imputazione singola o multipla introdotti nel runner.

ROS restituisce statistiche della distribuzione ricostruita sulla scala originale; dipende dalla regressione dei quantili normali sulla scala log e dalla sua estrapolazione sotto LOQ. La MLE usa contributi di densità per i rilevati e probabilità cumulata per i censurati, poi deriva i momenti dai parametri stimati; non imputa singoli valori latenti. La generazione lognormale rende la specificazione MLE favorevole e coerente con il generatore. Nessuno dei due risultati dimostra robustezza a distribuzioni misspecificate.

Il runner rifiuta `inference = TRUE`; i risultati attestano inferenza disabilitata. Non sono stati prodotti intervalli, UCL o bootstrap nella fase primaria. Le formule nel protocollo e nel codice sono quindi coerenti sul perimetro puntuale.

### Reverse KM

Con un LOQ comune, la forma della distribuzione sotto soglia e la media non sono identificate non parametricamente. Il codice registra la media come `non_identifiable`; qualifica le quantili alla o sotto la probabilità teorica di censura come `theoretically_non_identifiable`; distingue `not_estimable_in_sample` e `not_returned`. Alcuni valori finiti sotto le quantili teoricamente non identificabili restano registrati, ma non entrano nelle metriche perché l'analisi richiede stato `success`. Le metriche Reverse KM riportate sono pertanto condizionate a identificabilità campionaria e restituzione finita, con disponibilità mostrata separatamente. La descrizione non attribuisce alla media Reverse KM un'identificazione che il disegno non fornisce.

## 4. Verifica codice-risultati

Il manifest indica configurazione lognormale, seed `20261122`, sette metodi, inferenza disabilitata e run completo. Riporta 2.000 repliche per ognuno dei sei scenari, 12.000 repliche scenario complessive e il commit di origine `c29e92a3ea5b0116e46dbbdfb7465e60d96c88cf`.

La verifica in sola lettura ha riscontrato:

- tutti gli otto file RDS attesi: sei checkpoint, `results.rds` e `run_manifest.rds`;
- 60.000 righe e tutti gli ID 1–2.000 in ciascun checkpoint;
- 360.000 righe nel combined, copertura esatta delle chiavi scenario/replica/metodo/estimand e nessun duplicato;
- uguaglianza record per record dei checkpoint e del combined dopo ordinamento canonico;
- LOQ fissi per scenario; proporzione empirica uguale al conteggio censurato diviso n, con variazione tra repliche;
- corrispondenza aritmetica, riga per riga, di `error_vs_sample_truth = estimate - sample_truth` e `error_vs_population = estimate - population_target` nei casi finiti;
- riferimenti teorici coerenti con i parametri lognormali, nessun `Inf`/`NaN`, nessun warning o errore registrato e nessun fallimento computazionale;
- gli stati Reverse KM attesi: 12.000 medie non identificabili, 12.000 ciascuno per q2,5% e q10% teoricamente non identificabili, 415 mediane non stimabili nel campione e 4.000 q97,5% non restituite.

Il controllo `R/13_validate_primary_monte_carlo.R` è stato eseguito in sola lettura e ha completato le verifiche di dati e struttura, ma è terminato con exit code 1 per due controlli ambientali: (1) il suo `expected_commit` è ancora il commit di run `c29e92a...`, mentre HEAD è ora `a04528e...`; (2) la versione corrente di `survival` è 3.8.13, mentre il manifest registra 3.8.12. Le altre versioni registrate coincidono; gli hash sorgente correnti coincidono con il manifest. Questo esito non segnala una discrepanza dei record RDS, ma significa che il vecchio script non è un validatore "verde" per l'ambiente e HEAD correnti senza aggiornare le sue assunzioni, cosa che non era autorizzata in questa revisione.

## 5. Verifica risultati-analisi

`R/14_analyze_primary_monte_carlo.R` definisce errore come stima meno riferimento, RMSE come radice della media degli errori quadratici, bias come media dell'errore rispetto alla popolazione e bias relativo come media degli errori divisi per il riferimento. La deviazione standard degli errori e quella delle stime sono tenute distinte. I denominatori sono 2.000 per strato, mentre le metriche usano solo stime finite con status eleggibile; conteggi e ragioni di esclusione sono resi visibili. I riferimenti nulli o quasi nulli vengono esclusi dalle metriche relative e conteggiati. Non ho rilevato scambi tra benchmark né formule incompatibili con le definizioni dichiarate.

Il rapporto distingue errore rispetto alla statistica del campione completo, errore complessivo rispetto al parametro teorico e variabilità campionaria delle statistiche complete. Non attribuisce la variabilità del campione al metodo di gestione della censura, né presenta un ranking generale. I risultati restano correttamente circoscritti alle sei condizioni lognormali, ai LOQ fissi, ai tre n e alle implementazioni specifiche.

## 6. Verifica analisi-conclusioni e limiti

Le conclusioni dell'analisi sono supportate dai dati logici correnti e mantengono le qualificazioni necessarie: MLE valutata sotto modello corretto, nessuna evidenza Gamma o altro scenario misspecificato, nessuna inferenza nella simulazione principale, metriche Reverse KM condizionali e `sample_truth` internamente coerente ma non ricostruibile dai file archiviati.

Il protocollo contiene tuttavia ancora, nella sezione “Current implementation and validation status”, la dichiarazione che il Monte Carlo definitivo non è stato lanciato, che la directory dei risultati è riservata e vuota, e l'istruzione di eseguire il launcher dopo la revisione. Queste affermazioni sono superate dai manifest e risultati presenti e contraddicono il rapporto analitico. Inoltre, la revisione scientifica precedente conserva l'osservazione che i boxplot sopprimono gli outlier e la raccomandazione di aggiornarli; il codice e le figure correnti mostrano invece outlier e intero intervallo dei dati. Sono discrepanze documentali, non discrepanze del risultato calcolato.

Limiti residui espliciti:

1. I campioni latenti non sono salvati; non è possibile verificare indipendentemente la generazione delle statistiche complete per replica.
2. Lo scenario primario è solo lognormale e il modello MLE corrisponde al generatore. Non supporta generalizzazioni a distribuzioni diverse o conclusioni universali sulla superiorità dei metodi.
3. La fase primaria non include inferenza, intervalli, UCL, bootstrap o imputazione multipla.
4. Non è stato conservato il dato latente per una validazione esterna di `sample_truth`.
5. Il controllo versioni del vecchio audit non coincide più con il package `survival` installato oggi; l'esecuzione del validatore ha rilevato questo e il riferimento HEAD obsoleto.

## 7. Verifica delle figure

La directory contiene 19 figure come previsto: 12 boxplot 2×2 per i due benchmark e sei scenari, sei scatterplot censura/errore, e una figura Reverse KM. Il codice imposta `outline = TRUE`, non rimuove osservazioni e annota l'intervallo completo; il controllo visivo della figura campione conferma la presenza dei punti outlier e la leggibilità delle etichette. Le 13 figure boxplot mostrano dunque le code; le sei scatterplot restano le figure previste e mostrano i punti eleggibili. Le scale sono lineari e indipendenti per pannello, come dichiarato. Reverse KM è separato e riporta quantili identificabili con status di successo e conteggi di disponibilità.

Il rapporto analitico descrive in modo coerente l'aggiornamento dei boxplot. La revisione scientifica precedente non è stata aggiornata e presenta su questo punto una valutazione non più attuale.

## 8. Criticità classificate

### C1 — Descrizione dello stato del run non aggiornata

- **Classe:** Minore (documentale).
- **File/sezione:** `protocol/experimental_protocol.md`, “Current implementation and validation status”.
- **Evidenza:** la sezione afferma che la simulazione non è stata lanciata e la directory è vuota; manifest e risultati correnti attestano 12.000 repliche complete e 360.000 righe aggregate.
- **Conseguenza:** il protocollo non descrive più lo stato effettivo della prima fase e dà un'istruzione di esecuzione già superata.
- **Intervento consigliato:** in una fase successiva, aggiornare solo il riepilogo di stato documentando l'esecuzione completata e collegando i rapporti di audit e analisi. Nessuna correzione applicata qui.

### C2 — Revisione scientifica e didascalia dei boxplot non allineate alle figure correnti

- **Classe:** Minore (documentale).
- **File/sezione:** `reports/primary_monte_carlo_scientific_review.md`, C3 e raccomandazioni; figure sotto `reports/figures/primary_monte_carlo/`.
- **Evidenza:** la revisione precedente sostiene che `outline = FALSE` nasconde gli outlier e raccomanda di mostrarli; il codice/figure aggiornati mostrano outlier e intervallo completo. Il rapporto analitico già registra correttamente l'aggiornamento.
- **Conseguenza:** i rapporti scientifico e analitico descrivono versioni grafiche diverse.
- **Intervento consigliato:** aggiornare o annotare la revisione scientifica in modo che C3 risulti superata dalla revisione grafica successiva. Nessuna figura è stata rigenerata.

### C3 — Controlli di riferimento in `R/13` non portabili allo stato corrente

- **Classe:** Minore (manutenibilità e tracciabilità).
- **File/sezione:** `R/13_validate_primary_monte_carlo.R`, `expected_commit` e controllo versioni.
- **Evidenza:** l'esecuzione ha superato i controlli su file, disegno, sorgenti, checkpoint, combined, metriche e stati, ma termina con anomalia per HEAD attuale differente dal commit di run atteso e `survival` 3.8.13 installato rispetto al 3.8.12 del manifest. Gli hash sorgente sono coincidenti.
- **Conseguenza:** il validator non può essere rieseguito oggi ottenendo esito complessivamente positivo senza separare la provenienza del run dalle condizioni dell'ambiente di audit.
- **Intervento consigliato:** in un intervento futuro, conservare come confronto le versioni storiche dal manifest ma riportare le differenze correnti come contesto, e parametrizzare o chiarire il commit storico atteso. Non è stata modificata la logica di audit.

### C4 — Discrepanza storica SHA-256 non spiegata

- **Classe:** Osservazione (provenienza; non anomalia logica dei dati correnti).
- **File/sezione:** `reports/primary_monte_carlo_data_quality.md`, tabella SHA-256; `reports/primary_monte_carlo_hash_investigation.md`.
- **Evidenza:** il digest corrente di `results.rds` è `063c1719bf19c31b7bb16bc56483e644e6af2bd1d8a96e17140f06d71b2b8e7c`; quello trascritto nell'audit è `063c1719bf19c31b7bbfe8f8a8fac802010888e51307e163ad687d9eee33ff0`. Sei checkpoint e manifest corrispondono ai digest audit. Il combined corrente coincide record per record con i checkpoint. Non è disponibile il log storico originale che provi quale hash fosse stato calcolato allora.
- **Conseguenza:** la corrispondenza dei byte storici e la provenienza temporale dell'hash non sono dimostrabili. La discrepanza non mostra una divergenza logica del dataset corrente rispetto ai checkpoint.
- **Intervento consigliato:** mantenere esplicita la formulazione “discrepanza non spiegata, contenuto logico equivalente”; non attribuire una causa certa e non sovrascrivere l'hash storico senza evidenza indipendente.

### C5 — `sample_truth` non verificabile indipendentemente dai risultati conservati

- **Classe:** Osservazione (limite residuo del disegno di archiviazione).
- **File/sezione:** generatore/runner e risultati RDS.
- **Evidenza:** l'audit ha riconciliato benchmark appaiati, errori memorizzati e target teorici, ma gli RDS non contengono i valori latenti delle 12.000 repliche.
- **Conseguenza:** l'aritmetica e la coerenza interna sono verificabili, mentre la correttezza originaria delle statistiche campionarie non è riproducibile indipendentemente dai file disponibili.
- **Intervento consigliato:** conservare questa riserva nelle conclusioni; per esperimenti futuri decidere esplicitamente se archiviare statistiche latenti sufficienti o campioni latenti. Nessuna rigenerazione proposta per questa fase.

Non sono state individuate criticità critiche o maggiori che invalidino le metriche o le conclusioni scenario-specifiche. Le voci C1–C3 sono incoerenze di stato/manutenibilità documentale; C4–C5 sono riserve di provenienza e riproducibilità già dichiarate.

## 9. Verifiche finali di integrità

- Otto file RDS: lettura e controlli in memoria; SHA-256 corrente rilevato senza riscrittura. La discrepanza storica è mantenuta distinta.
- Protocollo e script preesistenti: nessuna modifica effettuata.
- Nessuna simulazione, bootstrap, inferenza o rigenerazione di figure eseguita.
- Figure originali non sovrascritte.
- Nessuna operazione Git modificativa eseguita; nessun commit, push o merge effettuato.
- `git diff --check` superato sullo stato iniziale. Il working tree era pulito sul branch di revisione.
- Unico file creato: `reports/primary_monte_carlo_final_consistency_review.md`.

## 10. Giudizio conclusivo

**Conforme con riserve.** L'implementazione e i risultati correnti concordano sul disegno previsto; le sei condizioni, le 12.000 repliche e le 360.000 righe sono state riconciliate senza duplicati, e l'analisi separa correttamente i due benchmark e gli stati di identificabilità. Le conclusioni restano limitate allo scenario lognormale favorevole alla MLE e non formulano una superiorità universale.

Le riserve sono la non verificabilità indipendente di `sample_truth`, la discrepanza SHA-256 storica non risolta e l'aggiornamento necessario di alcune descrizioni di stato e del report scientifico precedente. Queste riserve non forniscono evidenza che il contenuto logico corrente differisca dai checkpoint né invalidano l'analisi descrittiva disponibile. L'esecuzione odierna del validator ha segnalato solo le due assunzioni ambientali obsolete (HEAD atteso e versione corrente di `survival`), mentre i controlli sostanziali su struttura e contenuto dei dati sono passati.
