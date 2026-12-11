# Gamma Monte Carlo schema 3: audit esterno e replay

**Stato:** specifica progettuale, non implementata
**Ambito:** conservazione, verifica indipendente e ripresa dei run Gamma
**Vincolo infrastrutturale:** il repository GitHub non è un archivio dei risultati Monte Carlo

## 1. Scopo e decisioni architetturali

Questa specifica definisce il payload necessario a verificare statistiche e risultati Gamma Monte Carlo senza conservare grandi artefatti nel repository. Il campione latente è conservato una sola volta per replica; i dati osservati e gli input dei metodi sono ricostruibili deterministicamente; i risultati completi, i checkpoint e l’audit restano fuori Git.

Decisioni consolidate per la progettazione:

1. La censura è `latent_value < loq`; la rilevazione è `latent_value >= loq`. L’uguaglianza al LOQ è rilevata.
2. Media, mediana, SD campionaria e CV sono ricalcolati da dati conservati, non verificati soltanto tra loro.
3. La disponibilità numerica, lo stato del metodo, la convergenza e l’idoneità dell’estimand sono rappresentati separatamente.
4. Gli errori Reverse-KM hanno ambito strutturato, mai dedotto dal testo del messaggio.
5. Campioni, audit e risultati dettagliati sono archiviati esternamente al repository. La root viene richiesta esplicitamente e controllata contro la root Git canonica.
6. La persistenza a blocchi da 10 repliche dello stesso scenario è l’ipotesi iniziale da benchmarkare, non una scelta definitiva.
7. SHA-256 verifica la corrispondenza con un digest registrato, non autenticità o verità scientifica.

## 2. Disegno e convenzioni scientifiche

Il disegno approvato ha sei scenari, due LOQ assoluti, numerosità 30, 100 e 500, 2.000 repliche per scenario e sette metodi. La generazione usa `stats::rgamma(n, shape = shape, scale = scale)`; la censura avviene dopo la generazione del campione completo. Per ogni replica i metodi ricevono lo stesso campione osservato.

La regola da applicare in tutto lo schema è:

```r
censored <- latent_value < loq
detected <- latent_value >= loq
```

Il caso di uguaglianza è rilevato. Nel codice condiviso attuale `validate_observed_data()` rifiuta però rilevati con valore `<= loq`, mentre il generatore usa `< loq` per censurare. Il caso esatto di uguaglianza è quindi una discrepanza potenziale tra contratto scientifico e validazione degli input dei metodi. Schema 3 deve mantenere la convenzione scientifica sopra e la futura implementazione dovrà testare e risolvere la discrepanza nel passaggio agli adapter, senza riclassificare silenziosamente l’osservazione.

Per Reverse-KM, l’implementazione corrente salta il calcolo quando `p <= p_observed`; dunque `p = p_observed` è non stimabile nel campione. Il protocollo definisce teoricamente identificabile soltanto `p > p_theoretical`; quindi `p = p_theoretical` è teoricamente non identificabile. La precedenza è: identificabilità teorica, stimabilità campionaria, quindi output/errori del package. Resta richiesto un test futuro mirato ai bordi e al comportamento di NADA; non si assume altro oltre alla regola esplicita nel codice e nel protocollo.

## 3. Schema dati proposto

Il contenitore logico di run ha un manifest esterno e un indice esterno dei blocchi. Ogni blocco contiene risultati e audit delle stesse repliche. Il formato di serializzazione può essere RDS versione esplicita, ma il digest logico usa una codifica canonica indipendente dai byte RDS.

### 3.1 Tabelle e campi

| Tabella/campo | Tipo R | Livello | Obbligo | Significato e controlli |
|---|---|---|---|---|
| `manifest_schema_version` | integer | run | sì | Versione del manifest; proposta `3L`. |
| `checkpoint_schema_version` | integer | run/blocco | sì | Versione del contratto checkpoint; proposta `3L`. |
| `audit_schema_version` | integer | audit | sì | Versione delle tabelle di audit; proposta `1L`. |
| `results_schema_version` | integer | risultati | sì | Versione dei risultati normalizzati; proposta `3L`. |
| `block_schema_version` | integer | blocco | sì | Versione del contenitore fisico dei blocchi; proposta `1L`. |
| `run_id` | character | run | sì | Identificatore logico ottenuto dalla signature canonica. |
| `seed`, `sample_size`, `replicate_id`, `replicate_seed`, `scenario_index` | integer | run/replica | sì | Seed e indici interi; seed replica verificato dalla regola prespecificata. |
| `R_version`, `RNGkind`, `RNGversion` | character | run | sì | Ambiente necessario al replay. |
| `distribution`, `shape`, `scale` | character, double, double | run | sì | Specificazione Gamma shape-scale; parametri positivi, finiti e confrontati col protocollo. |
| `loq_name`, `loq`, `p_theoretical` | character, double, double | replica | sì | LOQ e probabilità teorica conservati una sola volta per replica; `pgamma(loq, shape, scale)` ricalcolato. Il riferimento alle osservazioni avviene tramite `replicate_id`. |
| `n_censored`, `p_observed` | integer, double | replica | sì | Derivati dai flag osservati; `p_observed = n_censored / sample_size`. |
| `package_versions` | named character | run | sì | Versioni R, NADA, NADA2, survival, data.table, openssl e altre dipendenze usate. |
| `source_sha256` | named character | run | sì | Hash dei sorgenti rilevanti e del generatore; impronta, non autenticazione. |
| `observation_id` | integer | osservazione | sì | Posizione originale 1…n, univoca e completa. |
| `latent_value` | double | osservazione latente | sì | Valore Gamma pre-censura, salvato una sola volta; finito e non negativo. |
| `replicate_id`, `observation_id` | integer, integer | osservazione | sì | Chiave esterna alla replica più posizione originale 1…n; unica e completa entro replica. |
| `censored` | logical | osservazione | sì | Deve essere uguale a `latent_value < loq` usando il solo `loq` della replica collegata. |
| `observed_value` | double | osservazione | sì | Misura rilevata; `NA_real_` per censurati; se rilevata deve corrispondere al latente. |
| `estimand` | character | benchmark/risultato | sì | Momento o quantile prespecificato. |
| `sample_truth`, `population_target` | double | benchmark | sì | Benchmark salvati e ricalcolati dal latente e dalla configurazione. |
| `method`, `input_rule`, `n_input`, `n_analysis` | character, character, integer, integer | metodo | sì | Metodo, regola versionata, numerosità presentata e analizzata. |
| `estimate` | double | metodo/estimand | sì | Valore numerico restituito; missing solo con stato/diagnostica compatibili. |
| `estimate_available` | logical | metodo/estimand | sì | Indica se un valore numerico finito è stato restituito; non afferma convergenza o validità. |
| `estimate_status` | character | metodo | sì | Stato globale del metodo esistente, mantenendone il significato. |
| `estimand_status` | character | estimand | sì | Stato dell’estimand, incluso il solo nuovo valore proposto `mathematically_undefined`. |
| `reason_code` | character | estimand | condizionale | Motivo codificato, almeno `insufficient_n` o `zero_mean`; non dipende dal testo libero. |
| `fit_id` | character | fit/diagnostica | condizionale | Identificatore stabile del fit, condiviso da output e diagnostica collegati. |
| `diagnostic_id`, `severity`, `error_scope` | integer, character, character | diagnostica | condizionali | ID univoco; `warning/error/info`; ambito `method` o `estimand`. |
| `estimand` in diagnostica | character | diagnostica | condizionale | Obbligatorio se `error_scope="estimand"`, altrimenti `NA`. |
| `code`, `message` | character | diagnostica | condizionali | Codice stabile ove disponibile e testo preservato solo come descrizione. |
| `modeled_value` | double | output ROS/osservazione | condizionale | Output ROS associato all’ID originale; mapping senza riordinamento implicito. |
| `meanlog`, `sdlog`, `converged`, `convergence_code` | double, double, logical, character | fit MLE | condizionali | Parametri e diagnostica; convergenza separata dalla disponibilità numerica. |
| `probability`, `quantile_value` | double | Reverse-KM/estimand | condizionali | Probabilità richiesta e valore grezzo restituito dal fit collegato. |
| `replicate_id`, `replicate_logical_sha256` | integer, character | integrità | sì | Digest canonico del payload logico di una replica; ID interi esatti e hash esadecimale a 64 caratteri. |
| `block_logical_sha256`, `block_file_sha256` | character, character | integrità/blocco | sì | Digest dei contenuti canonici del blocco e SHA-256 dei byte del file serializzato, rispettivamente. |
| `index_logical_sha256`, `index_file_sha256` | character, character | integrità/indice | sì | Digest canonico dell’indice e digest dei byte dell’indice serializzato. |
| `manifest_file_sha256` | character | integrità/manifest | sì, nel receipt | Digest dei byte del manifest serializzato; registrato in `CURRENT`/receipt esterno, non nel manifest stesso. |

Chiavi primarie logiche: `(scenario_id, replicate_id)` per replica; aggiunta di `observation_id` per campioni; `estimand` per benchmark; `(method, estimand)` per risultati; `diagnostic_id` per diagnostica. Nei blocchi lo scenario può essere nel livello contenitore, ma deve comunque partecipare al digest e alla chiave logica.

Ordinamento canonico: scenario, replica, osservazione; risultati per replica, ordine prespecificato dei metodi e ordine semantico degli estimand; diagnostica per replica, metodo, scope, estimand e ID. Duplicati, righe mancanti, riferimenti senza parent e tipi incoerenti sono rifiutati.

Missing consentiti sono `NA` tipizzati quando giustificati dallo stato. `NaN` e `Inf` sono rifiutati in campioni e stime; la mancata disponibilità si codifica con `NA`, non con valori non finiti.

### 3.2 Campione e valori derivati

`latent_sample` contiene un solo valore per osservazione. `replicate_metadata` contiene un solo `loq` per replica. `observed_sample` contiene `replicate_id`, `observation_id`, il flag e il valore rilevato; i censurati hanno `observed_value=NA`. Il limite LOQ di ciascuna osservazione si ricava con una join su `replicate_id`, non si ripete in una colonna `censoring_limit` per tutte le righe.

La relazione deve essere verificabile: ogni osservazione deve riferirsi a una e una sola replica; ogni replica deve avere un solo LOQ finito e positivo; il validatore applica quel LOQ a tutti i suoi latenti e controlla `censored == (latent_value < loq)`. Il conteggio censurato viene ricostruito e confrontato con i metadati. Una rappresentazione esplicita con un vettore LOQ ripetuto per osservazione è solo un’alternativa tecnica: non è la forma persistita preferita e costa un double per osservazione.

Gli input effettivamente richiesti dai metodi sono ricostruiti da `observed_sample` più una `input_rule` versionata. L’indice dell’osservazione può essere rappresentato dalla posizione del vettore nel formato compatto, purché l’ordinamento sia normativo e verificato; nelle tabelle lunghe l’ID è esplicito e associato alla replica.

I benchmark includono mean, median, SD e CV del campione latente, oltre ai quantili campionari usati per Reverse-KM. I target di popolazione sono ricalcolati dalla configurazione Gamma approvata. Il validatore confronta benchmark salvati e ricalcolati.

## 4. Contratto dei sette metodi

| Metodo | Conservare | Ricostruibile | Controllo indipendente e limite |
|---|---|---|---|
| Complete Case | Input comune e `input_rule="uncensored_only"` | Maschera e vettore rilevato | Ricalcolare n, mean, median, SD, CV. |
| Zero | Input comune e regola `censored -> 0` | Vettore trasformato | Verificare ogni valore e ricalcolare statistiche; niente copia del vettore. |
| LOQ/2 | Input comune e regola `censored -> loq/2` | Vettore trasformato | Come sopra, includendo il LOQ della replica. |
| LOQ | Input comune e regola `censored -> loq` | Vettore trasformato | Come sopra; imputazione non etichettata come osservazione. |
| ROS log | Input censurato, `forwardT="log"`, `reverseT="exp"`, versioni, argomenti, parametri, warning e modeled values con ID | Fit e valori modeled | Ricalcolare statistiche dai modeled values e rifare ROS. Il solo ricalcolo dai modeled values non verifica il fit ROS. |
| MLE lognormale | Input censurato, LOQ, `dist="lognormal"`, `conf.int`, argomenti effettivi, versioni, parametri, convergenza e diagnostica | Momenti dai parametri | Ricalcolare `lognormal_moments()` e rifare `cenmle`. Parametri finiti non provano convergenza. |
| Reverse-KM | Input, LOQ, probabilità, fit ID, quantili, status ed error scope | Soglie e stati derivati, quando applicabili | Rifare `cenfit`/quantili nell’ambiente fissato; distinguere errori globali e quantilici per scope, non per messaggio. |

Gli oggetti R complessi dei package non sono l’unica fonte di audit. Si preferiscono campi primitivi, argomenti effettivi, versioni e input rigiocabili. Un oggetto fit serializzato può essere un allegato diagnostico facoltativo.

## 5. Stati, convergenza e diagnostica

R02 ammette per lo stato globale del metodo `success`, `partial`, `non_identifiable`, `non_converged`, `not_applicable`, `failed` e `not_implemented`. Questi significati non vengono ridefiniti.

R05 può riportare `non_converged` e conservare parametri e stime finite. Schema 3 non deve forzare tali valori a `NA` né trattare automaticamente `non_converged` come sinonimo di stima numericamente assente. Conserva separatamente:

- `estimate_available=TRUE` se il valore è finito;
- `estimate_status="non_converged"` per l’esito del fit;
- `converged=FALSE` e la diagnostica associata;
- eleggibilità all’analisi, derivata dall’analizzatore secondo una policy prespecificata, distinta dalla disponibilità.

Una stima finita da fit non convergente resta nel payload con `estimate_available=TRUE`; la non-convergenza non la cancella né la converte in `NA`. `estimate_status` conserva lo stato globale restituito dal metodo e `converged` la diagnostica effettiva del fit. La disponibilità numerica non equivale a validità statistica o eleggibilità.

`analysis_eligible` è preferibilmente un campo derivato nell’analizzatore, non un campo del payload grezzo: dipende da una policy analitica separata e versionabile. L’analizzatore registra `analysis_policy_id` e l’impronta della specifica applicata nei propri metadati. La policy deve essere prespecificata prima del run definitivo; questa progettazione non decide se una stima non convergente possa entrare in qualche analisi di sensibilità. In assenza di una policy approvata, le stime restano conservate ma non vengono dichiarate eleggibili. `failed` con valori assenti, errore computazionale, non-identificabilità e non-convergenza restano casi distinti.

Per i momenti semplici, `success` con quattro statistiche finite è il caso ordinario; Complete Case con un solo dato utilizzabile è `partial`; senza dati utilizzabili è `not_applicable`. Per il CV di un vettore tutto zero la formula `SD/mean` è matematicamente non definita. Propongo il minimo cambiamento di aggiungere `estimand_status="mathematically_undefined"` solo in questo caso, con `estimate=NA_real_`, `estimate_available=FALSE`, `reason_code="zero_mean"` e metodo ancora `success`. Non è `not_returned`, `not_estimable_in_sample`, `computational_failure` o `failed`. R02 non enumera stati di estimand, quindi non richiede modifica per questo solo valore; R15, R16 e R17 dovranno validarlo, conservarlo e non contarne il CV come fallimento computazionale.

Gli errori/warning sono righe in `method_diagnostics`. Un errore globale usa `error_scope="method"` e `fit_id`; un errore specifico usa `error_scope="estimand"`, `fit_id` e l’estimand. Il messaggio non determina scope. In caso di `cenfit` fallito si registra un diagnostico globale e lo si collega ai quantili del fit; non si duplica la stringa per inferire la globalità. Una chiamata quantile fallita riceve invece diagnostica specifica.

## 6. Verifica scientifica, replay e integrità

### Livello 1 — Integrità strutturale

Controlla versioni, tipi, campi, cardinalità, chiavi, ID, copertura, ordinamento canonico e la catena dei digest per replica, blocco, file, indice e manifest. Dimostra che i contenuti corrispondono ai digest collegati, non che siano autentici o scientificamente veri.

### Livello 2 — Coerenza scientifica interna

Dal latente ricostruisce censura e dati osservati; controlla LOQ, conteggi, proporzioni, benchmark e chiavi. Per i metodi semplici ricostruisce input e statistiche.

Per ogni vettore utilizzabile `z`:

- numerosità `n = length(z)`;
- media `mean(z)`;
- mediana `stats::median(z)`;
- SD campionaria `stats::sd(z)`, denominatore `n-1`;
- CV `stats::sd(z) / mean(z)` se `n >= 2`, SD e media finite e media diversa da zero.

La disponibilità e lo stato delle quattro statistiche descrittive sono distinti come segue. `estimate_available` descrive solo la presenza del valore numerico; `reason_code` spiega l’assenza e non sostituisce lo stato.

| Condizione del vettore | Mean | Median | SD campionaria | CV | Stato/metodo e reason code |
|---|---|---|---|---|---|
| `n=0` | non disponibile | non disponibile | non disponibile | non disponibile | Stato globale Complete Case `not_applicable`; tutte le statistiche sono assenti per `reason_code="insufficient_n"`. |
| `n=1`, valore non nullo | disponibile | disponibile | non disponibile | non disponibile | Stato globale Complete Case `partial`; SD/CV non disponibili per `reason_code="insufficient_n"`. |
| `n=1`, valore zero | disponibile (=0) | disponibile (=0) | non disponibile | non disponibile | Come `n=1`; per il CV si applica `insufficient_n` perché la SD campionaria non è definita. La media nulla da sola non rende computabile una SD a `n=1`. |
| `n>=2`, media non nulla | disponibile | disponibile | disponibile | disponibile (`SD/mean`) | Stato ordinario del metodo; se SD=0 e media positiva, CV=0. |
| `n>=2`, media zero, vettore non tutto zero | disponibile (=0) | disponibile | disponibile | non definito | CV `mathematically_undefined`, `estimate=NA_real_`, `estimate_available=FALSE`, `reason_code="zero_mean"`. |
| `n>=2`, vettore tutto zero | disponibile (=0) | disponibile (=0) | disponibile (=0) | non definito | Metodo semplice `success`; solo CV `mathematically_undefined`, `reason_code="zero_mean"`. È un caso particolare di media nulla, non un errore computazionale. |

Per `n=0` e `n=1` si mantiene il significato degli stati globali esistenti: `not_applicable` e `partial`. Non si usa `not_returned` per una statistica che il metodo non può definire per numerosità; `computational_failure` è riservato a un errore effettivo di calcolo. In questo schema `mathematically_undefined` è l’unico nuovo stato di estimand proposto. Le tolleranze assolute/relative devono essere prespecificate; non si aggiunge epsilon alla formula.

### Livello 3 — Replay del generatore

Conservare e usare seed master e replica, scenario, parametri Gamma, sorgente/versione del generatore, versione R, `RNGkind()`, `RNGversion()` e ordine delle chiamate RNG. Per replay esatto, ripristinare RNGversion/RNGkind nello stesso ordine del runner, applicare il seed e rigenerare il campione. Confrontare il latente rigenerato con quello conservato, poi censura e osservazioni. La modalità esatta è garantibile solo nell’ambiente fissato; tra ambienti diversi un confronto numerico entro tolleranza non è prova di identità bit a bit.

### Livello 4 — Replay dei metodi

- ROS: rifare il fit NADA2 dagli stessi input e argomenti, confrontando coefficienti e modeled values con mapping originale.
- MLE: rifare `NADA::cenmle` con distribuzione, argomenti e versioni registrate; confrontare parametri, convergenza e diagnostica, quindi ricalcolare i momenti.
- Reverse-KM: rifare il fit globale e i quantili eleggibili; confrontare output, stati e diagnostica specifica.

L’ambiente differente può cambiare package, default o precisione. Gli argomenti effettivi vanno conservati; i default non registrati non sono una base affidabile di replay. Se un metodo usa RNG, registrare lo stato RNG all’ingresso del metodo.

SHA-256 non autentica la provenienza. Se payload e digest vengono alterati insieme, i digest da soli non lo rilevano. Il replay può scoprire modifiche rispetto a configurazione e sorgenti assunti fidati, ma manifest e repository locale non sono trust anchor indipendenti. La firma digitale resta un’estensione facoltativa, non un requisito.

## 7. Collocazione esterna e sicurezza dei percorsi

Per pilot e run di produzione la root artefatti è richiesta mediante argomento esplicito o `GAMMA_MC_ARTIFACT_ROOT`; in assenza di valore il runner deve fermarsi, senza fallback a `results/`. I test possono usare root temporanee fuori dal repository.

Prima di scrivere:

1. determinare la root Git e canonizzarla;
2. espandere `~`, risolvere i symlink e canonizzare la root artefatti esistente;
3. se parti del percorso non esistono, controllare l’antenato esistente canonico e tutti i componenti residui prima di crearli;
4. rifiutare una root uguale o contenuta nella root repository, con controllo dei confini di directory e non con semplice prefisso testuale;
5. ripetere il controllo dopo la creazione della directory e registrare soltanto path relativi/logici nei manifest condivisibili.

Il controllo deve respingere alias via symlink che puntino dentro il repository. Un `.gitignore` non è una misura di sicurezza sufficiente.

Nel repository restano codice, runner, validator, analyzer, test sintetici piccoli, protocollo, documentazione, report sintetici e una ricevuta leggera facoltativa. Sono esclusi campioni latenti/osservati completi, audit, checkpoint, risultati completi e archivi compressi equivalenti. Non si usano Git LFS o GitHub Releases come archivio predefinito.

## 8. Persistenza a blocchi, atomicità e resume

Ipotesi iniziale: **10 repliche consecutive dello stesso scenario per blocco**, da verificare con benchmark. Ogni blocco contiene metadati/configurazione di scenario, intervallo e ID replica, audit latente/osservato, benchmark, audit metodi, output ROS, risultati, diagnostica, digest logico per replica, digest logico del blocco e digest del file serializzato.

La catena dei digest è definita senza riferimenti circolari:

1. `replicate_logical_sha256` copre tutti i valori canonici della replica, escluso il campo digest stesso.
2. `block_logical_sha256` copre metadati del blocco e digest per replica in ordine canonico; l’indice registra inoltre `block_file_sha256`, calcolato sui byte RDS effettivi.
3. `index_logical_sha256` copre la lista canonica dei blocchi. Ogni entry contiene identificatore, scenario, range/count delle repliche, percorso relativo, byte del file, digest logico del blocco e digest del file. `index_file_sha256` copre i byte serializzati dell’indice.
4. Il manifest contiene percorso/versione dell’indice e i suoi digest logico e file. Il digest dei byte del manifest, `manifest_file_sha256`, è conservato nel piccolo receipt/commit pointer `CURRENT`, non nel manifest stesso.
5. `CURRENT` indica generazione, percorsi relativi e SHA-256 di manifest e indice. Le sue generazioni precedenti restano immutabili; l’eventuale ricevuta nel repository può conservare un riferimento leggero alla generazione pubblicata.

I digest logici sono calcolati da valori tipizzati e ordinati, indipendentemente dalla serializzazione. I digest file rilevano invece corruzione o sostituzione dei byte RDS. Entrambi sono necessari: l’uno non sostituisce l’altro.

Procedura di commit del blocco:

1. serializzare il blocco in un file temporaneo nella stessa filesystem della destinazione;
2. rileggere il temporaneo e validare schema, semantica, digest per replica e digest del blocco;
3. rinominare atomicamente al nome definitivo, senza sovrascrivere un blocco già committato;
4. scrivere una nuova generazione immutabile dell’indice con ID, range, path relativo, dimensione e digest logici/file;
5. scrivere una nuova generazione immutabile del manifest che riferisce i digest dell’indice;
6. rileggere e verificare la generazione, poi aggiornare `CURRENT` con rename atomico: questo aggiornamento è il punto di commit della generazione.

L’indice della generazione indicata da `CURRENT` definisce i blocchi committati. Un blocco finale non referenziato dall’indice è orfano: non si cancella. Al resume viene validato integralmente; solo se schema, signature, range, digest per replica, digest logico e digest file combaciano con le repliche attese può essere adottato creando una nuova generazione e registrando l’evento di recovery. Un orfano malformato, sovrapposto o incompatibile causa arresto. File temporanei incompleti non sono completati e possono essere ignorati/ricalcolati senza toccare blocchi committati.

Ordine del preflight read-only al resume: (1) verificare il digest file di `CURRENT` rispetto alla ricevuta fidata disponibile, se presente; (2) verificare i digest file di manifest e indice indicati; (3) confrontare digest indice canonico e digest file con i valori nel manifest e in `CURRENT`; (4) per ciascun blocco verificare prima il digest file, poi deserializzare, ricalcolare digest logico di blocco e record e verificare chiavi/range/copertura; (5) verificare la coerenza dei risultati aggregati esistenti coi risultati dei blocchi. Soltanto dopo un preflight completo si può pubblicare una nuova generazione.

Un digest blocco/logico o file non coerente, un indice che non coincide col manifest/`CURRENT`, o una generazione manifest non coerente con `CURRENT` interrompe il resume senza modificare manifest, indice, blocchi committati o risultati aggregati. Un blocco riferito ma mancante ha lo stesso esito. Un blocco non referenziato segue la regola di orphan recovery sopra. Se la verifica non è recuperabile, gli artefatti restano intatti per diagnosi manuale.

I risultati e l’audit di una replica restano nello stesso blocco. A finalizzazione, l’aggregato dei risultati viene ricostruito in temporaneo, confrontato coi blocchi e pubblicato solo dopo la verifica della generazione attiva; audit e blocchi restano conservati. La politica di retention non deve cancellare automaticamente l’audit.

## 9. Backup e distribuzione

La root esterna locale è una copia di lavoro, non un backup. Strategia semplice per una persona: conservare il run nella root esterna, copiare l’intera directory e l’indice su un secondo disco fisico separato, verificare gli hash della copia e mantenere una copia scollegata quando non viene aggiornata. Non si prescrive un servizio cloud a pagamento.

La ricevuta nel repository può includere run ID, configurazione, schema, versioni, dimensioni, stato e digest dell’indice/run, ma non path personali assoluti o dati per replica. La pubblicazione dei risultati può consistere in report e tabelle aggregate sintetiche; la distribuzione dei dati completi si gestisce separatamente dalla storia Git.

## 10. Dimensionamento quantitativo

Il definitivo comprende sei scenari, 2.000 repliche ciascuno, 12.000 repliche complessive e:

`(30 + 100 + 500) × 2 LOQ × 2.000 = 2.520.000 osservazioni`.

Sono 2.520.000 valori latenti; l’audit osservato ha al massimo 2.520.000 righe; ROS può produrre al massimo 2.520.000 modeled values. Ogni replica ha 30 righe di risultato (24 estimand momentali e 6 Reverse-KM), per **360.000 righe** complessive.

| Contenuto | Byte teorici |
|---|---:|
| 2.520.000 double latenti | 20.160.000 (20,16 MB) |
| 2.520.000 double osservati, `NA` per censurati | 20.160.000 (20,16 MB) |
| massimo 2.520.000 double modeled ROS | 20.160.000 (20,16 MB) |
| un double LOQ per ciascuna delle 12.000 repliche | 96.000 (0,096 MB) |
| totale tre vettori double | **60.480.000 (60,48 MB)** |
| ID integer espliciti per tutte e tre le tabelle | 30.240.000 (30,24 MB) aggiuntivi |
| flag logical censura in R | circa 10.080.000 (10,08 MB) |

Il LOQ è già presente nei metadati della replica e non si memorizza una colonna `censoring_limit` per osservazione. L’audit usa `replicate_id` per associare ogni osservazione al suo unico LOQ e verifica la join. Il nucleo dei tre vettori double, LOQ per replica, ID espliciti e flag di censura è quindi circa **100.896.000 byte (100,896 MB)**, prima di benchmark, risultati, diagnostica, indici e overhead R. I vettori trasformati per Complete Case e sostituzioni non si duplicano.

Come alternativa tecnica, salvare un `censoring_limit` double per ogni osservazione aggiungerebbe 20.160.000 byte (20,16 MB) rispetto all’assenza di tale vettore, cioè 20.064.000 byte (20,064 MB) in più rispetto ai 96.000 byte dei LOQ una volta per replica. Non è la rappresentazione proposta.

Stima operativa grezza del payload non compresso completo: **circa 150–250 MB per run**, da verificare per layout e classi effettive; la rimozione del LOQ duplicato rende esplicito il risparmio teorico sopra, ma non cambia l’ordine di grandezza di questa stima. Budget esterno provvisorio per un run serializzato: **0,2–0,3 GB**, non derivato da un rapporto di compressione garantito. Un secondo run completo richiede spazio addizionale dello stesso ordine; per due run riservare provvisoriamente 0,4–0,6 GB, oltre allo spazio di backup.

Non esiste ancora una misura empirica RDS schema 3 e non si assume un fattore di compressione. Il benchmark futuro userà fixture rappresentative temporanee per n=30/100/500 e misurerà dimensione serializzata, tempo di scrittura/lettura, memoria, validazione e costo di ripresa. Questi risultati sostituiranno le stime operative.

## 11. Versionamento e compatibilità

Versioni proposte: manifest 3, checkpoint logico 3, audit 1, risultati 3, contenitore blocco 1. La compatibilità deve essere esplicita; un resume tra versioni incompatibili è rifiutato.

Il pilot attuale è legacy: i checkpoint letti contengono `signature`, `scenario_id`, `results`, `saved_at_utc`, senza schema versionato o record hashes; il manifest non espone versioni di schema; l’aggregato ha 3.600 righe e 32 colonne. Può restare leggibile per analisi descrittiva nei limiti del payload, ma non può essere promosso a audit completo e non viene migrato né sovrascritto. Il pilot nuovo deve usare un run ID e una directory esterna distinti.

R16 e R17 dovranno diventare consapevoli dello schema 3: controllare i blocchi/audit, ricalcolare le statistiche e distinguere risultati legacy non auditabili. L’analizzatore deve usare la policy di eleggibilità prespecificata e non confondere stima finita con fit convergente. Non sono stati eseguiti in questa attività.

## 12. Piano dei test futuri

- **Unitari:** statistiche latenti; Complete Case; zero, LOQ/2, LOQ; casi n=0/1; CV zero/non definito; trasformazioni e ID.
- **Metodi:** ROS modeled values e corrispondenza ID; MLE parametri, non-convergenza con stime finite e replay; Reverse-KM quantili, equality boundaries, `error_scope`, `fit_id` e diagnostica.
- **Integrità:** digest valido, mismatch, payload semantico alterato con digest ricalcolato, alterazione latente, chiavi duplicate/mancanti e riordinate.
- **Replay:** generatore con seed/config/RNG; ripetizione ROS, MLE e Reverse-KM nel medesimo ambiente e confronto tollerato in ambiente compatibile alternativo.
- **Resume/atomicità:** blocchi validi, incompleti e orfani; crash simulato tra rename del blocco e aggiornamento indice; hash degli artefatti prima/dopo resume rifiutato.
- **Percorsi:** root esterna valida, root nel repository, path con componenti non esistenti, symlink verso il repository e temporary root test.
- **Performance:** serializzazione RDS, lettura, RAM, validazione e resume a dimensioni rappresentative.

Fixture e benchmark saranno generati solo in directory temporanee esterne al repository. Nessun RDS del pilot o campione reale va incluso nei test versionati.

## 13. Rischi e limiti

- SHA-256 non è firma né autenticazione; il digest può essere ricalcolato dopo una modifica.
- Replay dipende da R, RNG, sorgenti e package; versioni future possono differire numericamente.
- Manifest e sorgenti nel medesimo repository non sono una trust anchor indipendente.
- MLE non convergente può produrre numeri finiti: disponibilità, convergenza e policy di uso devono restare ortogonali.
- ROS/MLE/Reverse-KM richiedono replay del fit per verificare l’algoritmo, non solo il ricalcolo di statistiche sui risultati.
- Il caso `latent == loq` è definito come rilevato ma non è coerente con il controllo input attuale che richiede `value > loq`; risoluzione e test sono necessari nell’implementazione.
- La dimensione RDS e la dimensione definitiva dei blocchi non sono ancora misurate.
- Il contenuto latente richiede protezione e backup adeguati; la root esterna non deve essere confusa con un backup.

## 14. Fasi di implementazione

1. Congelare la specifica e le decisioni aperte.
2. Implementare la configurazione root esterna e i controlli canonici/symlink.
3. Definire schema e serializer, digest per replica e blocco.
4. Implementare replay del generatore e confronto col latente.
5. Implementare ricostruzione e test delle statistiche semplici.
6. Implementare audit e replay ROS e MLE, inclusa non-convergenza con valori finiti.
7. Implementare audit Reverse-KM con scope strutturato e test dei bordi.
8. Implementare blocchi atomici, indice, orphan recovery, preflight e resume.
9. Eseguire benchmark RDS solo su fixture temporanee e fissare dimensione blocco/budget.
10. Aggiornare R16/R17 e i consumer di stato.
11. Eseguire test unitari, integrazione, replay, persistenza e performance.
12. Preparare un pilot nuovo in directory esterna separata, solo con autorizzazione successiva.
13. Sottoporre il pilot e l’implementazione a revisione indipendente.
14. Richiedere autorizzazione separata prima di qualsiasi run definitivo.

## 15. Decisioni ancora da approvare

Prima di implementare servono decisioni esplicite su:

1. adozione del solo stato di estimand aggiuntivo `mathematically_undefined` e aggiornamento di R15/R16/R17;
2. gestione del caso osservato esattamente al LOQ negli adapter e nella validazione condivisa;
3. root esterna operativa, parametro/env var e policy quando non configurata;
4. dimensione definitiva dei blocchi (10 repliche è solo ipotesi iniziale);
5. tolleranze numeriche per statistiche e replay;
6. versioni R/package da fissare e argomenti dei fit da rendere espliciti;
7. conservazione degli stati RNG per eventuali metodi stocastici;
8. regola di recovery automatica dei blocchi orfani validi;
9. formato e contenuto della ricevuta leggera eventualmente versionata nel repository;
10. politica di backup e retention dell’audit esterno.

Nessuna di queste decisioni autorizza un run. L’implementazione, il nuovo pilot e il run definitivo richiedono passaggi e approvazioni successive.
