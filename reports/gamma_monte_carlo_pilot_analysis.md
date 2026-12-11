# Pilot Monte Carlo Gamma — riepilogo descrittivo di validazione

Data: 8 dicembre 2026. Run type: pilot. Seed master: `20261208L`.

Questo rapporto descrive esclusivamente il pilot di 20 repliche per scenario (120 campioni totali). Non produce confronti definitivi, ranking o conclusioni inferenziali. Inferenza e bootstrap sono disabilitati.

**Nota di disegno:** questo pilot storico usa le soglie assolute della fase lognormale (`LOQ_from_LN_q10` e `LOQ_from_LN_q40`). Il protocollo Gamma corrente usa invece i quantili Gamma q0.10 e q0.40. Il pilot resta conservato come prova preliminare end-to-end, ma non è direttamente confrontabile con il disegno corrente; i risultati numerici riportati sotto non sono stati ricalcolati o modificati.

## Configurazione

Generatore: Gamma shape-scale con shape `0.5819767069`, scale `2.8329677996`. La MLE resta lognormale e ROS resta log-ROS.

File aggregato: 3600 righe; sei scenari; sette metodi; chiavi uniche.

## Censura osservata

Le frequenze sono risultati campionari e non sono forzate ai target teorici Gamma.

| Scenario | n | LOQ | LOQ value | Gamma p | Repliche | Media osservata | SD | Min | Max |
|---|---|---|---|---|---|---|---|---|---|
| n30_LOQ_from_LN_q10 | 30 | LOQ_from_LN_q10 | 0.27761 | 0.28006 | 20 | 0.28500 | 0.07834 | 0.10000 | 0.40000 |
| n100_LOQ_from_LN_q10 | 100 | LOQ_from_LN_q10 | 0.27761 | 0.28006 | 20 | 0.29050 | 0.05326 | 0.21000 | 0.40000 |
| n500_LOQ_from_LN_q10 | 500 | LOQ_from_LN_q10 | 0.27761 | 0.28006 | 20 | 0.27460 | 0.02535 | 0.23600 | 0.33400 |
| n30_LOQ_from_LN_q40 | 30 | LOQ_from_LN_q40 | 0.77620 | 0.47893 | 20 | 0.47833 | 0.07357 | 0.36667 | 0.63333 |
| n100_LOQ_from_LN_q40 | 100 | LOQ_from_LN_q40 | 0.77620 | 0.47893 | 20 | 0.46700 | 0.05732 | 0.35000 | 0.61000 |
| n500_LOQ_from_LN_q40 | 500 | LOQ_from_LN_q40 | 0.77620 | 0.47893 | 20 | 0.47560 | 0.02625 | 0.41800 | 0.52400 |

## Disponibilità e stati

`Usable` richiede una stima finita con status `success`. Le distribuzioni degli status restano separate dalla semplice disponibilità numerica.

| Scenario | Metodo | Estimand | Attese | Finite | Usabili | Status |
|---|---|---|---|---|---|---|
| n30_LOQ_from_LN_q10 | complete_case | cv | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | complete_case | mean | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | complete_case | median | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | complete_case | sd | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | mle_lognormal | cv | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | mle_lognormal | mean | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | mle_lognormal | median | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | mle_lognormal | sd | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | reverse_km | mean | 20 | 0 | 0 | non_identifiable 20 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.025 | 20 | 0 | 0 | theoretically_non_identifiable 20 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.1 | 20 | 0 | 0 | theoretically_non_identifiable 20 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.5 | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.9 | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.975 | 20 | 0 | 0 | not_returned 20 |
| n30_LOQ_from_LN_q10 | ros_log | cv | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | ros_log | mean | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | ros_log | median | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | ros_log | sd | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | substitute_loq | cv | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | substitute_loq | mean | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | substitute_loq | median | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | substitute_loq | sd | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | cv | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | mean | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | median | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | sd | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | substitute_zero | cv | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | substitute_zero | mean | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | substitute_zero | median | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q10 | substitute_zero | sd | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | complete_case | cv | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | complete_case | mean | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | complete_case | median | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | complete_case | sd | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | mle_lognormal | cv | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | mle_lognormal | mean | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | mle_lognormal | median | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | mle_lognormal | sd | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | reverse_km | mean | 20 | 0 | 0 | non_identifiable 20 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.025 | 20 | 0 | 0 | theoretically_non_identifiable 20 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.1 | 20 | 0 | 0 | theoretically_non_identifiable 20 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.5 | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.9 | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.975 | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | ros_log | cv | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | ros_log | mean | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | ros_log | median | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | ros_log | sd | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | substitute_loq | cv | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | substitute_loq | mean | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | substitute_loq | median | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | substitute_loq | sd | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | cv | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | mean | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | median | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | sd | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | substitute_zero | cv | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | substitute_zero | mean | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | substitute_zero | median | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q10 | substitute_zero | sd | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | complete_case | cv | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | complete_case | mean | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | complete_case | median | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | complete_case | sd | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | mle_lognormal | cv | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | mle_lognormal | mean | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | mle_lognormal | median | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | mle_lognormal | sd | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | reverse_km | mean | 20 | 0 | 0 | non_identifiable 20 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.025 | 20 | 0 | 0 | theoretically_non_identifiable 20 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.1 | 20 | 0 | 0 | theoretically_non_identifiable 20 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.5 | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.9 | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.975 | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | ros_log | cv | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | ros_log | mean | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | ros_log | median | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | ros_log | sd | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | substitute_loq | cv | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | substitute_loq | mean | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | substitute_loq | median | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | substitute_loq | sd | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | cv | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | mean | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | median | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | sd | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | substitute_zero | cv | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | substitute_zero | mean | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | substitute_zero | median | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q10 | substitute_zero | sd | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | complete_case | cv | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | complete_case | mean | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | complete_case | median | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | complete_case | sd | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | mle_lognormal | cv | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | mle_lognormal | mean | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | mle_lognormal | median | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | mle_lognormal | sd | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | reverse_km | mean | 20 | 0 | 0 | non_identifiable 20 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.025 | 20 | 0 | 0 | theoretically_non_identifiable 20 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.1 | 20 | 0 | 0 | theoretically_non_identifiable 20 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.5 | 20 | 9 | 9 | not_estimable_in_sample 11; success 9 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.9 | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.975 | 20 | 0 | 0 | not_returned 20 |
| n30_LOQ_from_LN_q40 | ros_log | cv | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | ros_log | mean | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | ros_log | median | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | ros_log | sd | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | substitute_loq | cv | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | substitute_loq | mean | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | substitute_loq | median | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | substitute_loq | sd | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | cv | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | mean | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | median | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | sd | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | substitute_zero | cv | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | substitute_zero | mean | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | substitute_zero | median | 20 | 20 | 20 | success 20 |
| n30_LOQ_from_LN_q40 | substitute_zero | sd | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | complete_case | cv | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | complete_case | mean | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | complete_case | median | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | complete_case | sd | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | mle_lognormal | cv | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | mle_lognormal | mean | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | mle_lognormal | median | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | mle_lognormal | sd | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | reverse_km | mean | 20 | 0 | 0 | non_identifiable 20 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.025 | 20 | 0 | 0 | theoretically_non_identifiable 20 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.1 | 20 | 0 | 0 | theoretically_non_identifiable 20 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.5 | 20 | 16 | 16 | success 16; not_estimable_in_sample 4 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.9 | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.975 | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | ros_log | cv | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | ros_log | mean | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | ros_log | median | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | ros_log | sd | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | substitute_loq | cv | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | substitute_loq | mean | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | substitute_loq | median | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | substitute_loq | sd | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | cv | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | mean | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | median | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | sd | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | substitute_zero | cv | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | substitute_zero | mean | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | substitute_zero | median | 20 | 20 | 20 | success 20 |
| n100_LOQ_from_LN_q40 | substitute_zero | sd | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | complete_case | cv | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | complete_case | mean | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | complete_case | median | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | complete_case | sd | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | mle_lognormal | cv | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | mle_lognormal | mean | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | mle_lognormal | median | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | mle_lognormal | sd | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | reverse_km | mean | 20 | 0 | 0 | non_identifiable 20 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.025 | 20 | 0 | 0 | theoretically_non_identifiable 20 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.1 | 20 | 0 | 0 | theoretically_non_identifiable 20 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.5 | 20 | 15 | 15 | success 15; not_estimable_in_sample 5 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.9 | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.975 | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | ros_log | cv | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | ros_log | mean | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | ros_log | median | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | ros_log | sd | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | substitute_loq | cv | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | substitute_loq | mean | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | substitute_loq | median | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | substitute_loq | sd | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | cv | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | mean | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | median | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | sd | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | substitute_zero | cv | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | substitute_zero | mean | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | substitute_zero | median | 20 | 20 | 20 | success 20 |
| n500_LOQ_from_LN_q40 | substitute_zero | sd | 20 | 20 | 20 | success 20 |

### Reverse Kaplan–Meier

| Scenario | Estimand | Status | Conteggio |
|---|---|---|---|
| n30_LOQ_from_LN_q10 | mean | non_identifiable | 20 |
| n30_LOQ_from_LN_q10 | q0.025 | theoretically_non_identifiable | 20 |
| n30_LOQ_from_LN_q10 | q0.1 | theoretically_non_identifiable | 20 |
| n30_LOQ_from_LN_q10 | q0.5 | success | 20 |
| n30_LOQ_from_LN_q10 | q0.9 | success | 20 |
| n30_LOQ_from_LN_q10 | q0.975 | not_returned | 20 |
| n100_LOQ_from_LN_q10 | mean | non_identifiable | 20 |
| n100_LOQ_from_LN_q10 | q0.025 | theoretically_non_identifiable | 20 |
| n100_LOQ_from_LN_q10 | q0.1 | theoretically_non_identifiable | 20 |
| n100_LOQ_from_LN_q10 | q0.5 | success | 20 |
| n100_LOQ_from_LN_q10 | q0.9 | success | 20 |
| n100_LOQ_from_LN_q10 | q0.975 | success | 20 |
| n500_LOQ_from_LN_q10 | mean | non_identifiable | 20 |
| n500_LOQ_from_LN_q10 | q0.025 | theoretically_non_identifiable | 20 |
| n500_LOQ_from_LN_q10 | q0.1 | theoretically_non_identifiable | 20 |
| n500_LOQ_from_LN_q10 | q0.5 | success | 20 |
| n500_LOQ_from_LN_q10 | q0.9 | success | 20 |
| n500_LOQ_from_LN_q10 | q0.975 | success | 20 |
| n30_LOQ_from_LN_q40 | mean | non_identifiable | 20 |
| n30_LOQ_from_LN_q40 | q0.025 | theoretically_non_identifiable | 20 |
| n30_LOQ_from_LN_q40 | q0.1 | theoretically_non_identifiable | 20 |
| n30_LOQ_from_LN_q40 | q0.5 | not_estimable_in_sample | 11 |
| n30_LOQ_from_LN_q40 | q0.9 | success | 20 |
| n30_LOQ_from_LN_q40 | q0.975 | not_returned | 20 |
| n30_LOQ_from_LN_q40 | q0.5 | success | 9 |
| n100_LOQ_from_LN_q40 | mean | non_identifiable | 20 |
| n100_LOQ_from_LN_q40 | q0.025 | theoretically_non_identifiable | 20 |
| n100_LOQ_from_LN_q40 | q0.1 | theoretically_non_identifiable | 20 |
| n100_LOQ_from_LN_q40 | q0.5 | success | 16 |
| n100_LOQ_from_LN_q40 | q0.9 | success | 20 |
| n100_LOQ_from_LN_q40 | q0.975 | success | 20 |
| n100_LOQ_from_LN_q40 | q0.5 | not_estimable_in_sample | 4 |
| n500_LOQ_from_LN_q40 | mean | non_identifiable | 20 |
| n500_LOQ_from_LN_q40 | q0.025 | theoretically_non_identifiable | 20 |
| n500_LOQ_from_LN_q40 | q0.1 | theoretically_non_identifiable | 20 |
| n500_LOQ_from_LN_q40 | q0.5 | success | 15 |
| n500_LOQ_from_LN_q40 | q0.9 | success | 20 |
| n500_LOQ_from_LN_q40 | q0.975 | success | 20 |
| n500_LOQ_from_LN_q40 | q0.5 | not_estimable_in_sample | 5 |

## Limiti

Il pilot verifica il flusso end-to-end, la disponibilità e gli stati dei metodi sotto il disegno Gamma specificato. La dimensione ridotta non consente conclusioni comparative definitive. I valori latenti non sono inclusi nei file aggregati; `sample_truth` resta quindi non ricostruibile indipendentemente dai risultati archiviati.

Il run definitivo da 2.000 repliche per scenario non è stato eseguito. È richiesta una successiva autorizzazione esplicita.

