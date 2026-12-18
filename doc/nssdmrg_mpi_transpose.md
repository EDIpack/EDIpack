# nssDMRG | Ridurre le trasposizioni MPI nel prodotto Hψ

## Richiesta per la prossima discussione

Partiamo dal prodotto Hψ nel DMRG a blocchi di nssDMRG. Prima di
scrivere codice, verifichiamo se possiamo accumulare i contributi
trasposti per settore di destinazione e fare una sola trasposizione
di ritorno per settore. Confrontiamo costo, memoria e complessità
delle varianti lazy e cache. Vorrei iniziare dal caso lazy a singolo
vettore e preservare la versione attuale come riferimento numerico.

La proposta nasce lavorando a EDIpack nella branch
`aamaricc-new_mpi-superc`. Lì sono state implementate le contrazioni
con due trasposizioni per termine. La riduzione descritta qui è una
proposta da validare in nssDMRG. Nessuno speedup è stato misurato.

## Dove guardare

Checkout `$HOME/projects_src/nssDMRG`, HEAD osservato `4af89a3`.
Ricontrollare le routine se la branch è cambiata.

- `src/DMRG_SUPERBLOCK.f90` per dimensioni, offset e gruppi attivi.
- `src/DMRG_GLOBAL.f90`, `vector_transpose_MPI` per packing,
  MPI_Alltoallv, unpacking e misure dei volumi.
- `src/DMRG_SUPERBLOCK_HxV.f90`, `spMatVec_MPI_cache_main` e
  `spMatVec_MPI_lazy_main` per i due percorsi. Nel primo le
  contrazioni sono esplicite nel ciclo. Nel secondo passano per
  `apply_AxB_MPI_direct`. Verificare anche `spMatMat_MPI_lazy_main`
  e `apply_AxB_MPI_direct_block` prima di estendere a più vettori.

## Convenzioni e identità

In nssDMRG l'indice destro è veloce. In EDIpack è veloce il sinistro.
Qui adottiamo solo la convenzione nssDMRG. In un settore sorgente s
scriviamo X_s di forma R_s × L_s, distribuito per colonne. Un rank
possiede R_s × mpiDls(s) elementi. Nel layout trasposto possiede
L_s × mpiDrs(s) elementi.

Per ogni termine diretto s → d, con coefficienti e segni già inclusi,
A ha forma L_d × L_s e B ha forma R_d × R_s. Vale

$$
(A \otimes B)\,\mathrm{vec}(X_s)
=\mathrm{vec}(B X_s A^T).
$$

La trasposizione MPI è semplice anche in aritmetica complessa.
L'aggiunto degli operatori è gestito separatamente dai fattori
passati alla contrazione. Non coniugare di nuovo i coefficienti.

Oggi Hright X_d è locale. Per Hleft si trasporta X_d, si applica
Hleft e si torna al layout originale. Per ciascun termine si forma
C = B X_s, si trasporta C, si calcola A C^T e si torna al layout
originale. La linearità consente di calcolare invece

$$
Z_d=H_{L,d}X_d^T+
\sum_{t:s\to d} A_t (B_t X_s)^T,
\qquad
Y_d=H_{R,d}X_d+Z_d^T.
$$

Ogni addendo di Z_d ha forma locale L_d × mpiDrs(d), anche se le
sorgenti hanno dimensioni diverse. C ha forma locale R_d × mpiDls(s)
e C trasposta ha forma L_s × mpiDrs(d). La prima trasposizione usa il
gruppo attivo più grande fra s e d. Il ritorno usa mpiSBCOMM(d).

## Il punto delicato sono gli aggiunti

Nel percorso lazy la chiamata con (k,q,0) legge q e scrive k.
La chiamata con (k,q,1) riceve i fattori aggiunti, legge k e scrive q.
Nel percorso cache controllare isHconjg(it,k) e i relativi offset.
Il settore esterno k non coincide sempre con la destinazione.

Accumulare tutto nell'Hvt del ciclo k produrrebbe risultati errati.
Trattare ciascuna direzione una volta sola. Conservare anche i termini
diagonali k=q, le regole di selezione e gli eventuali canali anomali.

## Prima variante da discutere

Mantenere l'ordine corrente di generazione degli operatori lazy e
usare un accumulatore trasposto per tutti i settori locali. Costruire
offset trasposti con somme prefisse di Dls(d) * mpiDrs(d).
La dimensione locale totale trasposta può differire da Nloc.

1. Azzerare Hv e Z una sola volta per applicazione.
2. Eseguire i contributi locali e le prime trasposizioni come oggi.
   Sommare Hleft X^T nella fetta di Z della destinazione.
3. Per ogni termine e verso determinare s,d, costruire B X_s e
   trasporlo. Accumulare A C^T nella fetta di Z_d senza azzerarla.
4. Dopo tutti i contributi, attraversare d in ordine identico sui rank.
   Trasporre Z_d una volta e sommare il risultato in Hv.

Il costo addizionale di Z sul rank p è la somma di L_d mpiDrs(d)
scalari, al netto dei temporanei sostituiti. Riutilizzare i buffer.
L'alternativa con un accumulatore per una sola destinazione richiede
di raggruppare prima i termini entranti, inclusi gli aggiunti.
Valutare una lista di indici e versi che preservi la costruzione lazy
senza memorizzare tutte le matrici. Confrontare il picco di memoria
e il costo di ricostruire gli operatori.

## Costo atteso e criteri di verifica

Con S settori e T termini diretti effettivamente applicati, contando
entrambi i versi e assumendo il passaggio Hleft per ogni settore,
le trasposizioni logiche passano da 2S+2T a 2S+T per vettore.
Per destinazione si risparmiano T_d ritorni di dimensione L_d R_d.
Il traffico inter-rank effettivo esclude gli scambi con se stessi.
Contare separatamente gruppi a un rank, rank nulli e percorsi saltati.
Il rapporto fra chiamate non predice da solo il tempo totale.

- Confrontare vecchio e nuovo Hψ sugli stessi vettori deterministici
  e, per sistemi piccoli, con un riferimento seriale indipendente.
  Provare matrici rettangolari, k=q, più sorgenti verso d, aggiunti,
  spin e fermioni, reale e complesso, 1, 2, 3, 4 e 8 rank.
- Includere colonne vuote, gruppi differenti e MPI_COMM_NULL.
  Nessun rank può saltare una collettiva solo perché non invia dati.
- Controllare errore relativo L2, errore massimo ed hermiticità,
  prevedendo differenze di arrotondamento per il nuovo ordine di somma.
  Ripetere con vettore nullo per rilevare accumuli residui.
- A parità di build, stati tenuti, thread e mappatura MPI, misurare
  dopo riscaldamento il massimo sui rank del tempo Hψ, tempo locale,
  packing, Alltoallv, unpacking, byte e memoria di picco. Verificare
  i contatori esistenti prima di aggiungerli.
- Concludere con energia, residuo e numero di iterazioni del solver.
  Tenere distinto il futuro confronto EDIpack con MPI_ALLGATHERV.
