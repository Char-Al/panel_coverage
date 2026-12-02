# panel-coverage

Pipeline Python pour construire les BED d'un panel de gènes à partir du GTF RefSeq
(GRCh38 / GCF_000001405.40) et identifier les variants ClinVar pathogènes situés
dans les gènes du panel mais **non couverts** par le design CDS±flank.

Les dépendances scientifiques externes (`grep`, `awk`, `bedtools`, `groupBy`) sont
remplacées par du code Python natif de la bibliothèque standard : aucune installation
tierce n'est nécessaire.

## Structure du projet

```
panel_coverage/
├── panel_coverage/          # le code du projet
│   ├── interval.py          # opérations BED : merge, subtract, index de chevauchement
│   ├── gtf.py               # lecture du GTF, filtre par liste de gènes
│   ├── assembly.py          # rapport d'assemblage : accessions RefSeq <-> chromosomes
│   ├── clinvar.py           # lecture VCF ClinVar (.gz ok), filtre patho/étoiles
│   ├── pipeline.py          # orchestration + écriture des sorties
│   └── cli.py               # interface en ligne de commande
├── inputs/                  # VOS données téléchargées (jamais committées)
├── examples/                # petit jeu de données synthétique pour tester
├── tests/                   # tests unitaires et de bout en bout
└── pyproject.toml
```

## Données d'entrée (à télécharger dans `inputs/`)

| Fichier | Source |
|---|---|
| `panels.genelist` | votre liste de gènes (1 gène par ligne, nomenclature officielle) |
| `genomic.gtf` | https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/ (décompresser le dossier `ncbi_dataset`) |
| `GRCh38_latest_assembly_report.txt` | https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers/GRCh38_latest_assembly_report.txt |
| `clinvar.vcf.gz` | https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/ |

Ces fichiers sont des **entrées** : le code ne les modifie pas et fonctionne avec
n'importe quel panel ou assemblage.

## Utilisation

Sans installation (depuis la racine du projet) :

```bash
python -m panel_coverage run \
    --genelist  inputs/panels.genelist \
    --gtf       inputs/ncbi_dataset/ncbi_dataset/data/GCF_000001405.40/genomic.gtf \
    --assembly-report inputs/GRCh38_latest_assembly_report.txt \
    --clinvar   inputs/clinvar.vcf.gz \
    --outdir    results
```

Ou étape par étape :

```bash
python -m panel_coverage panel  --genelist inputs/panels.genelist --gtf inputs/.../genomic.gtf \
    --assembly-report inputs/GRCh38_latest_assembly_report.txt --outdir results
python -m panel_coverage clinvar --clinvar inputs/clinvar.vcf.gz --panel-dir results
```

Options utiles : `--flank 50` (bases autour des features), `--features CDS,start_codon,stop_codon`
(champs `feature` du GTF à retenir ; défaut : `CDS` ; plusieurs valeurs possibles ; vide = tous),
`--min-stars 2`, `--no-likely-pathogenic`, `--min-size`/`--max-size` (taille des altérations ClinVar
en pb, voir ci-dessous), `--pad` (padding autour des positions ClinVar, voir ci-dessous),
`--ucsc-names` (chromosomes `chr1` au lieu de `1`), `--transcript-prefix NM_,NR_`.

Test rapide sans données réelles :

```bash
python -m panel_coverage run \
    --genelist examples/panels.genelist \
    --gtf examples/genomic.gtf \
    --assembly-report examples/GRCh38_latest_assembly_report.txt \
    --clinvar examples/clinvar.vcf \
    --outdir /tmp/demo_results
```

Tests :

```bash
python -m unittest discover tests -v
```

## Correspondance avec votre pipeline shell

| Sortie | Ancien fichier shell |
|---|---|
| `results/panels.gtf` | `refseq.panels.gtf` |
| `results/panels.bed` | `panels.bed` (gènes entiers, chromosomes renommés) |
| `results/panels.features_flank50.bed` | `panels.CDS+-50.bed` (1 intervalle par enregistrement du GTF, nommé `GENE-transcrit-feature-exon`) |
| `results/panels.notcovered.bed` | `panels.notcovered.bed` |
| `results/panels.notcovered.clinvar.patho.vcf` | `panels.notcovered.clinvar.patho.vcf` |
| `results/panels.clinvar.bed` | `panels.CDS+-50.clinvar.bed` |
| `results/panels.report.tsv` | nouvelle : récapitulatif gène/variant/signification/étoiles |
| `results/panels.missing_genes.txt` | nouvelle : gènes du panel introuvables dans le GTF |
| `results/panels.genes_without_features.txt` | nouvelle : gènes du panel sans transcript retenu pour les features choisies |

## Points de comportement

- Tailles en sortie : chaque exécution affiche dans les logs la taille en bp du
  panel initial (features±flank), des ajouts ClinVar (net, chevauchements avec le
  panel déduits) et du BED final.

- Features±flank : `--features` choisit les valeurs du champ `feature` du GTF à
  retenir (défaut : `CDS` ; plusieurs valeurs séparées par des virgules, ex.
  `CDS,start_codon,stop_codon` ; `--features ""` = tous les features). Chaque
  enregistrement produit un intervalle `start-flank`, `end+flank` nommé
  `GENE-transcrit-feature-exon_number` (ex. `BRCA1-NM_007294.4-CDS-1`), limité
  aux transcripts `--transcript-prefix` sur les chromosomes `--chrom-prefix`.
  Le flank est appliqué exactement (±N bp, 0-based half-open).
- Fusion anti-doublons : les intervalles features chevauchants ou contigus sont
  fusionnés (sémantique `bedtools merge -c 4 -o collapse`, implémentée en Python
  pur, sans dépendance BEDTools) et leurs noms sont concaténés, triés et
  dédupliqués, séparés par des virgules. Exemple avec `--features CDS,exon` :
  `17  43044244  43044350  BRCA1-NM_007294.4-CDS-1,BRCA1-NM_007294.4-exon-1`.
- Non couvert : `panels.notcovered.bed` = intervalles des gènes (features `gene`)
  moins les intervalles features fusionnés. Contrairement à l'ancien `groupBy`
  (1 intervalle min→max par transcript), les introns entre CDS sont maintenant
  considérés comme non couverts : c'est plus précis pour identifier les positions
  ClinVar réellement hors design.
- Chromosomes : les BED sont écrits avec les noms du rapport d'assemblage
  (colonne `Sequence-Name`, ex. `17`). ClinVar utilise les accessions `NC_...` :
  la conversion est faite en interne (plus besoin de renommer à la main, et
  l'intersection ClinVar/non-couvert ne peut plus échouer silencieusement).
- Taille des altérations ClinVar : les options `--min-size` et `--max-size` (en pb)
  filtrent les variants selon la taille de l'altération, définie comme
  `max(longueur de REF, longueur d'ALT)` ; pour les ALT symboliques (`<DUP>`,
  `<DEL>`...), la valeur absolue de `SVLEN` est utilisée quand elle est présente.
  Exemples : `--max-size 50` pour du short read (exclut les variants > 50 pb),
  `--min-size 2000` pour ne garder que les grands réarrangements (shallow WGS).
- Padding ClinVar : `--pad N` étend chaque position ClinVar de N bases de part
  et d'autre, à la fois pour le test de chevauchement avec `panels.notcovered.bed`
  (un variant proche du bord du design est alors signalé) et pour l'intervalle
  écrit dans `panels.clinvar.bed` (la zone à séquencer inclut le padding).
- BED final fusionné : avec `--merge-final`, les intervalles features + ClinVar
  (padding inclus) du `panels.clinvar.bed` sont fusionnés (sémantique
  `bedtools merge -c 4 -o collapse`) et leurs noms concaténés, ex.
  `BRCA1-NM_007294.4-CDS-2,Clinvar:rsX` quand un variant padded touche un CDS.
  Sans cette option, features et ClinVar restent sur des lignes distinctes.
- Filtrage ClinVar : `CLNSIG` contient `Pathogenic` et/ou `Likely_pathogenic`
  (les entrées `Conflicting...` sont exclues) et le nombre d'étoiles est déduit
  du champ `CLNREVSTAT` (textuel dans le VCF officiel) via la table officielle :
  `no_assertion_provided`/`no_assertion_criteria_provided` = 0★,
  `criteria_provided,_single_submitter` = 1★,
  `criteria_provided,_multiple_submitters,_no_conflicts` = 2★,
  `reviewed_by_expert_panel` = 3★, `practice_guideline` = 4★. En cas de statuts
  multiples (séparés par `|`), c'est le maximum qui est retenu. Les `★` littéraux,
  si présents, restent supportés en repli.
- Les gènes de la liste absents du GTF sont signalés (`panels.missing_genes.txt`).
