# Benchmark

![vue d'ensemble](benchmark/overview.png)

## Protocole

| | |
|---|---|
| Machine | 2 cœurs x86-64, 7 Go de RAM, **sans GPU** (sralign tourne donc sur CPU) ; tous les outils avec 2 threads |
| Référence | génome simulé de 20 Mb (4 chromosomes, ~5 % de répétitions divergentes à 2 %, répétitions en tandem, trous de N) |
| Reads | 100 pb, substitutions ~0,5 % modulées par la qualité, indels 0,02 %, fragments de 300 ± 30 pb ; 25 k à 800 k reads (SE) ou paires (PE) ; position d'origine encodée dans le nom (`scripts/simulate.py`) |
| « SRA / ENA » | serveur HTTP local bridé à **20 Mo/s** au total (`bench/throttled_server.py`), qui sert les mêmes reads en FASTQ.gz (format ENA, lu par sralign) et en vrai fichier `.sra` (construit avec `latf-load` + `kar` de sra-tools 3.4.1) |
| Versions | bowtie2 2.5.5, bwa 0.7.19, minimap2 2.31, sra-tools 3.4.1, samtools 1.25 (bioconda), sralign 0.2.0 |
| Mesures | temps réel total (téléchargement compris) ; pic de RAM = somme des RSS de l'arbre de processus, échantillonnée toutes les 50 ms ; pic de disque = taille max du répertoire de travail (téléchargements + FASTQ + BAM, index exclus) ; **accuracy** = fraction des reads dont l'alignement primaire est sur le bon chromosome et le bon brin, à ±20 pb de la vérité ; **précision MAPQ≥10** = fraction correcte parmi les alignements de MAPQ ≥ 10 (`scripts/evaluate.py`) |

Pipelines comparés (sortie : BAM non trié dans tous les cas) :

- **sralign** : `sralign align -1 URL_1.fastq.gz -2 URL_2.fastq.gz` (lecture et alignement en continu).
- **fasterq-dump + bowtie2 / bwa / minimap2** : récupération du `.sra` dans le répertoire temporaire de fasterq-dump, puis `fasterq-dump --split-3` vers des FASTQ, puis `bowtie2`, `bwa mem` ou `minimap2 -ax sr`, puis `samtools view -b`.
- **wget + fasterq-dump + bowtie2 / bwa / minimap2** : même chose, mais le `.sra` est téléchargé explicitement et gardé jusqu'à la fin (comme `prefetch`).

> Note : dans ce bac à sable, fasterq-dump n'a pas accès au réseau NCBI. Son téléchargement interne est donc émulé par un `curl` du `.sra` vers son répertoire temporaire, supprimé dès que les FASTQ sont écrits. C'est la seule différence avec la variante `wget` : les deux familles ne diffèrent que par l'espace disque.

## Résultats (800 k paires, 188 Mo de FASTQ.gz)

| pipeline | temps | RAM pic | disque pic | accuracy | précision MAPQ≥10 |
|---|---:|---:|---:|---:|---:|
| **sralign 0.2** | **16,9 s** | **359 Mo** | **204 Mo** (le BAM seul) | 97,93 % | 99,999 % |
| fasterq-dump + minimap2 | 22,9 s | 758 Mo | 639 Mo | 97,92 % | 99,996 % |
| wget + fasterq-dump + minimap2 | 23,4 s | 757 Mo | 722 Mo | 97,92 % | 99,996 % |
| fasterq-dump + bwa | 54,0 s | 374 Mo | 591 Mo | 97,93 % | 99,997 % |
| wget + fasterq-dump + bwa | 47,0 s | 374 Mo | 721 Mo | 97,93 % | 99,997 % |
| fasterq-dump + bowtie2 | 87,2 s | 377 Mo | 590 Mo | 97,93 % | 100,000 % |
| wget + fasterq-dump + bowtie2 | 86,0 s | 375 Mo | 720 Mo | 97,93 % | 100,000 % |

En single-end (800 k reads, 89 Mo) : sralign 7,9 s, minimap2 11,2 à 11,5 s, bwa et bowtie2 23,6 à 24,7 s.

Toutes les tailles sont dans [benchmark/results_table.md](benchmark/results_table.md) ; les données brutes sont dans [benchmark/results.jsonl](benchmark/results.jsonl).

**À retenir**

- **Temps** : sralign est le plus rapide partout sauf sur le plus petit jeu paired-end (25 k paires : 1,3 s contre 1,0 s pour fasterq-dump + minimap2). À 800 k, il est 1,4 fois plus rapide que fasterq-dump + minimap2 (en SE comme en PE), 3 fois plus rapide que bwa et 3 à 5 fois plus rapide que bowtie2. À 800 k paires, le seul téléchargement de 188 Mo à 20 Mo/s prend déjà ~9,4 s : sralign est presque limité par le réseau, parce que téléchargement et alignement se recouvrent.
- **Disque** : sralign n'écrit que le BAM, soit environ 3 à 3,5 fois moins au pic que tous les autres pipelines, à toutes les tailles.
- **RAM** : 130 à 360 Mo, plafonnée par les canaux bornés. minimap2 monte à 760 Mo sur les plus gros jeux de données.
- **Accuracy** : sralign 0.2 est au niveau de bowtie2 (à ±0,05 point près) et un peu au-dessus de minimap2 en single-end. Sa précision à MAPQ ≥ 10 est meilleure que celles de minimap2 et de bwa.

### Choix de l'algorithme : aligneurs seuls (400 k reads, sans téléchargement, 2 threads)

| aligneur | SE | PE |
|---|---:|---:|
| bowtie2 | 11,2 s | 38,7 s |
| bwa mem | 10,5 s | 19,9 s |
| minimap2 -ax sr | 3,2 s | 7,1 s |
| sralign 0.1 (index FM façon bowtie2) | 8,1 s | 16,4 s |
| sralign 0.2 (façon minimap2) | 3,7 s | 7,6 s |

minimap2 étant nettement le plus rapide, sralign 0.2 reprend son schéma *seed-chain-extend* (voir [ALGORITHM.md](ALGORITHM.md)). L'aligneur seul de sralign reste ~10 % plus lent que minimap2 (3,7 s contre 3,2 s en SE). C'est le recouvrement du téléchargement avec l'alignement et l'absence de passage par le disque qui le placent en tête sur la chaîne complète.

## Limites de ce benchmark

- Génome de 20 Mb : sur un génome humain, l'index FM ne tient plus dans le cache et la recherche de graines coûte plus cher pour tous les outils. Les rapports de temps peuvent changer.
- Réseau émulé à 20 Mo/s en local ; la vraie SRA/ENA a d'autres latences et débits.
- Sans GPU : l'accélération CUDA n'est pas mesurée ici. Son noyau est validé fonctionnellement par émulation (`tests/gpu_parity.rs`).
- Une seule répétition par point (`--repeats N` pour moyenner).

## Reproduire / lancer sur de vraies données

```bash
pip install matplotlib pysam psutil numpy      # + bowtie2, bwa, samtools, sra-tools dans le PATH
python bench/run_benchmark.py --workdir /tmp/bench --sizes 25000,50000,100000,200000,400000,800000 --threads 8
python bench/plot.py /tmp/bench/results.jsonl -o docs/benchmark

# vrais runs SRA (fasterq-dump interroge NCBI, wget télécharge le .sra depuis le bucket ODP, sralign lit l'ENA)
python bench/run_benchmark.py --workdir /tmp/bench_real --reference GRCh38.fa --real SRR390728:pe SRR1553607:pe --threads 16
```
