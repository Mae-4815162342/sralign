# sralign

**Télécharger et aligner en même temps.** `sralign` lit les reads directement depuis la SRA/ENA (ou n'importe quelle URL / fichier FASTQ) et les aligne au fil de l'eau sur un génome de référence, par batch, sans jamais écrire de FASTQ sur le disque. Seul le BAM final occupe de la place.

- Aligneur écrit en **Rust**, algorithme repris de **minimap2**, le plus rapide des trois aligneurs comparés (bowtie2, bwa, minimap2 ; voir [docs/ALGORITHM.md](docs/ALGORITHM.md)) : index de minimizers, chaînage des ancres, puis extension par DP bandée à gaps affines, avec les scores, les presets et le modèle de MAPQ de bowtie2
- Étape d'extension accélérée par **CUDA** (noyau compilé à l'exécution par NVRTC) avec retour automatique sur CPU s'il n'y a pas de GPU
- Gestion **single-end** et **paired-end** : en paired-end, R1 et R2 sont décompressés par deux threads et lus en parallèle, batch par batch, pour que le mate *i* de R1 soit toujours aligné avec le mate *i* de R2. Ensuite viennent l'appariement concordant (`--fr/--rf/--ff`, `-I/-X`) et le rattrapage du mate manquant (*mate rescue*)
- Installable avec **pip**, utilisable en **CLI** ou depuis **Python**

```
                ┌──────────── thread lecteur ────────────┐   ┌─ pool de threads (+GPU) ─┐   ┌──── thread écrivain ────┐
ENA HTTPS ─────►│ gzip → FASTQ  R1 ─┐                    │   │ minimizers + chaînage    │   │ encodage BAM            │
(ou fastq-dump  │                   ├─ batch apparié ────┼──►│ extension DP (CUDA/CPU)  ├──►│ compression BGZF        ├──► out.bam
 --stdout)      │ gzip → FASTQ  R2 ─┘                    │   │ appariement, MAPQ        │   │ en parallèle            │
                └────────────────────────────────────────┘   └──────────────────────────┘   └─────────────────────────┘
                     canaux bornés : la mémoire reste constante quelle que soit la taille du run
```

## Installation

```bash
pip install .            # depuis ce dépôt (Rust ≥ 1.87 requis : https://rustup.rs)
# ou, pour développer :
pip install maturin && maturin develop --release
```

Le support CUDA est toujours compilé : les bibliothèques du pilote NVIDIA (`libcuda`) et NVRTC (`libnvrtc`, fournie avec le CUDA Toolkit ou le paquet pip `nvidia-cuda-nvrtc-cu12`) sont chargées **à l'exécution**. La même roue fonctionne donc avec ou sans GPU. Pour vérifier :

```bash
sralign gpu-info -x genome.sri
```

`sra-tools` (`fastq-dump`) est **facultatif** : par défaut, les reads sont lus en HTTPS depuis l'ENA, qui miroite la SRA.

## Utilisation

### 1. Indexer le génome (une seule fois)

```bash
sralign index GRCh38.fa.gz -o GRCh38.sri          # -k 21 -w 11 par défaut (= minimap2 -x sr)
```

### 2. Aligner directement depuis la SRA

```bash
# un run : le layout single/paired est détecté automatiquement
sralign align -x GRCh38.sri --sra SRR390728 -o SRR390728.bam

# une expérience, un échantillon ou un projet : un BAM par run
sralign align -x GRCh38.sri --sra SRX079566 PRJNA257197 --outdir bams/ -p 16

# tout fusionner dans un seul BAM (un @RG par run)
sralign align -x GRCh38.sri --sra SRX079566 --merge -o SRX079566.bam

# passer par sra-tools au lieu de l'ENA (fastq-dump --stdout, toujours sans fichier intermédiaire)
sralign align -x GRCh38.sri --sra SRR390728 --source sra-tools

# sortie SAM sur stdout, pour trier à la volée
sralign align -x GRCh38.sri --sra SRR390728 -o - | samtools sort -@4 -o SRR390728.sorted.bam
```

Pour voir ce qui sera téléchargé :

```bash
sralign resolve SRX079566
# query      run        layout  reads     bytes      urls
# SRX079566  SRR390728  paired  7178576   ...        https://ftp.sra.ebi.ac.uk/.../SRR390728_1.fastq.gz;..._2.fastq.gz
```

### 3. Fichiers ou URLs FASTQ

```bash
sralign align -x ref.sri -1 R1.fq.gz -2 R2.fq.gz -o sample.bam        # paired
sralign align -x ref.sri -U reads.fq.gz -o sample.bam                 # single
sralign align -x ref.sri -1 https://.../x_1.fastq.gz -2 https://.../x_2.fastq.gz -o x.bam
cat reads.fq | sralign align -x ref.sri -U - -o -                     # stdin → stdout
```

### Options d'alignement (compatibles bowtie2)

| option | défaut | rôle |
|---|---|---|
| `--end-to-end` / `--local` | end-to-end | mode d'alignement |
| `--very-fast`, `--fast`, `--sensitive`, `--very-sensitive` (et `-local`) | `--sensitive` | presets d'effort (`-D`, `--max-occ`, `--max-ext`, `--chain-ratio`) |
| `-D`, `--max-occ`, `--max-ext`, `--chain-ratio` | selon preset | extensions infructueuses tolérées, filtre des minimizers répétés, nombre de chaînes étendues |
| `--score-min`, `--mp`, `--np`, `--rdg`, `--rfg`, `--ma` | bowtie2 | fonction de score |
| `-I/--minins`, `-X/--maxins`, `--fr/--rf/--ff` | 0, 500, `--fr` | contraintes paired-end |
| `--no-mixed`, `--no-discordant`, `--no-unal` | | comme bowtie2 |
| `-p` | tous les cœurs | threads |
| `--gpu auto/on/off` | auto | utilisation du GPU |
| `--batch-size` | 32768 | reads (ou paires) par batch |

Les tags produits sont ceux de bowtie2 : `AS:i`, `XS:i`, `NM:i`, `MD:Z`, `YS:i`, `YT:Z` (UU/CP/DP/UP), plus `RG:Z` pour les runs SRA. Un résumé au format bowtie2 est écrit sur stderr, et `--metrics run.json` produit un rapport JSON.

### API Python

```python
import sralign
sralign.build_index("genome.fa.gz", "genome.sri")
idx = sralign.Index("genome.sri")
for run in sralign.resolve("SRX079566"):
    inp = {"type": "paired", "r1": run["urls"][0], "r2": run["urls"][1], "rg": run["run"]} \
          if run["layout"] == "paired" else {"type": "single", "r1": run["urls"][0], "rg": run["run"]}
    rep = sralign.align(idx, [inp], f"{run['run']}.bam", threads=16, gpu="auto")
    print(rep["summary"])
```

## Algorithme (résumé)

Détails et justification du choix dans [docs/ALGORITHM.md](docs/ALGORITHM.md). En résumé, la recherche des graines et le chaînage viennent de minimap2, l'extension et les scores de bowtie2.

1. **Index** : minimizers (w,k) canoniques de la référence (hash inversible de minimap2), rangés dans une table de hachage par buckets (clés de 32 bits, positions stockées directement), plus la référence en 4 bits. Le fichier est mappé en mémoire (`mmap`). La construction est très rapide (0,6 s pour 20 Mb).
2. **Ancres** : on calcule les minimizers du read, et chaque correspondance dans la table donne une ancre. Les minimizers trop fréquents sont ignorés (`--max-occ`), avec un rattrapage pour les reads entièrement répétés.
3. **Chaînage** : programmation dynamique de minimap2 (coût de gap `0,01·k·|d| + 0,5·log2|d|`). Les chaînes qui atteignent au moins `--chain-ratio` × le meilleur score deviennent des candidats.
4. **Extension** : on essaie d'abord un alignement sans gap sur la diagonale de la chaîne. Il est accepté s'il est prouvé optimal, ce qui évite la DP pour plus de 80 % des reads. Sinon, on lance une DP de Gotoh bandée avec les scores de bowtie2, sur CPU ou GPU (noyau `banded_dp_score`), et on s'arrête après `-D` extensions infructueuses.
5. **Rapport** : MAPQ selon le modèle V2 de bowtie2. En paired-end : paires concordantes, rattrapage du mate manquant (*mate rescue*), paires discordantes.

## Benchmark

`bench/run_benchmark.py` compare sralign à `fasterq-dump + bowtie2`, `fasterq-dump + bwa`, `fasterq-dump + minimap2` et à leurs variantes `wget + fasterq-dump + …`. Pour chaque taille de jeu de données et pour chaque layout, il mesure le temps, le pic de RAM, le pic d'espace disque et l'accuracy. `bench/plot.py` produit les courbes. Résultats et protocole : [docs/BENCHMARK.md](docs/BENCHMARK.md).

![benchmark](docs/benchmark/overview.png)

Sur 800 k paires de reads (génome simulé de 20 Mb, réseau bridé à 20 Mo/s, 2 cœurs, sans GPU), sralign met **17 s**. Les autres pipelines mettent 23 s (fasterq-dump + minimap2), 47 à 54 s (avec bwa) et 86 s (avec bowtie2). Son pic disque est de **204 Mo**, le BAM seul, contre 590 à 720 Mo. Son accuracy est identique à celle de bowtie2.

```bash
pip install matplotlib pysam psutil numpy
# données simulées (vérité terrain), serveur HTTP local bridé jouant le rôle de la SRA/ENA
python bench/run_benchmark.py --workdir /tmp/bench --sizes 25000,50000,100000,200000,400000
# vrais runs (réseau requis ; pas de vérité terrain → accord avec bowtie2)
python bench/run_benchmark.py --workdir /tmp/bench_real --reference GRCh38.fa --real SRR390728:pe SRR1553607:pe
python bench/plot.py /tmp/bench/results.jsonl -o docs/benchmark
```

## Limites connues

- Un seul alignement rapporté par read (pas de `-k`/`-a`), BAM non trié (utiliser `samtools sort`, éventuellement en pipe avec `-o -`).
- Construction de l'index en mémoire : estimée à ~15 Go de RAM pour le génome humain, pour un index de ~7 Go (taille comparable à celui de minimap2). Un index de la v0.1 (index FM) doit être reconstruit.
- Le noyau CUDA est vérifié en CI par émulation sur l'hôte (même source compilée avec g++, résultats comparés bit à bit avec le CPU), mais il n'a pas encore été chronométré sur un vrai GPU. Seules les extensions qui nécessitent une DP (celles qui échouent au chemin rapide) sont déportées sur le GPU ; les minimizers et le chaînage restent sur le CPU.
- `--source ena` dépend de la disponibilité des FASTQ à l'ENA (presque tous les runs SRA publics). Sinon, `--source auto` bascule sur `fastq-dump`.

## Développement

```bash
cargo test --release --features cuda   # tests unitaires + parité du noyau CUDA émulé
maturin develop --release && pytest tests/python
```

Structure :

```
src/            noyau Rust : minimizer.rs, index.rs (table de minimizers), align.rs (ancres/chaînage/extension/pairing/MAPQ), dp.rs (DP bandée),
                source.rs (ENA/HTTP/sra-tools), bam.rs (BAM/BGZF), pipeline.rs, gpu/ (CUDA), python.rs (PyO3)
python/sralign/ paquet Python et CLI
scripts/        simulate.py (génome + reads avec vérité terrain), evaluate.py (accuracy)
bench/          benchmark et graphiques
tests/          tests Rust (émulation GPU) et Python (bout en bout)
```

Licence MIT.
