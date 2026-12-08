# Algorithme de sralign (v0.2)

## Pourquoi minimap2

La v0.1 reprenait bowtie2 : index FM et graines exactes. Pour choisir l'algorithme le plus rapide, les trois aligneurs de référence ont été chronométrés sur les mêmes données. Conditions : 400 000 reads de 100 pb, génome simulé de 20 Mb, 2 threads, alignement seul sans téléchargement.

| aligneur | single-end | paired-end | accuracy SE / PE |
|---|---:|---:|---:|
| bowtie2 2.5.5 | 11,2 s | 38,7 s | 97,26 % / 97,90 % |
| bwa mem 0.7.19 | 10,5 s | 19,9 s | 97,25 % / 97,90 % |
| **minimap2 2.31 `-ax sr`** | **3,2 s** | **7,1 s** | 97,23 % / 97,88 % |
| sralign 0.1 (index FM façon bowtie2) | 8,1 s | 16,4 s | 97,26 % / 97,89 % |
| **sralign 0.2 (façon minimap2)** | **3,7 s** | **7,6 s** | 97,27 % / 97,89 % |

minimap2 est 3 fois plus rapide que bwa et bowtie2 à accuracy égale. L'essentiel de l'écart vient du *seeding*. Avec un index FM, une graine coûte une recherche arrière (un accès mémoire aléatoire par base), puis une marche LF pour retrouver chaque position. Avec les minimizers de minimap2, une graine coûte une seule lecture dans une table de hachage, et les positions sont stockées directement. La v0.2 reprend donc le *seed-chain-extend* de minimap2. Elle garde les scores et le MAPQ de type bowtie2, dont la précision est excellente, et l'extension par DP bandée, accélérable sur GPU.

## 1. Index (`src/minimizer.rs`, `src/index.rs`)

- **Minimizers (w,k)** (Roberts 2004 ; Li 2016). Chaque k-mer est pris sous sa forme canonique : la plus petite des deux valeurs 2 bits, brin direct ou reverse complément. Les k-mers palindromiques sont ignorés. La forme canonique est hachée par la fonction inversible de minimap2 (`hash64`). Dans chaque fenêtre de `w` k-mers consécutifs, on garde celui de plus petit hash, calculé en O(n) avec une file monotone. Les N coupent les k-mers. Par défaut, `k = 21` et `w = 11`, comme `minimap2 -x sr` : environ un minimizer toutes les 6 bases.
- **Table.** Chaque minimizer de la référence est enregistré avec la valeur `position_globale << 1 | brin`, puis tous sont triés par hash (tri parallèle). Les `b` bits de poids fort du hash désignent un bucket ; les bits restants sont stockés en clé 32 bits, triée dans le bucket (8 à 16 clés en moyenne). Un minimizer unique stocke sa position directement dans la valeur ; sinon, la valeur pointe vers une série de positions. Une recherche coûte un accès au répertoire de buckets, une petite recherche binaire et une lecture de la valeur.
- **Référence** en 4 bits par base, en coordonnées chromosomiques (N conservés), pour l'extension. Elle est envoyée telle quelle sur le GPU.
- Fichier unique de sections alignées sur 8 octets, chargé par `mmap`. Construction très rapide : 0,6 s pour 20 Mb.
- Pour le génome humain, par estimation : environ 520 millions de minimizers, un index de ~7 Go (taille comparable à celui de minimap2) et ~15 Go de RAM pendant la construction.

## 2. Ancres et chaînage (`seed_candidates` dans `src/align.rs`)

1. **Minimizers du read.** On calcule ceux du read (brin direct) et on les cherche dans la table, avec un prefetch logiciel en deux étapes. Chaque correspondance donne une **ancre** : brin relatif, position de référence `x`, position `y` dans le read orienté selon ce brin. Les minimizers trop fréquents (`--max-occ`, 1000 en `--sensitive`, comme le `-f 1000` de minimap2) sont ignorés. Si un read ne possède *que* des minimizers trop fréquents, on échantillonne les deux plus rares (*repeat rescue*, comme le second seuil de `-f 1000,5000`).
2. **Chaînage DP de minimap2.** Les ancres sont triées par (brin, x). Pour chaque ancre, on examine au plus `h = 50` prédécesseurs à moins de 2000 pb et de 100 pb de dérive de diagonale :

   `f(i) = max( k , f(j) + min(dx, dy, k) − γ(|dx − dy|) )`, avec `γ(d) = 0,01·k·d + 0,5·log2(d)`.

   Les coûts de gap sont précalculés.
3. **Candidats.** On reconstruit les chaînes par score décroissant, sans réutiliser une ancre. Chaque chaîne qui atteint au moins `--chain-ratio` × le meilleur score (0,3 en `--sensitive`) devient un candidat (brin, chromosome, diagonale médiane). Les candidats sur la même diagonale, à la largeur de bande près, sont fusionnés.

## 3. Extension (`src/dp.rs`, `src/gpu/kernels.cu`)

- **Chemin rapide sans gap.** On aligne d'abord le read sur la diagonale de la chaîne, sans gap. En end-to-end, si la pénalité totale est inférieure au gap le moins cher (5 + 3 = 8), aucun alignement avec gap ne peut faire mieux et la DP est sautée. En local, on n'accepte ce chemin que pour un alignement parfait. En pratique, plus de 80 % des reads l'empruntent.
- **Sinon, DP de Gotoh bandée.** On utilise les scores de bowtie2 :
  - match 0 en end-to-end, +2 en local ;
  - mismatch `2 + ⌊4·min(Q,40)/40⌋` ;
  - N −1 ;
  - gaps −(5 + 3·L) ;
  - `--score-min L,-0.6,-0.6` en end-to-end, `G,20,8` en local ;
  - `--gbar 4`.

  La boucle interne utilise un profil de substitution par ligne et n'a pas de branchement en mode score seul.
- **Arrêt.** On s'arrête après `-D` extensions consécutives qui n'améliorent ni le meilleur ni le second meilleur score.
- **GPU.** Tous les candidats d'un batch qui n'ont pas passé le chemin rapide sont envoyés au noyau `banded_dp_score`, un thread par extension. La référence reste résidente sur le GPU. La parité bit à bit avec le CPU est testée par émulation sur l'hôte (`tests/gpu_parity.rs`).

## 4. MAPQ, paired-end, sortie

- **MAPQ.** Modèle V2 de bowtie2 (meilleur score contre second meilleur, normalisés par `perfect − minsc`).
- **Modèle de librairie.** Sauf si `-I`, `-X` ou `--fr/--rf/--ff` sont donnés, l'orientation (FR, RF ou FF) et la taille de fragment sont estimées sur le premier batch, comme dans bwa mem. On utilise les paires dont les deux mates ont un seul hit, sur le même chromosome. L'orientation retenue est la majoritaire. La plage concordante va de 0 à `Q3 + 3·IQR` pb, sans descendre sous 500 pb (la valeur par défaut de bowtie2). Le modèle est affiché dans le log, puis gardé pour le reste du run.
- **Paired-end.** On garde les 8 meilleurs hits par mate et on cherche les paires concordantes (`--fr/--rf/--ff`, `-I/-X`, pas de *dovetail*). Sans paire concordante, on aligne le mate manquant par DP dans la fenêtre de fragment (*mate rescue*). Le MAPQ de paire est plafonné par le meilleur MAPQ non apparié des deux mates. Les paires discordantes et les mates non appariés sont rapportés comme dans bowtie2 (`YT:Z:CP/DP/UP`).
- **Sortie.** Tags `AS XS NM MD YS YT RG`, BAM en BGZF compressé en parallèle, ou SAM.

## 5. Streaming (`src/source.rs`, `src/pipeline.rs`)

Inchangé depuis la v0.1. Le portail ENA résout n'importe quelle accession en runs, layout et URLs FASTQ.gz. Chaque fichier est lu en HTTPS avec reprise par requête `Range` en cas de coupure, ou via `fastq-dump --stdout`. En paired-end, R1 et R2 sont parsés par deux threads et assemblés dans le même ordre, batch par batch, avec vérification des noms. Les trois étages (lecture, alignement, écriture) sont reliés par des canaux bornés : la RAM est constante et aucun FASTQ n'est écrit sur le disque.
