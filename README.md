# Devoir-2---BVG7003
Ce projet, réalisé dans le cadre du cours BVG-7003, met en œuvre un pipeline entièrement automatisé d'appel de variants à partir de données brutes de séquençage (FASTQ).

## Survol de l'outil et étapes principales
L'outil est un script bash unique, `scripts/variant_calling.sh`, qui enchaîne plusieurs outils bioinformatiques. Les principales étapes du script sont les suivantes :

| Étape | Outil | Action |
|---|---|---|
| 0 | samtools, bwa | Indexation du génome de référence |
| 1 | sabre | Démultiplexage des lectures par barcode |
| 2 | seqtk | Conversion des scores de qualité au format Phred+33 |
| 3 | FastQC, MultiQC | Contrôle de qualité avant nettoyage |
| 4 | cutadapt | Retrait des adaptateurs et filtrage des lectures de faible qualité |
| 5 | FastQC, MultiQC | Contrôle de qualité après nettoyage |
| 6 | bwa, samtools | Alignement sur le génome de référence |
| 7 | samtools | Filtrage des alignements |
| 8 | bcftools | Appel des SNP et des indels (VCF) |
| 9 | bcftools | Filtrage du VCF |
| 10 | SnpEff | Annotation fonctionnelle des variants |

## Installation
### Clonage du dépôt GitHub
```bash
git clone https://github.com/simonboudreaupineault/Devoir-2---BVG7003.git
cd Devoir-2---BVG7003
```

### Reproduction de l'environnement Conda
Conda doit être installé au préalable, par exemple avec [Miniforge](https://github.com/conda-forge/miniforge) ou [Miniconda](https://docs.anaconda.com/miniconda/). L'environnement se crée ensuite à partir du fichier `envs/environment.yml` :

```bash
conda env create -f envs/environment.yml
conda activate devoir2
```
*L'outil sabre et la base de données SnpEff seront téléchargés automatiquement au premier lancement du script.*

### Dépendances et fichiers attendus
- Télécharger le génome de référence (`.fa`) et placer son contenu dans `data/refgenome/`
- Placer les fichiers FASTQ bruts dans `data/raw/`
- Placer les fichiers .txt de barcodes dans `data/barcode/`, un par fichier brut et portant le même nom que le fichier FASTQ brut (ex. `FC20150701_1.fq.gz` → `FC20150701_1.txt`)

*Le jeu de données test est déjà inclus dans le dépôt : `data/raw/FC20150701_1.fq.gz` et `data/barcode/FC20150701_1.txt`. Seul le génome de référence est à ajouter pour lancer le pipeline sur ces données. Pour analyser un autre jeu de données, remplacer ces deux fichiers.*

## Utilisation et exécution du pipeline
Depuis la racine du dépôt, avec l'environnement `devoir2` activé :
```bash
bash scripts/variant_calling.sh
```
## Formats des fichiers
### Entrées
| Fichier | Format |
|---|---|
| `data/raw/*.fq.gz` | FASTQ de lectures simples (single-end), compressé ou non (`.fq`, `.fastq`, `.fq.gz`, `.fastq.gz`). |
| `data/barcode/*.txt` | Une ligne par échantillon : le barcode, un espace, puis le nom du fichier FASTQ de l'échantillon (format de sabre). |
| `data/refgenome/*.fa` | Génome de référence au format FASTA (`.fa`, `.fasta` ou `.fna`), un seul par dossier. |

### Sorties
| Fichier | Format |
|---|---|
| `*.vcf.gz` | VCF compressé (bgzip) et indexé (`.tbi`) : une ligne par variant (chromosome, position, allèle de référence, allèle alternatif, qualité), puis le génotype de chaque échantillon. Dans le VCF annoté, l'effet de chaque variant est ajouté dans le champ `INFO/ANN`. |
| `*.bam` | Alignements triés et indexés (`.bai`), un fichier par échantillon |
| `multiqc_*.html` | Rapports de qualité à ouvrir dans un navigateur |


## Journaux et dépannage
- `logs/pipeline.log` : journal global de l'exécution. Il contient les paramètres utilisés, l'heure de début de chaque étape et, en cas d'arrêt, le message d'erreur.
- `logs/NN_etape/` : journaux détaillés de chaque étape, produits par les outils (un fichier par échantillon pour la plupart des étapes).

En cas d'arrêt, lire la fin de `logs/pipeline.log` pour savoir à quelle étape le pipeline s'est arrêté, puis les journaux de cette étape.

### Erreurs communes

| Message | Cause |
|---|---|
| `ERREUR : outil introuvable : ...` | L'environnement conda `devoir2` n'est pas activé |
| `ERREUR : aucun fichier fastq brut dans ...` | Aucun fichier FASTQ dans `data/raw/` |
| `ERREUR : fichier de barcodes introuvable : ...` | Le fichier de barcodes ne porte pas le même nom que le fichier brut |
| `ERREUR : aucun génome de référence ...` / `ERREUR : plusieurs génomes ...` | `data/refgenome/` doit contenir un seul génome FASTA |

## Résultats
Les sorties sont regroupées dans `results/`, avec un dossier par étape :
- `08_bcftools/variants.vcf.gz` : ensemble des variants appelés (SNP et indels)
- `09_filtre_vcf/variants_filtres.vcf.gz` : variants filtrés
- `10_snpeff/variants_annotes.vcf.gz` : variants filtrés et annotés
- Rapports MultiQC (`multiqc_*.html`) dans `03_preqc/`, `05_postqc/`, `06_bwa/`, `07_filtre/`, `08_bcftools/`, `09_filtre_vcf/` et `10_snpeff/`

### Exemples de sorties sur le jeu de données test
Le dossier `exemples/` contient les sorties obtenues avec le jeu de données test :
- `variants_filtres.vcf.gz` : 226 SNP après filtrage
- `variants_annotes.vcf.gz` : les mêmes SNP annotés par SnpEff
- `pipeline.log` : journal global de l'exécution
- `multiqc_*.html` : rapports de qualité avant et après nettoyage, et statistiques d'alignement

## Wiki
La documentation complète de l'outil se trouve dans le [wiki du projet](https://github.com/simonboudreaupineault/Devoir-2---BVG7003/wiki).
