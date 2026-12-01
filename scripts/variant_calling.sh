#!/bin/bash
set -euo pipefail
shopt -s nullglob

# Variables d'environnement
ROOT=$(cd "$(dirname "$0")/.." && pwd)

# Paramètres du pipeline. Chacun peut être changé sans modifier le script, par exemple :
# Données attendues :
#   RAW_DIR     : un ou plusieurs fichiers fastq bruts (.fq, .fastq, .fq.gz ou .fastq.gz)
#   BARCODE_DIR : un fichier de barcodes par fichier brut, de même nom avec l'extension .txt
#                 (format sabre : une ligne "BARCODE NOM_DU_FICHIER_DE_SORTIE" par échantillon)
#   REF_DIR     : le génome de référence (.fa, .fasta ou .fna) ou, à défaut, son index BWA
RAW_DIR=${RAW_DIR:-$ROOT/data/raw}
BARCODE_DIR=${BARCODE_DIR:-$ROOT/data/barcode}
REF_DIR=${REF_DIR:-$ROOT/data/refgenome}
ADAP=${ADAP:-AGATCGGAA}            # adaptateur 3' retiré par cutadapt
QUAL=${QUAL:-20}                   # qualité minimale des bases en 3' (cutadapt)
MINLEN=${MINLEN:-50}               # longueur minimale des lectures après cutadapt
PLATFORM=$(echo "${PLATFORM:-IONTORRENT}" | tr '[:lower:]' '[:upper:]')  # technologie de séquençage (@RG PL des BAM)
THREADS=${THREADS:-4}
VCF_QUAL=${VCF_QUAL:-30}           # qualité minimale d'un variant (filtrage VCF)
MIN_ALT_READS=${MIN_ALT_READS:-2}  # nombre minimal de lectures (tous échantillons) qui portent l'allèle alternatif
MAX_MISSING=${MAX_MISSING:-0.8}    # proportion maximale de génotypes manquants par variant
MIN_MAF=${MIN_MAF:-0.01}           # fréquence minimale de l'allèle mineur

# Valeurs par défaut qui dépendent de la technologie, comme dans Fast-GBS :
# - Ion Torrent fait beaucoup d'erreurs d'insertion/délétion dans les répétitions d'une même base
#   (homopolymères) : les indels sont retirés au filtrage du VCF, et le seuil de MAPQ est plus bas.
# - Pour les autres technologies (ex. ILLUMINA), on garde les indels et un MAPQ de 20.
if [ "$PLATFORM" = "IONTORRENT" ]; then
    DEFAULT_MAPQ=10
    DEFAULT_KEEP_INDELS=non
else
    DEFAULT_MAPQ=20
    DEFAULT_KEEP_INDELS=oui
fi
MAPQ=${MAPQ:-$DEFAULT_MAPQ}                        # qualité d'alignement minimale (filtrage samtools)
KEEP_INDELS=${KEEP_INDELS:-$DEFAULT_KEEP_INDELS}   # garder les indels dans le VCF filtré (oui/non)
if [ "$KEEP_INDELS" != "oui" ] && [ "$KEEP_INDELS" != "non" ]; then
    echo "KEEP_INDELS doit valoir oui ou non (valeur reçue : $KEEP_INDELS)" >&2
    exit 1
fi
SNPEFF_DB=${SNPEFF_DB:-Glycine_max}           # base SnpEff de l'espèce (liste : snpEff databases)
SNPEFF_DATA=${SNPEFF_DATA:-$ROOT/data/snpeff} # dossier où la base SnpEff est téléchargée
SNPEFF_MEM=${SNPEFF_MEM:-4g}                  # mémoire allouée à SnpEff (Java)

# Outils : le script utilise ceux du PATH. Il faut donc activer l'environnement conda avant de le lancer :
#   conda env create -f envs/environment.yml   (une seule fois)
#   conda activate devoir2
for TOOL in python3 fastqc multiqc cutadapt seqtk bwa samtools bcftools snpEff; do
    if ! command -v "$TOOL" > /dev/null; then
        echo "Outil introuvable : $TOOL (l'environnement conda devoir2 est-il activé ?)" >&2
        exit 1
    fi
done
if ! python3 -c "import numpy" 2> /dev/null; then
    echo "Le module Python numpy est introuvable (l'environnement conda devoir2 est-il activé ?)" >&2
    exit 1
fi

# sabre n'est pas disponible sur conda : s'il n'est pas dans le PATH, on le compile à partir
# de ses sources dans tools/sabre (téléchargées au besoin, à la version utilisée pour le devoir)
SABRE_DIR=$ROOT/tools/sabre
SABRE_COMMIT=039a55e
if command -v sabre > /dev/null; then
    SABRE=$(command -v sabre)
else
    SABRE=$SABRE_DIR/sabre
    if [ ! -x "$SABRE" ]; then
        mkdir -p "$ROOT/logs/00_sabre_build"
        if [ ! -d "$SABRE_DIR/src" ]; then
            git clone https://github.com/najoshi/sabre.git "$SABRE_DIR" &> "$ROOT/logs/00_sabre_build/clone.log"
            git -C "$SABRE_DIR" checkout "$SABRE_COMMIT" >> "$ROOT/logs/00_sabre_build/clone.log" 2>&1
        fi
        # Le Makefile de sabre impose gcc : on lui donne le compilateur disponible et, si un
        # environnement conda est actif, les chemins vers sa zlib
        make -C "$SABRE_DIR" CC="${CC:-cc}" \
            CFLAGS="-Wall -DVERSION=1.00 ${CONDA_PREFIX:+-I$CONDA_PREFIX/include}" \
            LDFLAGS="${CONDA_PREFIX:+-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib} -lz" \
            &> "$ROOT/logs/00_sabre_build/make.log"
    fi
fi

# Recherche des données d'entrée : chaque fichier brut doit avoir son fichier de barcodes
RAW_FILES=("$RAW_DIR"/*.fq.gz "$RAW_DIR"/*.fastq.gz "$RAW_DIR"/*.fq "$RAW_DIR"/*.fastq)
if [ "${#RAW_FILES[@]}" -eq 0 ]; then
    echo "Aucun fichier fastq brut trouvé dans $RAW_DIR" >&2
    exit 1
fi
for RAW in "${RAW_FILES[@]}"; do
    RUN=$(basename "$RAW"); RUN=${RUN%.gz}; RUN=${RUN%.fastq}; RUN=${RUN%.fq}
    if [ ! -f "$BARCODE_DIR/$RUN.txt" ]; then
        echo "Fichier de barcodes introuvable pour $RAW : $BARCODE_DIR/$RUN.txt attendu" >&2
        exit 1
    fi
done

# Nom d'échantillon tiré du nom de fichier de sortie donné dans le fichier de barcodes
sample_name() {
    local NAME
    NAME=$(basename "$1"); NAME=${NAME%.gz}; NAME=${NAME%.fastq}; NAME=${NAME%.fq}
    echo "$NAME"
}

# Encodage des qualités d'un fichier fastq, déduit du plus petit caractère de qualité
# observé sur les 100 000 premières lectures : < 64 ("@") => Phred+33, sinon Phred+64
quality_offset() {
    python3 - "$1" <<'EOF'
import gzip, sys
path = sys.argv[1]
with open(path, "rb") as f:
    is_gz = f.read(2) == b"\x1f\x8b"
lowest = 255
with (gzip.open if is_gz else open)(path, "rb") as f:
    for i, line in enumerate(f):
        if i >= 400000:
            break
        line = line.rstrip(b"\r\n")
        if i % 4 == 3 and line:
            lowest = min(lowest, min(line))
print(33 if lowest < 64 else 64)
EOF
}

# Chaque étape repart d'un dossier vide pour ne pas mélanger les résultats d'une exécution précédente
new_step_dirs() {
    rm -rf "$@"
    mkdir -p "$@"
}

# Étape 0 - Préparation du génome de référence
# Si seul l'index BWA est fourni (.pac, .ann, .amb sans le .fa), on reconstruit le FASTA à
# partir de l'index. On crée ensuite le .fai et l'index BWA s'ils sont absents.
# Chaque opération n'est lancée que si son fichier de sortie est absent.
LOGS_00=$ROOT/logs/00_refgenome
mkdir -p "$LOGS_00"

REF_FILES=("$REF_DIR"/*.fa "$REF_DIR"/*.fasta "$REF_DIR"/*.fna)
if [ "${#REF_FILES[@]}" -eq 0 ]; then
    PAC_FILES=("$REF_DIR"/*.pac)
    if [ "${#PAC_FILES[@]}" -eq 0 ]; then
        echo "Aucun génome de référence (.fa, .fasta, .fna) ni index BWA (.pac) dans $REF_DIR" >&2
        exit 1
    fi
    REF_FILES=("${PAC_FILES[@]%.pac}")
fi
if [ "${#REF_FILES[@]}" -ne 1 ]; then
    echo "Plusieurs génomes de référence trouvés dans $REF_DIR, un seul est attendu :" >&2
    printf '  %s\n' "${REF_FILES[@]}" >&2
    exit 1
fi
REF=${REF_FILES[0]}

if [ ! -f "$REF" ]; then
    # .pac : séquence compactée (2 bits par base : A=0, C=1, G=2, T=3)
    # .ann : nom, position et longueur de chaque séquence
    # .amb : régions ambiguës (N), remplacées par des bases aléatoires dans le .pac
    python3 - "$REF" "$REF" 80 &> "$LOGS_00/pac2fasta.log" <<'EOF'
import sys
import numpy as np

prefix, out_path, width = sys.argv[1], sys.argv[2], int(sys.argv[3])

with open(prefix + ".ann") as f:
    l_pac, n_seqs, _ = map(int, f.readline().split())
    seqs = []
    for _ in range(n_seqs):
        name = f.readline().split()[1]
        offset, length, _ = map(int, f.readline().split())
        seqs.append((name, offset, length))

with open(prefix + ".amb") as f:
    f.readline()
    holes = [(int(o), int(l), c) for o, l, c in (line.split() for line in f)]

pac = np.fromfile(prefix + ".pac", dtype=np.uint8)
lut = np.frombuffer(b"ACGT", dtype=np.uint8)

with open(out_path, "wb") as out:
    for name, offset, length in seqs:
        # La base i est dans l'octet i//4, les bits de poids fort en premier
        first, last = offset // 4, (offset + length - 1) // 4 + 1
        chunk = pac[first:last]
        codes = np.stack([(chunk >> s) & 3 for s in (6, 4, 2, 0)], axis=1).ravel()
        start = offset - first * 4
        seq = lut[codes[start:start + length]].copy()
        # Remise des N aux positions ambiguës
        for h_off, h_len, char in holes:
            lo, hi = max(h_off, offset), min(h_off + h_len, offset + length)
            if lo < hi:
                seq[lo - offset:hi - offset] = ord(char)
        out.write(b">" + name.encode() + b"\n")
        raw = seq.tobytes()
        for i in range(0, length, width):
            out.write(raw[i:i + width] + b"\n")
        print(f"{name}\t{length}")

if sum(length for _, _, length in seqs) != l_pac:
    sys.exit("Erreur : la longueur totale ne correspond pas au .pac")
EOF
fi

if [ ! -f "$REF.fai" ]; then
    samtools faidx "$REF" &> "$LOGS_00/faidx.log"
fi

if [ ! -f "$REF.bwt" ]; then
    bwa index "$REF" &> "$LOGS_00/bwa_index.log"
fi

# Étape 1 - SABRE (démultiplexage de chaque fichier brut avec son fichier de barcodes)
OUTPUT_01=$ROOT/results/01_demultiplex
LOGS_01=$ROOT/logs/01_sabre

# Création des dossiers nécessaires pour les fichiers de sorties (log et fastq demultiplexés)
new_step_dirs "$LOGS_01" "$OUTPUT_01"

# Exécution de l'outil dans le bon dossier
cd "$OUTPUT_01"
for RAW in "${RAW_FILES[@]}"; do
    RUN=$(basename "$RAW"); RUN=${RUN%.gz}; RUN=${RUN%.fastq}; RUN=${RUN%.fq}
    "$SABRE" se -f "$RAW" -b "$BARCODE_DIR/$RUN.txt" -u "unknown_$RUN.fastq" &> "$LOGS_01/$RUN.log"
done

# Étape 2 - Uniformisation des fastq démultiplexés : qualités en Phred+33 (requis par cutadapt,
# FastQC et BWA) et retrait des lectures vides (-L 1), que seqtk écrirait sinon au format FASTA.
# L'encodage est détecté pour chaque fichier brut : seuls les fichiers en Phred+64 sont convertis.
OUTPUT_02=$ROOT/results/02_phred33
LOGS_02=$ROOT/logs/02_phred33

new_step_dirs "$LOGS_02" "$OUTPUT_02"

cd "$OUTPUT_01"
for RAW in "${RAW_FILES[@]}"; do
    RUN=$(basename "$RAW"); RUN=${RUN%.gz}; RUN=${RUN%.fastq}; RUN=${RUN%.fq}
    OFFSET=$(quality_offset "$RAW")
    echo "$RUN : qualités en Phred+$OFFSET" >> "$LOGS_02/encodage.log"
    if [ "$OFFSET" -eq 64 ]; then
        CONVERT=(-Q64 -V)
    else
        CONVERT=()
    fi
    # Les fichiers produits par sabre sont ceux nommés dans la 2e colonne du fichier de barcodes
    while read -r BARCODE_SEQ OUT_FILE; do
        [ -n "${OUT_FILE:-}" ] || continue
        SAMPLE=$(sample_name "$OUT_FILE")
        seqtk seq ${CONVERT[@]+"${CONVERT[@]}"} -L 1 "$OUT_FILE" > "$OUTPUT_02/$SAMPLE.fq" 2> "$LOGS_02/$SAMPLE.log"
    done < "$BARCODE_DIR/$RUN.txt"
done

# Étape 3 - PreQC (FastQC + MultiQC) sur les fastq démultiplexés et uniformisés
OUTPUT_03=$ROOT/results/03_preqc
LOGS_03=$ROOT/logs/03_preqc

new_step_dirs "$LOGS_03" "$OUTPUT_03"

cd "$OUTPUT_02"
for i in *.fq; do
    fastqc --outdir "$OUTPUT_03" "$i" &> "$LOGS_03/${i%.fq}.log"
done

# Rapport MultiQC qui regroupe tous les rapports FastQC de l'étape
multiqc -f "$OUTPUT_03" -o "$OUTPUT_03" -n multiqc_preqc.html &> "$LOGS_03/multiqc.log"

# Étape 4 - Cutadapt (retrait de l'adaptateur, des bases de qualité < QUAL en 3' et des lectures < MINLEN pb)
OUTPUT_04=$ROOT/results/04_cutadapt
LOGS_04=$ROOT/logs/04_cutadapt

new_step_dirs "$LOGS_04" "$OUTPUT_04"

cd "$OUTPUT_02"
for i in *.fq; do
    cutadapt -a "$ADAP" -q "$QUAL" -m "$MINLEN" -o "$OUTPUT_04/$i" "$i" &> "$LOGS_04/${i%.fq}.log"
done

# Étape 5 - PostQC (FastQC + MultiQC) sur les fastq après cutadapt
OUTPUT_05=$ROOT/results/05_postqc
LOGS_05=$ROOT/logs/05_postqc

new_step_dirs "$LOGS_05" "$OUTPUT_05"

cd "$OUTPUT_04"
for i in *.fq; do
    fastqc --outdir "$OUTPUT_05" "$i" &> "$LOGS_05/${i%.fq}.log"
done

# Rapport MultiQC qui regroupe les rapports FastQC et les logs cutadapt
multiqc -f "$OUTPUT_05" "$LOGS_04" -o "$OUTPUT_05" -n multiqc_postqc.html &> "$LOGS_05/multiqc.log"

# Étape 6 - BWA (alignement sur le génome de référence, tri et indexation des BAM)
OUTPUT_06=$ROOT/results/06_bwa
LOGS_06=$ROOT/logs/06_bwa

new_step_dirs "$LOGS_06" "$OUTPUT_06"

# Vérification que l'index BWA est complet avant de lancer l'alignement
for ext in amb ann bwt pac sa; do
    if [ ! -f "$REF.$ext" ]; then
        echo "Index BWA incomplet : $REF.$ext introuvable (lancer bwa index sur le génome)" >&2
        exit 1
    fi
done

cd "$OUTPUT_04"
for i in *.fq; do
    SAMPLE=${i%.fq}
    # Le read group (@RG) identifie l'échantillon dans le BAM, requis pour l'appel de variants multi-échantillons
    bwa mem -t "$THREADS" -R "@RG\tID:$SAMPLE\tSM:$SAMPLE\tPL:$PLATFORM" "$REF" "$i" 2> "$LOGS_06/$SAMPLE.bwa.log" \
        | samtools sort -@ "$THREADS" -o "$OUTPUT_06/$SAMPLE.bam" - 2> "$LOGS_06/$SAMPLE.sort.log"
    samtools index "$OUTPUT_06/$SAMPLE.bam"
    # Statistiques d'alignement (taux de lectures alignées) pour le rapport MultiQC
    samtools flagstat "$OUTPUT_06/$SAMPLE.bam" > "$LOGS_06/$SAMPLE.flagstat"
done

# Rapport MultiQC qui regroupe les statistiques d'alignement
multiqc -f "$LOGS_06" -o "$OUTPUT_06" -n multiqc_bwa.html &> "$LOGS_06/multiqc.log"

# Étape 7 - Filtrage des alignements (samtools)
# -q : garde les alignements de MAPQ >= MAPQ (lectures placées sans ambiguïté sur le génome)
# -F 2308 : retire les lectures non alignées (4), les alignements secondaires (256) et supplémentaires (2048)
# Pas de retrait des doublons : en GBS, toutes les lectures d'un locus commencent au même site de
# restriction et seraient faussement considérées comme des doublons PCR
OUTPUT_07=$ROOT/results/07_filtre
LOGS_07=$ROOT/logs/07_filtre

new_step_dirs "$LOGS_07" "$OUTPUT_07"

cd "$OUTPUT_06"
for i in *.bam; do
    SAMPLE=${i%.bam}
    samtools view -b -@ "$THREADS" -q "$MAPQ" -F 2308 -o "$OUTPUT_07/$i" "$i" 2> "$LOGS_07/$SAMPLE.log"
    samtools index "$OUTPUT_07/$i"
    # Statistiques après filtrage pour le rapport MultiQC
    samtools flagstat "$OUTPUT_07/$i" > "$LOGS_07/$SAMPLE.flagstat"
done

# Rapport MultiQC qui regroupe les statistiques après filtrage
multiqc -f "$LOGS_07" -o "$OUTPUT_07" -n multiqc_filtre.html &> "$LOGS_07/multiqc.log"

# Étape 8 - Appel des SNP et des indels (BCFtools)
# Appel conjoint de tous les échantillons : mpileup calcule, à chaque position couverte, les
# vraisemblances des génotypes à partir des lectures, puis call (-m : modèle multiallélique)
# garde uniquement les sites variables (-v) et attribue un génotype à chaque échantillon.
# -a AD,DP : ajoute pour chaque échantillon la profondeur par allèle (AD) et totale (DP)
OUTPUT_08=$ROOT/results/08_bcftools
LOGS_08=$ROOT/logs/08_bcftools
VCF=$OUTPUT_08/variants.vcf.gz

new_step_dirs "$LOGS_08" "$OUTPUT_08"

# Liste des BAM filtrés à analyser ensemble
BAMS=("$OUTPUT_07"/*.bam)
printf '%s\n' "${BAMS[@]}" > "$OUTPUT_08/bam_list.txt"

bcftools mpileup -f "$REF" -a FORMAT/AD,FORMAT/DP -b "$OUTPUT_08/bam_list.txt" -Ou 2> "$LOGS_08/mpileup.log" \
    | bcftools call -m -v -Oz -o "$VCF" 2> "$LOGS_08/call.log"
bcftools index -t "$VCF"

# Statistiques sur les variants (nombre de SNP et d'indels, par échantillon) pour le rapport MultiQC
bcftools stats -s - "$VCF" > "$LOGS_08/variants.stats"
multiqc -f "$LOGS_08" -o "$OUTPUT_08" -n multiqc_bcftools.html &> "$LOGS_08/multiqc.log"

# Étape 9 - Filtrage du VCF (BCFtools), sur le modèle de Fast-GBS
# 1. On garde les variants bialléliques de QUAL >= VCF_QUAL, portés par au moins MIN_ALT_READS
#    lectures de bonne qualité (DP4[2] + DP4[3] : lectures alternatives sur les brins + et -)
#    et, si KEEP_INDELS=non, seulement les SNP
# 2. On recalcule les fréquences alléliques (MAF) et le taux de génotypes manquants (F_MISSING)
# 3. On garde les variants avec au plus MAX_MISSING de génotypes manquants et une MAF >= MIN_MAF
OUTPUT_09=$ROOT/results/09_filtre_vcf
LOGS_09=$ROOT/logs/09_filtre_vcf
VCF_FILTERED=$OUTPUT_09/variants_filtres.vcf.gz

new_step_dirs "$LOGS_09" "$OUTPUT_09"

if [ "$KEEP_INDELS" = "non" ]; then
    VARIANT_TYPES=(-v snps)
else
    VARIANT_TYPES=()
fi

bcftools view -m2 -M2 ${VARIANT_TYPES[@]+"${VARIANT_TYPES[@]}"} \
        -i "QUAL>=$VCF_QUAL && INFO/DP4[2]+INFO/DP4[3]>=$MIN_ALT_READS" -Ou "$VCF" 2> "$LOGS_09/filter.log" \
    | bcftools +fill-tags -Ou -- -t AC,AN,AF,MAF,F_MISSING 2>> "$LOGS_09/filter.log" \
    | bcftools view -i "INFO/F_MISSING<=$MAX_MISSING && INFO/MAF>=$MIN_MAF" -Oz -o "$VCF_FILTERED" 2>> "$LOGS_09/filter.log"
bcftools index -t "$VCF_FILTERED"

# Nombre de variants avant et après filtrage, et statistiques pour le rapport MultiQC
{
    echo "Variants avant filtrage : $(bcftools view -H "$VCF" | wc -l)"
    echo "Variants après filtrage : $(bcftools view -H "$VCF_FILTERED" | wc -l)"
    echo "Critères : bialléliques, indels gardés : $KEEP_INDELS, QUAL >= $VCF_QUAL, lectures alternatives >= $MIN_ALT_READS, manquants <= $MAX_MISSING, MAF >= $MIN_MAF"
} > "$LOGS_09/resume.txt"
bcftools stats -s - "$VCF_FILTERED" > "$LOGS_09/variants_filtres.stats"
multiqc -f "$LOGS_09" -o "$OUTPUT_09" -n multiqc_filtre_vcf.html &> "$LOGS_09/multiqc.log"

# Étape 10 - Annotation fonctionnelle (SnpEff)
# SnpEff prédit l'effet de chaque variant sur les gènes (synonyme, faux-sens, codon stop, intron,
# intergénique, ...) à partir d'une base d'annotation de l'espèce, téléchargée au premier lancement.
OUTPUT_10=$ROOT/results/10_snpeff
LOGS_10=$ROOT/logs/10_snpeff
VCF_ANNOTATED=$OUTPUT_10/variants_annotes.vcf.gz

new_step_dirs "$LOGS_10" "$OUTPUT_10"

if [ ! -f "$SNPEFF_DATA/$SNPEFF_DB/snpEffectPredictor.bin" ]; then
    mkdir -p "$SNPEFF_DATA"
    snpEff download -dataDir "$SNPEFF_DATA" "$SNPEFF_DB" &> "$LOGS_10/download.log"
fi

# Les noms de chromosomes du génome de référence et de la base SnpEff peuvent différer
# (par exemple Chr01 et 1). On associe chaque séquence du génome à celle de la base qui a le même nom,
# ou le même nom sans le préfixe "chr" ni les zéros initiaux, à condition que la longueur soit identique.
# Les séquences sans correspondance gardent leur nom, et SnpEff ne peut pas annoter leurs variants.
snpEff dump -dataDir "$SNPEFF_DATA" -v "$SNPEFF_DB" 2> "$LOGS_10/dump.log" \
    | grep -E "^#[[:space:]]+'[^']+'[[:space:]]+[0-9]+" > "$OUTPUT_10/chromosomes_snpeff.txt" || true
python3 - "$REF.fai" "$OUTPUT_10/chromosomes_snpeff.txt" "$OUTPUT_10/chr_vers_snpeff.txt" "$OUTPUT_10/chr_vers_reference.txt" > "$LOGS_10/chromosomes.log" <<'EOF'
import re, sys
fai, db_list, to_db, to_ref = sys.argv[1:5]

def normalize(name):
    return re.sub(r"^chr0*", "", name, flags=re.IGNORECASE)

db = {}
for line in open(db_list):
    m = re.match(r"#\s+'([^']+)'\s+(\d+)", line)
    if m:
        db[m.group(1)] = int(m.group(2))
db_by_norm = {}
for name, length in db.items():
    db_by_norm.setdefault(normalize(name), []).append((name, length))

pairs = []
for line in open(fai):
    name, length = line.split("\t")[0], int(line.split("\t")[1])
    if db.get(name) == length:
        continue  # même nom, rien à renommer
    matches = [n for n, l in db_by_norm.get(normalize(name), []) if l == length]
    if len(matches) == 1:
        pairs.append((name, matches[0]))

with open(to_db, "w") as f:
    f.writelines(f"{a}\t{b}\n" for a, b in pairs)
with open(to_ref, "w") as f:
    f.writelines(f"{b}\t{a}\n" for a, b in pairs)
n_ref = sum(1 for _ in open(fai))
n_same = sum(1 for line in open(fai) if db.get(line.split("\t")[0]) == int(line.split("\t")[1]))
print(f"Séquences du génome : {n_ref}")
print(f"  même nom dans la base SnpEff : {n_same}")
print(f"  renommées pour SnpEff        : {len(pairs)}")
print(f"  sans correspondance          : {n_ref - n_same - len(pairs)}")
EOF

# Annotation : renommage vers les noms de la base, SnpEff, puis retour aux noms du génome de référence
cd "$OUTPUT_10"
bcftools annotate --rename-chrs "$OUTPUT_10/chr_vers_snpeff.txt" -Ov "$VCF_FILTERED" 2> "$LOGS_10/rename.log" \
    | snpEff "-Xmx$SNPEFF_MEM" ann -dataDir "$SNPEFF_DATA" -stats "$OUTPUT_10/snpeff_resume.html" \
        -csvStats "$OUTPUT_10/snpeff_resume.csv" "$SNPEFF_DB" 2> "$LOGS_10/snpeff.log" \
    | bcftools annotate --rename-chrs "$OUTPUT_10/chr_vers_reference.txt" -Oz -o "$VCF_ANNOTATED" 2>> "$LOGS_10/rename.log"
bcftools index -t "$VCF_ANNOTATED"

# Rapport MultiQC qui regroupe les statistiques SnpEff (types et impacts des variants)
multiqc -f "$OUTPUT_10" -o "$OUTPUT_10" -n multiqc_snpeff.html &> "$LOGS_10/multiqc.log"
