#!/bin/bash
# Pipeline d'appel de variants : FASTQ bruts -> VCF filtré et annoté
# Utilisation : conda activate devoir2 && bash scripts/variant_calling.sh
set -euo pipefail
shopt -s nullglob

# Racine du dépôt, déduite de l'emplacement du script (tous les chemins en sont relatifs)
ROOT=$(cd "$(dirname "$0")/.." && pwd)

# ---------------------------------------------------------------------------
# Paramètres (modifiables sans éditer le script, ex. : THREADS=8 bash scripts/variant_calling.sh)
# ---------------------------------------------------------------------------
RAW_DIR=${RAW_DIR:-$ROOT/data/raw}               # fastq bruts (.fq, .fastq, .fq.gz, .fastq.gz)
BARCODE_DIR=${BARCODE_DIR:-$ROOT/data/barcode}   # un fichier <nom_du_fastq>.txt par fastq brut
REF_DIR=${REF_DIR:-$ROOT/data/refgenome}         # génome de référence (.fa) ou son index BWA
THREADS=${THREADS:-4}                            # nombre de processeurs
PLATFORM=${PLATFORM:-IONTORRENT}                 # technologie de séquençage (IONTORRENT, ILLUMINA, ...)
ADAP=${ADAP:-AGATCGGAA}                          # adaptateur 3' à retirer
QUAL=${QUAL:-20}                                 # qualité minimale des bases en 3'
MINLEN=${MINLEN:-50}                             # longueur minimale des lectures nettoyées
VCF_QUAL=${VCF_QUAL:-30}                         # qualité minimale d'un variant
MIN_ALT_READS=${MIN_ALT_READS:-2}                # lectures minimales portant l'allèle alternatif
MAX_MISSING=${MAX_MISSING:-0.8}                  # proportion maximale de génotypes manquants
MIN_MAF=${MIN_MAF:-0.01}                         # fréquence minimale de l'allèle mineur
SNPEFF_DB=${SNPEFF_DB:-Glycine_max}              # base SnpEff de l'espèce
SNPEFF_DATA=${SNPEFF_DATA:-$ROOT/data/snpeff}    # dossier de la base SnpEff
SNPEFF_MEM=${SNPEFF_MEM:-4g}                     # mémoire allouée à SnpEff

# Ion Torrent fait beaucoup d'erreurs d'insertion/délétion : par défaut, on retire les indels
# et on baisse le seuil de MAPQ. Pour les autres technologies : indels gardés et MAPQ de 20.
if [ "$PLATFORM" = "IONTORRENT" ]; then
    MAPQ=${MAPQ:-10}; KEEP_INDELS=${KEEP_INDELS:-non}
else
    MAPQ=${MAPQ:-20}; KEEP_INDELS=${KEEP_INDELS:-oui}
fi

# ---------------------------------------------------------------------------
# Fonctions utilitaires
# ---------------------------------------------------------------------------
# Arrête le script avec un message d'erreur
die() { echo "ERREUR : $*" >&2; exit 1; }

# Nom d'un fichier sans dossier ni extension fastq (ex. data/raw/run1.fq.gz -> run1)
base_name() {
    local NAME
    NAME=$(basename "$1"); NAME=${NAME%.gz}; NAME=${NAME%.fastq}; NAME=${NAME%.fq}
    echo "$NAME"
}

# Vide et recrée les dossiers de sortie et de journaux d'une étape
new_step_dirs() { rm -rf "$@"; mkdir -p "$@"; }

# Encodage des qualités (33 ou 64) d'après les 100 000 premières lectures :
# un caractère de qualité sous '@' (code 64) n'existe qu'en Phred+33
quality_offset() {
    python3 - "$1" <<'EOF'
import gzip, sys
path = sys.argv[1]
opener = gzip.open if open(path, "rb").read(2) == b"\x1f\x8b" else open
lowest = 255
with opener(path, "rb") as f:
    for i, line in enumerate(f):
        if i >= 400000:
            break
        if i % 4 == 3 and line.strip():
            lowest = min(lowest, min(line.strip()))
print(33 if lowest < 64 else 64)
EOF
}

# ---------------------------------------------------------------------------
# Vérifications avant de commencer
# ---------------------------------------------------------------------------
for TOOL in python3 fastqc multiqc cutadapt seqtk bwa samtools bcftools snpEff; do
    command -v "$TOOL" > /dev/null || die "outil introuvable : $TOOL (activer l'environnement conda devoir2)"
done
python3 -c "import numpy" 2> /dev/null || die "module Python numpy introuvable (activer l'environnement conda devoir2)"

# Fichiers bruts : chacun doit avoir son fichier de barcodes du même nom
RAW_FILES=("$RAW_DIR"/*.fq.gz "$RAW_DIR"/*.fastq.gz "$RAW_DIR"/*.fq "$RAW_DIR"/*.fastq)
[ "${#RAW_FILES[@]}" -gt 0 ] || die "aucun fichier fastq brut dans $RAW_DIR"
for RAW in "${RAW_FILES[@]}"; do
    [ -f "$BARCODE_DIR/$(base_name "$RAW").txt" ] || die "fichier de barcodes introuvable : $BARCODE_DIR/$(base_name "$RAW").txt"
done

# sabre n'existe pas sur conda : s'il est absent, on le télécharge et on le compile dans tools/sabre
SABRE=$(command -v sabre || echo "$ROOT/tools/sabre/sabre")
if [ ! -x "$SABRE" ]; then
    mkdir -p "$ROOT/logs/00_sabre"
    if [ ! -d "$ROOT/tools/sabre/src" ]; then
        git clone https://github.com/najoshi/sabre.git "$ROOT/tools/sabre" > "$ROOT/logs/00_sabre/clone.log" 2>&1
        git -C "$ROOT/tools/sabre" checkout 039a55e >> "$ROOT/logs/00_sabre/clone.log" 2>&1
    fi
    # Compilation avec le compilateur et la zlib de l'environnement conda
    make -C "$ROOT/tools/sabre" CC="${CC:-cc}" \
        CFLAGS="-Wall -DVERSION=1.00 ${CONDA_PREFIX:+-I$CONDA_PREFIX/include}" \
        LDFLAGS="${CONDA_PREFIX:+-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib} -lz" \
        > "$ROOT/logs/00_sabre/make.log" 2>&1
fi

# ---------------------------------------------------------------------------
# Étape 0 - Génome de référence : FASTA, index .fai (samtools) et index BWA
# Chaque fichier n'est créé que s'il est absent.
# ---------------------------------------------------------------------------
LOGS_00=$ROOT/logs/00_refgenome
mkdir -p "$LOGS_00"

# On cherche un seul génome FASTA ; à défaut, un index BWA (.pac) dont on reconstruira le FASTA
REF_FILES=("$REF_DIR"/*.fa "$REF_DIR"/*.fasta "$REF_DIR"/*.fna)
if [ "${#REF_FILES[@]}" -eq 0 ]; then
    for PAC in "$REF_DIR"/*.pac; do REF_FILES+=("${PAC%.pac}"); done
fi
[ "${#REF_FILES[@]}" -gt 0 ] || die "aucun génome de référence (.fa, .fasta, .fna) ni index BWA (.pac) dans $REF_DIR"
[ "${#REF_FILES[@]}" -eq 1 ] || die "plusieurs génomes de référence dans $REF_DIR, un seul est attendu"
REF=${REF_FILES[0]}

# Reconstruction du FASTA à partir de l'index BWA :
# .pac = séquence sur 2 bits par base (A=0 C=1 G=2 T=3), .ann = nom et position des séquences,
# .amb = positions des N
if [ ! -f "$REF" ]; then
    python3 - "$REF" > "$LOGS_00/pac2fasta.log" 2>&1 <<'EOF'
import sys
import numpy as np
prefix = sys.argv[1]

with open(prefix + ".ann") as f:
    n_seqs = int(f.readline().split()[1])
    seqs = []
    for _ in range(n_seqs):
        name = f.readline().split()[1]
        offset, length, _ = map(int, f.readline().split())
        seqs.append((name, offset, length))
with open(prefix + ".amb") as f:
    f.readline()
    holes = [(int(o), int(l), c) for o, l, c in (line.split() for line in f)]

pac = np.fromfile(prefix + ".pac", dtype=np.uint8)
acgt = np.frombuffer(b"ACGT", dtype=np.uint8)

with open(prefix, "wb") as out:
    for name, offset, length in seqs:
        # 4 bases par octet, bits de poids fort en premier
        first = offset // 4
        chunk = pac[first:(offset + length - 1) // 4 + 1]
        codes = np.stack([(chunk >> s) & 3 for s in (6, 4, 2, 0)], axis=1).ravel()
        start = offset - first * 4
        seq = acgt[codes[start:start + length]]
        # Remise des N
        for h_off, h_len, char in holes:
            lo, hi = max(h_off, offset), min(h_off + h_len, offset + length)
            if lo < hi:
                seq[lo - offset:hi - offset] = ord(char)
        out.write(b">" + name.encode() + b"\n")
        for i in range(0, length, 80):
            out.write(seq[i:i + 80].tobytes() + b"\n")
        print(name, length)
EOF
fi
[ -f "$REF.fai" ] || samtools faidx "$REF" > "$LOGS_00/faidx.log" 2>&1
[ -f "$REF.bwt" ] || bwa index "$REF" > "$LOGS_00/bwa_index.log" 2>&1

# ---------------------------------------------------------------------------
# Étape 1 - Démultiplexage (sabre) : un fastq par échantillon selon son barcode
# ---------------------------------------------------------------------------
OUTPUT_01=$ROOT/results/01_demultiplex
LOGS_01=$ROOT/logs/01_sabre
new_step_dirs "$OUTPUT_01" "$LOGS_01"

cd "$OUTPUT_01"
for RAW in "${RAW_FILES[@]}"; do
    RUN=$(base_name "$RAW")
    "$SABRE" se -f "$RAW" -b "$BARCODE_DIR/$RUN.txt" -u "unknown_$RUN.fastq" > "$LOGS_01/$RUN.log" 2>&1
done

# ---------------------------------------------------------------------------
# Étape 2 - Conversion des qualités en Phred+33 (seqtk), format attendu par les outils suivants.
# Seuls les fichiers en Phred+64 sont convertis. -L 1 retire les lectures vides.
# ---------------------------------------------------------------------------
OUTPUT_02=$ROOT/results/02_phred33
LOGS_02=$ROOT/logs/02_phred33
new_step_dirs "$OUTPUT_02" "$LOGS_02"

for RAW in "${RAW_FILES[@]}"; do
    RUN=$(base_name "$RAW")
    OFFSET=$(quality_offset "$RAW")
    echo "$RUN : Phred+$OFFSET" >> "$LOGS_02/encodage.log"
    CONVERT=""
    if [ "$OFFSET" -eq 64 ]; then CONVERT="-Q64 -V"; fi
    # Les fastq produits par sabre sont ceux nommés dans la 2e colonne du fichier de barcodes
    while read -r BARCODE OUT_FILE; do
        [ -n "${OUT_FILE:-}" ] || continue
        SAMPLE=$(base_name "$OUT_FILE")
        seqtk seq $CONVERT -L 1 "$OUTPUT_01/$OUT_FILE" > "$OUTPUT_02/$SAMPLE.fq" 2> "$LOGS_02/$SAMPLE.log"
    done < "$BARCODE_DIR/$RUN.txt"
done

# ---------------------------------------------------------------------------
# Étape 3 - Contrôle de qualité avant nettoyage (FastQC, regroupé par MultiQC)
# ---------------------------------------------------------------------------
OUTPUT_03=$ROOT/results/03_preqc
LOGS_03=$ROOT/logs/03_preqc
new_step_dirs "$OUTPUT_03" "$LOGS_03"

for FQ in "$OUTPUT_02"/*.fq; do
    fastqc --outdir "$OUTPUT_03" "$FQ" > "$LOGS_03/$(basename "$FQ" .fq).log" 2>&1
done
multiqc -f "$OUTPUT_03" -o "$OUTPUT_03" -n multiqc_preqc.html > "$LOGS_03/multiqc.log" 2>&1

# ---------------------------------------------------------------------------
# Étape 4 - Nettoyage (cutadapt) : retrait de l'adaptateur et des bases de qualité < QUAL en 3',
# puis élimination des lectures de moins de MINLEN pb
# ---------------------------------------------------------------------------
OUTPUT_04=$ROOT/results/04_cutadapt
LOGS_04=$ROOT/logs/04_cutadapt
new_step_dirs "$OUTPUT_04" "$LOGS_04"

for FQ in "$OUTPUT_02"/*.fq; do
    SAMPLE=$(basename "$FQ" .fq)
    cutadapt -a "$ADAP" -q "$QUAL" -m "$MINLEN" -o "$OUTPUT_04/$SAMPLE.fq" "$FQ" > "$LOGS_04/$SAMPLE.log" 2>&1
done

# ---------------------------------------------------------------------------
# Étape 5 - Contrôle de qualité après nettoyage (FastQC + statistiques cutadapt, MultiQC)
# ---------------------------------------------------------------------------
OUTPUT_05=$ROOT/results/05_postqc
LOGS_05=$ROOT/logs/05_postqc
new_step_dirs "$OUTPUT_05" "$LOGS_05"

for FQ in "$OUTPUT_04"/*.fq; do
    fastqc --outdir "$OUTPUT_05" "$FQ" > "$LOGS_05/$(basename "$FQ" .fq).log" 2>&1
done
multiqc -f "$OUTPUT_05" "$LOGS_04" -o "$OUTPUT_05" -n multiqc_postqc.html > "$LOGS_05/multiqc.log" 2>&1

# ---------------------------------------------------------------------------
# Étape 6 - Alignement sur le génome (bwa mem), tri et indexation des BAM (samtools)
# Le read group (@RG) indique l'échantillon de chaque lecture pour l'appel de variants.
# ---------------------------------------------------------------------------
OUTPUT_06=$ROOT/results/06_bwa
LOGS_06=$ROOT/logs/06_bwa
new_step_dirs "$OUTPUT_06" "$LOGS_06"

for EXT in amb ann bwt pac sa; do
    [ -f "$REF.$EXT" ] || die "index BWA incomplet : $REF.$EXT introuvable"
done

for FQ in "$OUTPUT_04"/*.fq; do
    SAMPLE=$(basename "$FQ" .fq)
    bwa mem -t "$THREADS" -R "@RG\tID:$SAMPLE\tSM:$SAMPLE\tPL:$PLATFORM" "$REF" "$FQ" 2> "$LOGS_06/$SAMPLE.bwa.log" \
        | samtools sort -@ "$THREADS" -o "$OUTPUT_06/$SAMPLE.bam" - 2> "$LOGS_06/$SAMPLE.sort.log"
    samtools index "$OUTPUT_06/$SAMPLE.bam"
    samtools flagstat "$OUTPUT_06/$SAMPLE.bam" > "$LOGS_06/$SAMPLE.flagstat"
done
multiqc -f "$LOGS_06" -o "$OUTPUT_06" -n multiqc_bwa.html > "$LOGS_06/multiqc.log" 2>&1

# ---------------------------------------------------------------------------
# Étape 7 - Filtrage des alignements (samtools)
# -q MAPQ : retire les lectures placées de façon ambiguë
# -F 2308 : retire les lectures non alignées (4), secondaires (256) et supplémentaires (2048)
# Les doublons ne sont pas retirés : en GBS, les lectures d'un même locus commencent toutes
# au même site de restriction et seraient prises à tort pour des doublons de PCR.
# ---------------------------------------------------------------------------
OUTPUT_07=$ROOT/results/07_filtre
LOGS_07=$ROOT/logs/07_filtre
new_step_dirs "$OUTPUT_07" "$LOGS_07"

for BAM in "$OUTPUT_06"/*.bam; do
    SAMPLE=$(basename "$BAM" .bam)
    samtools view -b -@ "$THREADS" -q "$MAPQ" -F 2308 -o "$OUTPUT_07/$SAMPLE.bam" "$BAM" 2> "$LOGS_07/$SAMPLE.log"
    samtools index "$OUTPUT_07/$SAMPLE.bam"
    samtools flagstat "$OUTPUT_07/$SAMPLE.bam" > "$LOGS_07/$SAMPLE.flagstat"
done
multiqc -f "$LOGS_07" -o "$OUTPUT_07" -n multiqc_filtre.html > "$LOGS_07/multiqc.log" 2>&1

# ---------------------------------------------------------------------------
# Étape 8 - Appel des SNP et des indels sur tous les échantillons ensemble (bcftools)
# mpileup : vraisemblance des génotypes à chaque position (+ profondeurs AD et DP par échantillon)
# call -m -v : choix du génotype le plus probable, seuls les sites variables sont gardés
# ---------------------------------------------------------------------------
OUTPUT_08=$ROOT/results/08_bcftools
LOGS_08=$ROOT/logs/08_bcftools
VCF=$OUTPUT_08/variants.vcf.gz
new_step_dirs "$OUTPUT_08" "$LOGS_08"

for BAM in "$OUTPUT_07"/*.bam; do echo "$BAM"; done > "$OUTPUT_08/bam_list.txt"
bcftools mpileup -f "$REF" -a FORMAT/AD,FORMAT/DP -b "$OUTPUT_08/bam_list.txt" -Ou 2> "$LOGS_08/mpileup.log" \
    | bcftools call -m -v -Oz -o "$VCF" 2> "$LOGS_08/call.log"
bcftools index -t "$VCF"
bcftools stats -s - "$VCF" > "$LOGS_08/variants.stats"
multiqc -f "$LOGS_08" -o "$OUTPUT_08" -n multiqc_bcftools.html > "$LOGS_08/multiqc.log" 2>&1

# ---------------------------------------------------------------------------
# Étape 9 - Filtrage du VCF (bcftools)
# 1. variants bialléliques, QUAL >= VCF_QUAL, au moins MIN_ALT_READS lectures alternatives
#    (DP4[2] + DP4[3]) ; seulement les SNP si KEEP_INDELS=non
# 2. calcul de la MAF et de la proportion de génotypes manquants (F_MISSING)
# 3. F_MISSING <= MAX_MISSING et MAF >= MIN_MAF
# ---------------------------------------------------------------------------
OUTPUT_09=$ROOT/results/09_filtre_vcf
LOGS_09=$ROOT/logs/09_filtre_vcf
VCF_FILTERED=$OUTPUT_09/variants_filtres.vcf.gz
new_step_dirs "$OUTPUT_09" "$LOGS_09"

TYPES="-v snps"
if [ "$KEEP_INDELS" = "oui" ]; then TYPES=""; fi
bcftools view -m2 -M2 $TYPES -i "QUAL>=$VCF_QUAL && INFO/DP4[2]+INFO/DP4[3]>=$MIN_ALT_READS" -Ou "$VCF" 2> "$LOGS_09/filter.log" \
    | bcftools +fill-tags -Ou -- -t AC,AN,AF,MAF,F_MISSING 2>> "$LOGS_09/filter.log" \
    | bcftools view -i "INFO/F_MISSING<=$MAX_MISSING && INFO/MAF>=$MIN_MAF" -Oz -o "$VCF_FILTERED" 2>> "$LOGS_09/filter.log"
bcftools index -t "$VCF_FILTERED"

{
    echo "Variants avant filtrage : $(bcftools view -H "$VCF" | wc -l)"
    echo "Variants après filtrage : $(bcftools view -H "$VCF_FILTERED" | wc -l)"
    echo "Critères : indels gardés = $KEEP_INDELS, QUAL >= $VCF_QUAL, lectures alternatives >= $MIN_ALT_READS, manquants <= $MAX_MISSING, MAF >= $MIN_MAF"
} > "$LOGS_09/resume.txt"
bcftools stats -s - "$VCF_FILTERED" > "$LOGS_09/variants_filtres.stats"
multiqc -f "$LOGS_09" -o "$OUTPUT_09" -n multiqc_filtre_vcf.html > "$LOGS_09/multiqc.log" 2>&1

# ---------------------------------------------------------------------------
# Étape 10 - Annotation fonctionnelle (SnpEff) : effet de chaque variant sur les gènes
# ---------------------------------------------------------------------------
OUTPUT_10=$ROOT/results/10_snpeff
LOGS_10=$ROOT/logs/10_snpeff
VCF_ANNOTATED=$OUTPUT_10/variants_annotes.vcf.gz
new_step_dirs "$OUTPUT_10" "$LOGS_10"

# Téléchargement de la base de l'espèce au premier lancement
if [ ! -f "$SNPEFF_DATA/$SNPEFF_DB/snpEffectPredictor.bin" ]; then
    mkdir -p "$SNPEFF_DATA"
    snpEff download -dataDir "$SNPEFF_DATA" "$SNPEFF_DB" > "$LOGS_10/download.log" 2>&1
fi

# Les chromosomes peuvent avoir des noms différents dans le génome et dans la base (ex. Chr01 et 1).
# On associe les séquences de même nom, sans "chr" ni zéros initiaux, et de même longueur.
snpEff dump -dataDir "$SNPEFF_DATA" -v "$SNPEFF_DB" 2> "$LOGS_10/dump.log" \
    | grep -E "^#[[:space:]]+'[^']+'[[:space:]]+[0-9]+" > "$OUTPUT_10/chromosomes_snpeff.txt" || true
python3 - "$REF.fai" "$OUTPUT_10" > "$LOGS_10/chromosomes.log" <<'EOF'
import re, sys
fai, outdir = sys.argv[1:3]
norm = lambda name: re.sub(r"^chr0*", "", name, flags=re.IGNORECASE)

# Chromosomes de la base SnpEff : (nom normalisé, longueur) -> nom
db = {}
for line in open(outdir + "/chromosomes_snpeff.txt"):
    name, length = re.match(r"#\s+'([^']+)'\s+(\d+)", line).groups()
    db[(norm(name), int(length))] = name

pairs = []
for line in open(fai):
    name, length = line.split("\t")[:2]
    match = db.get((norm(name), int(length)))
    if match and match != name:
        pairs.append((name, match))

open(outdir + "/chr_vers_snpeff.txt", "w").writelines(f"{a}\t{b}\n" for a, b in pairs)
open(outdir + "/chr_vers_reference.txt", "w").writelines(f"{b}\t{a}\n" for a, b in pairs)
print(f"Séquences renommées pour SnpEff : {len(pairs)}")
EOF

# Renommage vers les noms de la base, annotation, puis retour aux noms du génome
cd "$OUTPUT_10"
bcftools annotate --rename-chrs chr_vers_snpeff.txt -Ov "$VCF_FILTERED" 2> "$LOGS_10/rename.log" \
    | snpEff "-Xmx$SNPEFF_MEM" ann -dataDir "$SNPEFF_DATA" -stats snpeff_resume.html -csvStats snpeff_resume.csv \
        "$SNPEFF_DB" 2> "$LOGS_10/snpeff.log" \
    | bcftools annotate --rename-chrs chr_vers_reference.txt -Oz -o "$VCF_ANNOTATED" 2>> "$LOGS_10/rename.log"
bcftools index -t "$VCF_ANNOTATED"
multiqc -f "$OUTPUT_10" -o "$OUTPUT_10" -n multiqc_snpeff.html > "$LOGS_10/multiqc.log" 2>&1

echo "Pipeline terminé : $VCF_ANNOTATED"
