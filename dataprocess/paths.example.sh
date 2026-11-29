# Edit these paths before running the scripts.
export G4_ROOT=/path/to/G4
export G4_OUTPUT="$PWD/results"
export THREADS=20

export GENOME_FASTA="$G4_ROOT/ref/hg38.fa"
export HG38_FASTA="$GENOME_FASTA"
export GENE_GTF="$G4_ROOT/ref/gencode.v46.basic.annotation.gtf"
export CHROM_SIZES="$G4_ROOT/ref/hg38.chrom.sizes"
export BLACKLIST="$G4_ROOT/ref/ENCFF356LFX.bed"
export CSRNA_STAR_INDEX="$G4_ROOT/ref/STAR_hg38_gencode_v46_basic"
export BOWTIE2_INDEX="$G4_ROOT/ref/bowtie2/hg38"
export BWA_INDEX="$G4_ROOT/ref/bwa/hg38"

# Set these when processing bulk RNA-seq or ssG4-seq reads.
# export RNA_STAR_INDEX=/path/to/the/bulk_RNAseq_STAR_index
# export RSEM_REFERENCE=/path/to/the/matching/RSEM_reference_prefix
# export PICARD_JAR=/path/to/picard.jar
# export SSG4_ADAPTERS=/path/to/TruSeq3-PE-2.fa
# export SSG4_PAIR_SCRIPT=/path/to/ssG4-main/creat_pair_reads.pl
