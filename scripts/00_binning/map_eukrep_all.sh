#!/bin/bash
#SBATCH --job-name=map_eukrep
#SBATCH --output=map_eukrep_%j.out
#SBATCH --error=map_eukrep_%j.err
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G

module load bwa/0.7.17
module load samtools/1.15

CONTIGS="eukrep_euk.fa"
OUTDIR="mapping_euk"

mkdir -p $OUTDIR

# Construir índice BWA (apenas uma vez)
if [ ! -f "${CONTIGS}.bwt" ]; then
    echo "Construindo índice BWA para eukrep_euk.fa..."
    bwa index $CONTIGS
fi

# Loop sobre todos os pares de reads
for R1 in reads/*_1.trimmed.fastq.gz; do
    R2=${R1/_1.trimmed.fastq.gz/_2.trimmed.fastq.gz}
    SAMPLE=$(basename $R1 _1.trimmed.fastq.gz)

    echo "Mapeando $SAMPLE contra eukrep_euk.fa..."

    bwa mem -t $SLURM_CPUS_PER_TASK $CONTIGS $R1 $R2 \
        | samtools view -@ $SLURM_CPUS_PER_TASK -bS - \
        | samtools sort -@ $SLURM_CPUS_PER_TASK -o ${OUTDIR}/${SAMPLE}_euk.bam

    samtools index ${OUTDIR}/${SAMPLE}_euk.bam
done

echo "Todos os BAMs eucarióticos foram gerados em $OUTDIR/"
