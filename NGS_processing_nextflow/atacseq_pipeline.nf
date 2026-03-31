nextflow.enable.dsl=2

/*
 * ATAC-seq pipeline:
 * 1. read sample sheet
 * 2. raw FastQC
 * 3. Trim Galore
 * 4. Bowtie2 alignment
 * 5. BAM cleanup: chrM removal, duplicate marking, MAPQ filter, blacklist removal
 * 6. peak calling with either MACS2 or SICER2
 */

params.sample_sheet = params.sample_sheet ?: null
params.outdir = params.outdir ?: 'results/atacseq'
params.peak_caller = params.peak_caller ?: 'macs2'

if( !params.sample_sheet ) error "Provide --sample_sheet"
if( !params.bowtie2_index ) error "Provide --bowtie2_index"
if( !params.blacklist_bed ) error "Provide --blacklist_bed"
if( !params.picard_jar ) error "Provide --picard_jar"

Channel
  .fromPath(params.sample_sheet)
  .splitCsv(header: true, sep: '\t')
  .map { row -> tuple(row.sample_id, file(row.read1), file(row.read2)) }
  .set { samples_ch }

process FASTQC_RAW {
  tag "${sample_id}"
  publishDir "${params.outdir}/fastqc_raw", mode: 'copy'

  input:
  tuple val(sample_id), path(read1), path(read2)

  output:
  tuple val(sample_id), path(read1), path(read2)

  script:
  """
  fastqc -t ${params.threads} ${read1} ${read2}
  """
}

process TRIM_ATAC {
  tag "${sample_id}"
  publishDir "${params.outdir}/trimmed", mode: 'copy'

  input:
  tuple val(sample_id), path(read1), path(read2)

  output:
  tuple val(sample_id), path("*_val_1.fq.gz"), path("*_val_2.fq.gz")

  script:
  """
  trim_galore --paired --nextera --cores ${params.threads} ${read1} ${read2}
  """
}

process ALIGN_AND_CLEAN_ATAC {
  tag "${sample_id}"
  publishDir "${params.outdir}/clean_bam", mode: 'copy'

  input:
  tuple val(sample_id), path(read1), path(read2)

  output:
  tuple val(sample_id), path("${sample_id}.clean.bam"), path("${sample_id}.clean.bed")

  script:
  """
  bowtie2 -x ${params.bowtie2_index} -1 ${read1} -2 ${read2} \\
    --very-sensitive -X 2000 --no-mixed --no-discordant -p ${params.threads} | \\
    samtools view -Sb -o ${sample_id}.bam

  samtools sort -@ ${params.threads} -o ${sample_id}.sorted.bam ${sample_id}.bam
  samtools view -h ${sample_id}.sorted.bam | awk '\$3 != "chrM" || \$1 ~ /^@/' | samtools view -b > ${sample_id}.no_chrM.bam

  java -jar ${params.picard_jar} MarkDuplicates \\
    I=${sample_id}.no_chrM.bam \\
    O=${sample_id}.markdup.bam \\
    M=${sample_id}.dup_metrics.txt \\
    REMOVE_DUPLICATES=false

  samtools view -b -q ${params.mapq} -F 1024 ${sample_id}.markdup.bam > ${sample_id}.filtered.bam
  bedtools intersect -abam ${sample_id}.filtered.bam -b ${params.blacklist_bed} -v > ${sample_id}.clean.bam
  samtools index ${sample_id}.clean.bam
  macs2 randsample -i ${sample_id}.clean.bam -f BAMPE -p 100 -o ${sample_id}.clean.bed
  """
}

process CALL_PEAKS_MACS2_ATAC {
  tag "${sample_id}"
  publishDir "${params.outdir}/peaks_macs2", mode: 'copy'

  when:
  params.peak_caller == 'macs2'

  input:
  tuple val(sample_id), path(clean_bam), path(clean_bed)

  output:
  path("${sample_id}_peaks.narrowPeak")

  script:
  """
  macs2 callpeak -t ${clean_bed} -f BEDPE -g mm -B --SPMR -q ${params.macs2_qvalue} -n ${sample_id}
  cp ${sample_id}_peaks.narrowPeak ${sample_id}_peaks.narrowPeak
  """
}

process CALL_PEAKS_SICER2_ATAC {
  tag "${sample_id}"
  publishDir "${params.outdir}/peaks_sicer2", mode: 'copy'

  when:
  params.peak_caller == 'sicer2'

  input:
  tuple val(sample_id), path(clean_bam), path(clean_bed)

  output:
  path("${sample_id}.sicer2.done")

  script:
  """
  sicer -t ${clean_bed} -c ${clean_bed} -s ${params.species} -w ${params.sicer_window} -g ${params.sicer_gap} -o sicer_${sample_id}
  touch ${sample_id}.sicer2.done
  """
}

workflow {
  raw_checked = FASTQC_RAW(samples_ch)
  trimmed = TRIM_ATAC(raw_checked)
  cleaned = ALIGN_AND_CLEAN_ATAC(trimmed)
  CALL_PEAKS_MACS2_ATAC(cleaned)
  CALL_PEAKS_SICER2_ATAC(cleaned)
}
