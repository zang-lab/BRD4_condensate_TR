nextflow.enable.dsl=2

/*
 * ChIP-seq pipeline:
 * 1. read sample sheet
 * 2. raw FastQC
 * 3. Bowtie2 alignment and BAM cleanup
 * 4. optional narrow peaks with MACS2 or broad peaks with SICER2
 *
 * Expected sample sheet columns:
 * sample_id, read1, read2, control_bam
 */

params.sample_sheet = params.sample_sheet ?: null
params.outdir = params.outdir ?: 'results/chipseq'
params.peak_caller = params.peak_caller ?: 'macs2'

if( !params.sample_sheet ) error "Provide --sample_sheet"
if( !params.bowtie2_index ) error "Provide --bowtie2_index"
if( !params.blacklist_bed ) error "Provide --blacklist_bed"
if( !params.picard_jar ) error "Provide --picard_jar"

Channel
  .fromPath(params.sample_sheet)
  .splitCsv(header: true, sep: '\t')
  .map { row -> tuple(row.sample_id, file(row.read1), file(row.read2), file(row.control_bam)) }
  .set { samples_ch }

process FASTQC_CHIP {
  tag "${sample_id}"
  publishDir "${params.outdir}/fastqc_raw", mode: 'copy'

  input:
  tuple val(sample_id), path(read1), path(read2), path(control_bam)

  output:
  tuple val(sample_id), path(read1), path(read2), path(control_bam)

  script:
  """
  fastqc -t ${params.threads} ${read1} ${read2}
  """
}

process ALIGN_AND_CLEAN_CHIP {
  tag "${sample_id}"
  publishDir "${params.outdir}/clean_bam", mode: 'copy'

  input:
  tuple val(sample_id), path(read1), path(read2), path(control_bam)

  output:
  tuple val(sample_id), path("${sample_id}.clean.bam"), path(control_bam)

  script:
  """
  bowtie2 -x ${params.bowtie2_index} -1 ${read1} -2 ${read2} \\
    --very-sensitive --no-mixed --no-discordant -p ${params.threads} | \\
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
  """
}

process CALL_MACS2_CHIP {
  tag "${sample_id}"
  publishDir "${params.outdir}/peaks_macs2", mode: 'copy'

  when:
  params.peak_caller == 'macs2'

  input:
  tuple val(sample_id), path(clean_bam), path(control_bam)

  output:
  path("${sample_id}_peaks.narrowPeak")

  script:
  """
  macs2 callpeak -t ${clean_bam} -c ${control_bam} -f BAMPE -g mm -B --SPMR -q ${params.macs2_qvalue} -n ${sample_id}
  cp ${sample_id}_peaks.narrowPeak ${sample_id}_peaks.narrowPeak
  """
}

process CALL_SICER2_CHIP {
  tag "${sample_id}"
  publishDir "${params.outdir}/peaks_sicer2", mode: 'copy'

  when:
  params.peak_caller == 'sicer2'

  input:
  tuple val(sample_id), path(clean_bam), path(control_bam)

  output:
  path("${sample_id}.sicer2.done")

  script:
  """
  bedtools bamtobed -i ${clean_bam} > ${sample_id}.treatment.bed
  bedtools bamtobed -i ${control_bam} > ${sample_id}.control.bed
  sicer -t ${sample_id}.treatment.bed -c ${sample_id}.control.bed -s ${params.species} -w ${params.sicer_window} -g ${params.sicer_gap} -o sicer_${sample_id}
  touch ${sample_id}.sicer2.done
  """
}

workflow {
  checked = FASTQC_CHIP(samples_ch)
  cleaned = ALIGN_AND_CLEAN_CHIP(checked)
  CALL_MACS2_CHIP(cleaned)
  CALL_SICER2_CHIP(cleaned)
}
