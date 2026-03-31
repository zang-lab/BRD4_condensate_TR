nextflow.enable.dsl=2

/*
 * RNA-seq pipeline:
 * 1. read sample sheet
 * 2. raw FastQC
 * 3. STAR alignment
 * 4. duplicate metrics and BAM QC
 * 5. RSEM quantification
 */

params.sample_sheet = params.sample_sheet ?: null
params.outdir = params.outdir ?: 'results/rnaseq'

if( !params.sample_sheet ) error "Provide --sample_sheet"
if( !params.star_index ) error "Provide --star_index"
if( !params.rsem_reference ) error "Provide --rsem_reference"
if( !params.picard_jar ) error "Provide --picard_jar"

Channel
  .fromPath(params.sample_sheet)
  .splitCsv(header: true, sep: '\t')
  .map { row -> tuple(row.sample_id, file(row.read1), file(row.read2)) }
  .set { samples_ch }

process FASTQC_RNA {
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

process STAR_ALIGN_AND_RSEM {
  tag "${sample_id}"
  publishDir "${params.outdir}/quantification", mode: 'copy'

  input:
  tuple val(sample_id), path(read1), path(read2)

  output:
  path("${sample_id}.genes.results")
  path("${sample_id}.isoforms.results")
  path("${sample_id}.Aligned.sortedByCoord.out.bam")

  script:
  """
  STAR --runMode alignReads \\
    --genomeDir ${params.star_index} \\
    --readFilesIn ${read1} ${read2} \\
    --readFilesCommand zcat \\
    --outFileNamePrefix ${sample_id}. \\
    --outFilterMultimapNmax 1 \\
    --runThreadN ${params.threads} \\
    --outSAMtype BAM SortedByCoordinate \\
    --outSAMunmapped Within \\
    --quantMode TranscriptomeSAM GeneCounts

  java -jar ${params.picard_jar} MarkDuplicates \\
    I=${sample_id}.Aligned.sortedByCoord.out.bam \\
    O=${sample_id}.Aligned.sortedByCoord.out.markdup.bam \\
    M=${sample_id}.markdup_metrics.txt \\
    ASSUME_SORT_ORDER=coordinate

  samtools index -@ ${params.threads} ${sample_id}.Aligned.sortedByCoord.out.bam
  samtools flagstat ${sample_id}.Aligned.sortedByCoord.out.bam > ${sample_id}.flagstat.txt

  rsem-calculate-expression \\
    --num-threads ${params.threads} \\
    --fragment-length-max 1000 \\
    --estimate-rspd \\
    --no-bam-output \\
    --paired-end \\
    --bam ${sample_id}.Aligned.toTranscriptome.out.bam \\
    ${params.rsem_reference} ${sample_id}
  """
}

workflow {
  checked = FASTQC_RNA(samples_ch)
  STAR_ALIGN_AND_RSEM(checked)
}
