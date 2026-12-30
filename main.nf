nextflow.enable.dsl=2

process QC_TRIM {
    publishDir "${params.outdir}/qc", mode: 'copy', pattern: "*.{html,json}"

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}_1.clean.fastq.gz"), path("${sample_id}_2.clean.fastq.gz"), emit: clean_reads
    path "${sample_id}.fastp.html"
    path "${sample_id}.fastp.json"

    script:
    """
    fastp \
      -i ${reads[0]} -I ${reads[1]} \
      -o ${sample_id}_1.clean.fastq.gz \
      -O ${sample_id}_2.clean.fastq.gz \
      --detect_adapter_for_pe \
      --qualified_quality_phred 20 \
      --length_required 35 \
      --thread ${task.cpus} \
      --html ${sample_id}.fastp.html \
      --json ${sample_id}.fastp.json
    """
}

process INDEX_REF {
    input:
    path ref

    output:
    tuple path(ref), path("${ref}.*")

    script:
    """
    bwa index ${ref}
    samtools faidx ${ref}
    """
}

process ALIGN_AND_SORT {
    publishDir "${params.outdir}/bam", mode: 'copy', pattern: "*.{bam,bai,flagstat.txt}"

    input:
    tuple val(sample_id), path(r1), path(r2)
    tuple path(ref), path(ref_idx)

    output:
    tuple val(sample_id), path("${sample_id}.sorted.bam"), path("${sample_id}.sorted.bam.bai"), emit: bam
    path "${sample_id}.flagstat.txt"

    script:
    """
    bwa mem -t ${task.cpus} ${ref} ${r1} ${r2} \
      | samtools sort -@ ${task.cpus} -o ${sample_id}.sorted.bam
    samtools index ${sample_id}.sorted.bam
    samtools flagstat ${sample_id}.sorted.bam > ${sample_id}.flagstat.txt
    """
}

process CALL_AND_FILTER {
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)
    tuple path(ref), path(ref_idx)

    output:
    path "${sample_id}.raw.vcf"
    path "${sample_id}.filtered.vcf"
    path "${sample_id}.pass_variants.tsv"

    script:
    """
    bcftools mpileup -Ou -f ${ref} ${bam} \
      -a FORMAT/DP,FORMAT/AD --threads ${task.cpus} \
      | bcftools call -mv --ploidy 1 --threads ${task.cpus} -Ov -o ${sample_id}.raw.vcf

    bcftools filter -s LowQual -e 'QUAL < ${params.min_qual} || INFO/DP < ${params.min_dp}' \
      ${sample_id}.raw.vcf -Ov -o ${sample_id}.filtered.vcf

    echo -e "POS\tREF\tALT\tQUAL\tDP\tTYPE" > ${sample_id}.pass_variants.tsv
    bcftools query -f '%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP\t%TYPE\n' \
      -i 'FILTER="PASS"' ${sample_id}.filtered.vcf \
      >> ${sample_id}.pass_variants.tsv
    """
}

workflow {
    reads_ch = Channel.fromFilePairs(params.reads, checkIfExists: true)
    ref_ch   = Channel.fromPath(params.ref, checkIfExists: true)

    QC_TRIM(reads_ch)
    INDEX_REF(ref_ch)
    ALIGN_AND_SORT(QC_TRIM.out.clean_reads, INDEX_REF.out)
    CALL_AND_FILTER(ALIGN_AND_SORT.out.bam, INDEX_REF.out)
}
