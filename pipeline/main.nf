nextflow.enable.dsl=2

params.reads1 = "${projectDir}/../data/raw/LinkPrep_10M_R1.fastq.gz"
params.reads2 = "${projectDir}/../data/raw/LinkPrep_10M_R2.fastq.gz"
params.ref    = "${projectDir}/../data/reference"

workflow {

    reads_ch = Channel.of( tuple(file(params.reads1), file(params.reads2)) )
    ref_ch   = Channel.of(file(params.ref))

    bwa_out = BWA_MEM(reads_ch, file(params.ref))
    bam_out = SAMTOOLS_VIEW(bwa_out)
    sorted  = SAMTOOLS_SORT(bam_out)
    indexed = SAMTOOLS_INDEX(sorted)

    DEEPVARIANT(indexed, ref_ch)
}

process BWA_MEM {

    input:
    tuple path(read1), path(read2)
    path ref

    output:
    path "aln.sam"

    script:
    """
    bwa mem ${ref}/chr20.fasta ${read1} ${read2} > aln.sam
    """
}

process SAMTOOLS_VIEW {

    input:
    path sam

    output:
    path "aln.bam"

    script:
    """
    samtools view -Sb ${sam} > aln.bam
    """
}

process SAMTOOLS_SORT {

    input:
    path bam

    output:
    path "aln_sorted.bam"

    script:
    """
    samtools sort ${bam} -o aln_sorted.bam
    """
}

process SAMTOOLS_INDEX {

    input:
    path bam

    output:
    tuple path(bam), path("aln_sorted.bam.bai")

    script:
    """
    samtools index ${bam}
    """
}

process DEEPVARIANT {

    publishDir : "${projectDir}/../results", mode: 'copy'

    input:
    tuple path(bam), path(bai)
    path ref

    output:
    path "output.vcf"

    script:
    """
    /opt/deepvariant/bin/run_deepvariant \
      --model_type=WGS \
      --ref=${ref}/chr20.fasta \
      --reads=${bam} \
      --output_vcf=output.vcf \
      --num_shards=${task.cpus}
    """
}
