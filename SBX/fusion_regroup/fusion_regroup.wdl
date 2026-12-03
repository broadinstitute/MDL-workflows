version 1.0

# Chimeric molecules for CTAT-LR-fusion as collapse records. Alternative to CTAT-LR-fusion on CUDLL's supplementary-alignment
# reads (CUDLL_supplementary_bam -> BamToFastq), which stays as it is so both can be compared.
# Per CUDLL shard: CUDLL's fusion UMI table lists the chimeric molecules of the final BAM (SA, DC > DS) with their pass-1 UMIs;
# collapse --regroup collapses only those reads of the shard's input BAM, each under its molecule's UB, and splits off chimeric
# reads that the molecule's other reads contradict. Records carry CB / UB in the FASTQ header (CTAT-LR-fusion names them
# CB^UMI^record) and ZJ (chimeric members, junction, members reaching past it).
# CTAT-LR-fusion: transcripts = fusion_records_fastq; num_total_reads = CUDLL_total_reads (molecules), not the raw read count.
workflow FusionRegroup {
    input {
        Array[File]+ input_bams        # CUDLL_scattered input_bams (aligned reads)
        Array[File]+ fusion_umi_tables # CUDLL_scattered CUDLL_fusion_umi_tables (emit_fusion_umi_tables = true), same order as input_bams
        String sample_name
        String priming                 # 5p | 3p (as for CUDLL)
        Int ref_end_tol = 2
        String extra_args = ""         # other collapse options
        Int threads = 8
        Int memory_gb = 32             # collapse keeps only the listed reads (~0.55 GB per million)
        String docker_image            # precollapse >= 0.2.0 (collapse --regroup)
    }

    scatter (i in range(length(input_bams))) {
        call Regroup {
            input:
                input_bam = input_bams[i],
                umi_table = fusion_umi_tables[i],
                priming = priming,
                ref_end_tol = ref_end_tol,
                extra_args = extra_args,
                threads = threads,
                memory_gb = memory_gb,
                docker_image = docker_image
        }
    }

    call ConcatFastq {
        input:
            fastqs = Regroup.records,
            output_name = sample_name + ".fusion_records.fq.gz",
            docker_image = docker_image
    }

    output {
        File        fusion_records_fastq = ConcatFastq.merged
        Array[File] fusion_regroup_logs  = Regroup.collapse_log
    }
}

task Regroup {
    input {
        File input_bam
        File umi_table
        String priming
        Int ref_end_tol
        String extra_args
        Int threads
        Int memory_gb
        String docker_image
    }

    String prefix = basename(input_bam, ".bam")
    Int disk_gb = ceil(size(input_bam, "GB") + size(umi_table, "GB")) + 20

    command <<<
        set -euo pipefail
        collapse -p ~{priming} -t ~{threads} --ref-end-tol ~{ref_end_tol} ~{extra_args} --regroup ~{umi_table} \
            -o ~{prefix}.fusion_records.fq.gz ~{input_bam} 2> ~{prefix}.collapse.log
    >>>

    output {
        File records = "~{prefix}.fusion_records.fq.gz"
        File collapse_log = "~{prefix}.collapse.log"
    }

    runtime {
        docker: docker_image
        cpu: threads
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{disk_gb} SSD"
        preemptible: 2
    }
}

task ConcatFastq {
    input {
        Array[File] fastqs
        String output_name
        String docker_image
    }

    Int disk_gb = ceil(2 * size(fastqs, "GB")) + 10

    command <<<
        set -euo pipefail
        cat ~{sep=' ' fastqs} > ~{output_name} # gzip members concatenate
    >>>

    output {
        File merged = output_name
    }

    runtime {
        docker: docker_image
        cpu: 1
        memory: "2 GB"
        disks: "local-disk ~{disk_gb} SSD"
        preemptible: 2
    }
}
