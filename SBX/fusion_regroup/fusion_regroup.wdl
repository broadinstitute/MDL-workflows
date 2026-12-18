version 1.0

# Chimeric molecules for CTAT-LR-fusion as collapse records. Alternative to CTAT-LR-fusion on CUDLL's supplementary-alignment
# reads (CUDLL_scattered: CUDLL_non_deduplicated_supplementary_bam = the input reads, or CUDLL_deduplicated_corrected_supplementary_bam
# = CUDLL's finished records, CUDLL >= 0.13.0 -> BamToFastq), which stay as they are so all can be compared.
# Per CUDLL shard: CUDLL's fusion UMI table lists the chimeric molecules of the final BAM (SA, DC > DS) with their pass-1 UMIs;
# collapse --regroup collapses only those reads of the shard's input BAM, each under its molecule's UB, and splits off chimeric
# reads that the molecule's other reads contradict (likely template-switch / RT-PCR chimeras): dropped, or with keep_split written
# as their own records named CB_UB_N-split (tag ZS:i:1). Records carry CB / UB in the FASTQ header (CTAT-LR-fusion names them
# CB^UMI^record) and ZJ (chimeric members, junction, members reaching past it).
# CTAT-LR-fusion: transcripts = fusion_records_fastq; num_total_reads = CUDLL_total_reads (molecules), not the raw read count.
workflow CUDLL_FusionRegroup {
    input {
        Array[File]+ input_bams        # CUDLL_scattered input_bams (aligned reads)
        Array[File]+ fusion_umi_tables # CUDLL_scattered CUDLL_fusion_umi_tables (emit_fusion_umi_tables = true), same order as input_bams
        String sample_name
        String priming                 # 5p | 3p (as for CUDLL)
        Int ref_end_tol = 2
        Boolean keep_split = false     # write split-off chimeric members as records (ZS:i:1) instead of dropping them
        String extra_args = ""         # other collapse options
        String? machine_type           # default per shard: c3d-standard-8 (32 GB), or c3d-highmem-8 (64 GB) when the table predicts > 24 GB
        String docker_image            # precollapse >= 0.3.4 (--keep-split: records named CB_UB_N-split, ZS:i:1; dropped by default)
    }

    scatter (i in range(length(input_bams))) {
        call Regroup {
            input:
                input_bam = input_bams[i],
                umi_table = fusion_umi_tables[i],
                priming = priming,
                ref_end_tol = ref_end_tol,
                keep_split = keep_split,
                extra_args = extra_args,
                machine_type = machine_type,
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
        Boolean keep_split
        String extra_args
        String? machine_type
        String docker_image
    }

    String prefix = basename(input_bam, ".bam")
    # collapse keeps only the listed reads: peak ~0.37 GB per MB of gzip table (3p group: 41 MB -> 15 GB; 5p: well below)
    Float est_gb = 0.37 * size(umi_table, "MB") + 1
    String machine = select_first([machine_type, if est_gb > 24 then "c3d-highmem-8" else "c3d-standard-8"])
    Int disk_gb = ceil(size(input_bam, "GB") + size(umi_table, "GB")) + 20

    command <<<
        set -euo pipefail
        echo "machine ~{machine}, estimated peak ~{est_gb} GB" > ~{prefix}.collapse.log
        collapse -p ~{priming} -t $(nproc) --ref-end-tol ~{ref_end_tol} ~{if keep_split then '--keep-split' else ''} ~{extra_args} --regroup ~{umi_table} \
            -o ~{prefix}.fusion_records.fq.gz ~{input_bam} 2>> ~{prefix}.collapse.log
    >>>

    output {
        File records = "~{prefix}.fusion_records.fq.gz"
        File collapse_log = "~{prefix}.collapse.log"
    }

    # cpu/memory omitted: GCP Batch mishandles predefinedMachineType together with explicit cpu/memory
    runtime {
        docker: docker_image
        predefinedMachineType: machine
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
