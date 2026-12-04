version 1.0

import "minimap2_LR_fastq_list.wdl" as minimap2_input_list


workflow Minimap2_LR_fastq_list_from_set {
    meta {
        description: "Sample-set wrapper to run one Minimap2 alignment from multiple FASTQs."
    }

    input {
        Array[String] sample_names
        Array[Array[File]] fastq_pairs
        File referenceGenome
        File ?juncBED
        File ?vcoordTable # compact-contig reference only (needs minimap2_docker with the vcoord patch + liftmini)
        # With a compact-contig (masked + *_mini) reference, add -f <the stock genome's mid_occ> to customArguments (GRCh38-2024-A,
        # splice index k15 w5: -f 765): minimap2's default -f 0.0002 is a fraction turned into a minimizer occurrence cutoff from the
        # loaded index, and the masked + mini index gives a different cutoff, changing repeat filtering genome-wide; the integer
        # keeps the stock genome's cutoff (value: 'mid_occ' line of a stock-genome run's log).
        # SAM header lines per sample (same order as sample_names; e.g. PreAlignmentCollapse records_header); [] = none
        Array[File] header_lines = []
        File? no_header # leave unset
        String readType
        String ?customArguments
        Boolean keepComments = true
        Boolean keepUnmapped = true
        Boolean allowSecondary = true
        Int cpu = 30
        Int sortThreads = 2
        String sortMemory = "768M"
        Int memoryGB = 59
        Int preemptible_tries = 3
        String minimap2_docker = "us-central1-docker.pkg.dev/methods-dev-lab/minimap2/minimap2:2.30-slim"
    }

    Array[Int] lane_indexes = range(length(sample_names))

    scatter (i in lane_indexes) {
        call minimap2_input_list.Minimap2MultiFastqTask as align {
            input:
                inputFastqs = fastq_pairs[i],
                referenceGenome = referenceGenome,
                juncBED = juncBED,
                vcoordTable = vcoordTable,
                headerLines = if length(header_lines) > i then header_lines[i] else no_header,
                sampleName = sample_names[i],
                readType = readType,
                customArguments = customArguments,
                keepComments = keepComments,
                keepUnmapped = keepUnmapped,
                allowSecondary = allowSecondary,
                cpu = cpu,
                sortThreads = sortThreads,
                sortMemory = sortMemory,
                memoryGB = memoryGB,
                preemptible_tries = preemptible_tries,
                docker = minimap2_docker
        }
    }

    output {
        Array[File] minimap2_bams = align.minimap2_bam
        Array[File] minimap2_bam_indexes = align.minimap2_bam_index
        Array[File] alignment_flagstats = align.alignment_flagstat
    }
}
