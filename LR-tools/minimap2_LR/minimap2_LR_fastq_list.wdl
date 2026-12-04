version 1.0


task Minimap2MultiFastqTask {
    input {
        Array[File] inputFastqs
        File referenceGenome
        File ?juncBED
        File ?vcoordTable # *_mini contig -> genome intervals of a compact-contig reference (needs an image with the vcoord patch + liftmini)
        # With a compact-contig (masked + *_mini) reference, add -f <the stock genome's mid_occ> to customArguments (GRCh38-2024-A,
        # splice index k15 w5: -f 765): minimap2's default -f 0.0002 is a fraction turned into a minimizer occurrence cutoff from the
        # loaded index, and the masked + mini index gives a different cutoff, changing repeat filtering genome-wide; the integer
        # keeps the stock genome's cutoff (value: 'mid_occ' line of a stock-genome run's log).
        File ?headerLines # SAM header lines to add (e.g. collapse --header-out: @CO priming= / output_orient=)
        String sampleName
        String readType
        String ?customArguments
        Boolean keepComments = true
        Boolean keepUnmapped = true
        Boolean allowSecondary = true
        Int cpu = 30
        Int sortThreads = 2
        String sortMemory = "768M"
        Int memoryGB = 59
        Int? diskSizeGB
        Int preemptible_tries = 3
        String docker = "us-central1-docker.pkg.dev/methods-dev-lab/minimap2/minimap2:2.30-slim"
    }

    Int cpu_tier = if cpu <= 4 then 4
        else if cpu <= 8 then 8
        else if cpu <= 16 then 16
        else if cpu <= 30 then 30
        else if cpu <= 60 then 60
        else if cpu <= 90 then 90
        else if cpu <= 180 then 180
        else 360
    Int mem_tier = if memoryGB <= 32 then 4
        else if memoryGB <= 64 then 8
        else if memoryGB <= 128 then 16
        else if memoryGB <= 240 then 30
        else if memoryGB <= 480 then 60
        else if memoryGB <= 720 then 90
        else if memoryGB <= 1440 then 180
        else 360
    Int effective_cpu = if cpu_tier >= mem_tier then cpu_tier else mem_tier
    # c3d-highcpu RAM per tier isn't a clean 2 GB/vCPU multiple at every size (e.g. 59 GB, not
    # 60, at the 30-vCPU tier), so the real values are listed explicitly.
    Int highcpu_ram = if effective_cpu == 4 then 8
        else if effective_cpu == 8 then 16
        else if effective_cpu == 16 then 32
        else if effective_cpu == 30 then 59
        else if effective_cpu == 60 then 118
        else if effective_cpu == 90 then 177
        else if effective_cpu == 180 then 354
        else 708
    String machine_type = if memoryGB <= highcpu_ram
        then "c3d-highcpu-~{effective_cpu}"
        else if memoryGB <= effective_cpu * 4
        then "c3d-standard-~{effective_cpu}"
        else "c3d-highmem-~{effective_cpu}"

    Int effective_disk = select_first([diskSizeGB, ceil(size(inputFastqs, "GB") * 4 + size(referenceGenome, "GB") + 20)])
    String extra_arg = if allowSecondary then "" else "--secondary=no"
    String extra_arg2 = if keepUnmapped then "" else "--sam-hit-only"
    String extra_arg3 = if keepComments then "-y" else ""
    String custom_args = select_first([customArguments, ""])
    String sorted_bam_name = "~{sampleName}.aligned.sorted.bam"
    String sorted_bam_index_name = "~{sampleName}.aligned.sorted.bam.bai"

    command <<<
        set -euo pipefail

        minimap2_preset=""

        if [ "~{readType}" == "PacBioCLR" ]; then
            minimap2_preset="map-pb"
        elif [ "~{readType}" == "ONTGenomic" ]; then
            minimap2_preset="map-ont"
        elif [ "~{readType}" == "PacBioHiFi" ]; then
            minimap2_preset="map-hifi"
        elif [ "~{readType}" == "SplicedLongReads" ]; then
            minimap2_preset="splice"
        elif [ "~{readType}" == "SplicedHQ" ]; then
            minimap2_preset="splice:hq -ub" # SBX and PacBio single-cell records
        elif [ "~{readType}" == "ONTDirectRNA" ]; then
            minimap2_preset="splice -uf -k14"
        elif [ "~{readType}" == "PacBioIsoSeq" ]; then
            minimap2_preset="splice:hq -uf"
        elif [ "~{readType}" == "ONTGenomicQ20" ]; then
            minimap2_preset="lr:hq"
        elif [ "~{readType}" == "None" ]; then
            minimap2_preset=""
        else
            echo "Invalid readType: ~{readType}"
            exit 1
        fi

        if [ -n "${minimap2_preset}" ]; then
            preset_arg="-x ${minimap2_preset}"
        else
            preset_arg=""
        fi
        # Images with liftmini (vcoord patch): liftmini lifts *_mini alignments with vcoordTable (checked against the reference
        # first; the patched minimap2 reads it from MM_VCOORD), adds headerLines (-H), fails on *_mini contigs without a table.
        # Images without liftmini: no vcoordTable; headerLines inserted with awk.
        if command -v liftmini > /dev/null; then
            ~{if defined(vcoordTable) then "liftmini -c " + referenceGenome + " " + vcoordTable + "\n        export MM_VCOORD=" + vcoordTable else ""}
            post_align() { liftmini ~{if defined(headerLines) then "-H " + headerLines else ""} ~{vcoordTable}; }
        elif [ -n "~{default="" vcoordTable}" ]; then
            echo "vcoordTable needs an image with liftmini and the vcoord patch (minimap2:2.31-vcoord-liftmini)" >&2; exit 1
        else
            post_align() { if [ -n "~{default="" headerLines}" ]; then awk 'NR==FNR{c=c $0 "\n";next} h||/^@/{print;next} {printf "%s",c;h=1;print} END{if(!h)printf "%s",c}' "~{default="" headerLines}" -; else cat; fi; }
        fi
        minimap2 ~{extra_arg2} ~{extra_arg3} -a ${preset_arg} ~{custom_args} ~{if defined(juncBED) then "--junc-bed " + juncBED else ""} ~{extra_arg} -t ~{effective_cpu} ~{referenceGenome} '~{sep="' '" inputFastqs}' \
            | post_align \
            | samtools sort --no-PG --write-index -@ ~{sortThreads} -m ~{sortMemory} -O BAM \
                -o ~{sorted_bam_name}##idx##~{sorted_bam_index_name} -

        samtools flagstat ~{sorted_bam_name} > ~{sampleName}_alignment.flagstat.txt
    >>>

    output {
        File minimap2_bam = "~{sorted_bam_name}"
        File minimap2_bam_index = "~{sorted_bam_index_name}"
        File alignment_flagstat = "~{sampleName}_alignment.flagstat.txt"
    }

    # cpu/memory intentionally omitted: GCP Batch has a known bug where specifying both
    # predefinedMachineType and an explicit compute_resource (cpu_milli/memory_mib) can
    # spuriously reject an otherwise-valid combination ("machine_type ... cannot satisfy
    # compute_resource ..."), even when the values exactly match the machine type's real spec.
    # Let predefinedMachineType alone determine the shape.
    runtime {
        predefinedMachineType: "~{machine_type}"
        disks: "local-disk ~{effective_disk} SSD"
        docker: docker
        preemptible: preemptible_tries
    }
}


workflow Minimap2_LR_fastq_list {
    meta {
        description: "Run one Minimap2 call against an ordered list of FASTQ files to produce a single aligned sorted BAM and BAM index."
    }

    input {
        Array[File] inputFastqs
        File referenceGenome
        File ?juncBED
        File ?vcoordTable # *_mini contig -> genome intervals of a compact-contig reference (needs an image with the vcoord patch + liftmini)
        # With a compact-contig (masked + *_mini) reference, add -f <the stock genome's mid_occ> to customArguments (GRCh38-2024-A,
        # splice index k15 w5: -f 765): minimap2's default -f 0.0002 is a fraction turned into a minimizer occurrence cutoff from the
        # loaded index, and the masked + mini index gives a different cutoff, changing repeat filtering genome-wide; the integer
        # keeps the stock genome's cutoff (value: 'mid_occ' line of a stock-genome run's log).
        File ?headerLines # SAM header lines to add (e.g. collapse --header-out: @CO priming= / output_orient=)
        String sampleName
        String readType
        String ?customArguments
        Boolean keepComments = true
        Boolean keepUnmapped = true
        Boolean allowSecondary = false
        Int cpu = 30
        Int sortThreads = 2
        String sortMemory = "768M"
        Int memoryGB = 59
        Int ?diskSizeGB
        Int preemptible_tries = 3
    }

    Int effective_diskSizeGB = select_first([diskSizeGB, ceil(size(inputFastqs, "GB") * 4 + size(referenceGenome, "GB") + 20)])

    call Minimap2MultiFastqTask as minimap2_run {
        input:
            inputFastqs = inputFastqs,
            referenceGenome = referenceGenome,
            juncBED = juncBED,
            vcoordTable = vcoordTable,
            headerLines = headerLines,
            sampleName = sampleName,
            readType = readType,
            customArguments = customArguments,
            keepComments = keepComments,
            keepUnmapped = keepUnmapped,
            allowSecondary = allowSecondary,
            cpu = cpu,
            sortThreads = sortThreads,
            sortMemory = sortMemory,
            memoryGB = memoryGB,
            diskSizeGB = effective_diskSizeGB,
            preemptible_tries = preemptible_tries
    }

    output {
        File minimap2_bam = minimap2_run.minimap2_bam
        File minimap2_bam_index = minimap2_run.minimap2_bam_index
        File alignment_flagstat = minimap2_run.alignment_flagstat
    }
}
