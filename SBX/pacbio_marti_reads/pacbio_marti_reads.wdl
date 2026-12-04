version 1.0

# PacBio Kinnex reads after Marti (classified, untrimmed) -> full-length reads in sequencing orientation, for step 1
# (BarcodeExtractAndCorrect with read_orientation "sequenced") like SBX reads. Per input file:
# - keep only reads whose Marti label (lb) is Proper (proper_only; Marti's own trimmed output is not used: it trims);
# - reorient by the Marti structure (st): the first adapter token decides. 5p: adapterA / adapterA_TSO = forward (as is),
#   adapterA_RC / adapterA_TSO_RC = reverse (reverse complemented); 3p: adapterB / adapterB_RC. Reads with none -> unmatched.
# Input: Marti classified BAMs, or FASTQs already reoriented by this rule (reoriented = true: only the label filter applies).
# The lb / st / ch tags stay in the FASTQ headers. Outputs: *.oriented.fastq.gz (step-1 input), *.unmatched.fastq.gz, *.counts.tsv.
workflow PacBio_MartiReads {
    input {
        Array[File]+ inputs
        String chemistry               # 10x_5p | 10x_3p
        Boolean reoriented = false     # inputs are FASTQs already reoriented (keep orientation, filter only)
        Boolean proper_only = true
        String docker = "us-central1-docker.pkg.dev/methods-dev-lab/misc-utilities/bam_dedup_qc:0.2.0" # samtools + python3
    }

    scatter (f in inputs) {
        call MartiReads {
            input:
                input_file = f,
                chemistry = chemistry,
                reoriented = reoriented,
                proper_only = proper_only,
                docker = docker
        }
    }

    output {
        Array[File] reads = flatten(MartiReads.reads)
        Array[File] unmatched = MartiReads.unmatched
        Array[File] counts = MartiReads.counts
    }
}

task MartiReads {
    input {
        File input_file
        String chemistry
        Boolean reoriented
        Boolean proper_only
        String docker
        Int cpu = 4
        Int memory_gb = 8
        Int preemptible = 2
    }

    String base = sub(sub(basename(input_file), "\\.bam$", ""), "\\.fastq\\.gz$", "")
    Int disk_gb = ceil(3 * size(input_file, "GB")) + 20

    command <<<
        set -euo pipefail
        if [[ "~{input_file}" == *.bam ]]; then
            samtools fastq -@ 2 -T lb,st,ch "~{input_file}" 2> /dev/null
        else
            gzip -dc "~{input_file}"
        fi | python3 -c '
import sys, subprocess, collections
base, chem, reor, proper = sys.argv[1], sys.argv[2], sys.argv[3] == "true", sys.argv[4] == "true"
FWD = {"10x_5p": {"adaptera", "adaptera_tso"}, "10x_3p": {"adapterb"}}[chem]
REV = {"10x_5p": {"adaptera_rc", "adaptera_tso_rc"}, "10x_3p": {"adapterb_rc"}}[chem]
RC = str.maketrans("ACGTRYMKBDHVNacgtrymkbdhvn", "TGCAYRKMVHDBNtgcayrkmvhdbn")
def out(name):
    return subprocess.Popen(["sh", "-c", "gzip -1 > " + name], stdin=subprocess.PIPE, text=True, bufsize=1 << 20)
names = [base + ".oriented.fastq.gz"] if reor else [base + ".forward.oriented.fastq.gz", base + ".reverse_rc.oriented.fastq.gz"]
w = [out(n) for n in names] + [out(base + ".unmatched.fastq.gz")]
fo, ro, uo = (w[0].stdin, w[0].stdin, w[1].stdin) if reor else (w[0].stdin, w[1].stdin, w[2].stdin)
lab = collections.Counter(); n = collections.Counter()
inp = sys.stdin
while True:
    h = inp.readline()
    if not h: break
    s = inp.readline(); p = inp.readline(); q = inp.readline()
    t = dict(x.split(":", 2)[::2] for x in h.rstrip("\n").split("\t")[1:] if x.count(":") >= 2)
    lb = t.get("lb", ""); lab[lb] += 1
    if proper and lb != "Proper": n["label_filtered"] += 1; continue
    if reor: fo.write(h + s + p + q); n["kept"] += 1; continue
    k = "unmatched"
    for tok in t.get("st", "").lower().split("..."):
        if tok in REV: k = "reverse_rc"; break
        if tok in FWD: k = "forward"; break
    n[k] += 1
    if k == "forward": fo.write(h + s + p + q)
    elif k == "reverse_rc": ro.write(h + s.rstrip("\n").translate(RC)[::-1] + "\n" + p + q.rstrip("\n")[::-1] + "\n")
    else: uo.write(h + s + p + q)
for x in w: x.stdin.close(); assert x.wait() == 0
with open(base + ".counts.tsv", "w") as f:
    f.write("file\tkey\treads\n")
    for k, v in sorted(n.items()): f.write(f"{base}\t{k}\t{v}\n")
    for k, v in sorted(lab.items()): f.write(base + "\tlb:" + (k or "none") + "\t" + str(v) + "\n")
' "~{base}" "~{chemistry}" "~{reoriented}" "~{proper_only}"
        cat "~{base}.counts.tsv"
    >>>

    output {
        Array[File] reads = glob("~{base}*.oriented.fastq.gz")
        File unmatched = "~{base}.unmatched.fastq.gz"
        File counts = "~{base}.counts.tsv"
    }

    runtime {
        docker: docker
        cpu: cpu
        memory: memory_gb + " GB"
        disks: "local-disk ~{disk_gb} SSD"
        preemptible: preemptible
    }
}
