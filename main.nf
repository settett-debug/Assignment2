#!/usr/bin/env nextflow

/*
 * Assignment 2 – Task 1
 * Filters FASTA sequences by GC fraction and writes qualifying entries to output.txt
 */

params.inputFile = params.inputFile ?: null
params.cutoff    = params.cutoff    ?: 0.5

if( !params.inputFile ) {
    error "Missing required parameter: --inputFile"
}

process filterByGC {

    input:
    path fastaFile
    val  cutoff

    output:
    path "output.txt", emit: filtered

    script:
    """
    python3 - << 'PY'
    import sys

    fasta_path = "${fastaFile}"
    cutoff = float("${cutoff}")

    def gc_fraction(seq: str) -> float:
        seq = seq.upper()
        if not seq:
            return 0.0
        gc = seq.count("G") + seq.count("C")
        return gc / len(seq)

    def write_record(out, header, seq):
        out.write(header + "\\n")
        out.write(seq + "\\n")

    header = None
    seq_chunks = []

    with open(fasta_path, "r") as f, open("output.txt", "w") as out:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                # flush previous record
                if header is not None:
                    seq = "".join(seq_chunks)
                    if gc_fraction(seq) > cutoff:
                        write_record(out, header, seq)
                header = line
                seq_chunks = []
            else:
                seq_chunks.append(line)

        # flush last record
        if header is not None:
            seq = "".join(seq_chunks)
            if gc_fraction(seq) > cutoff:
                write_record(out, header, seq)
    PY
    """
}

workflow {

    // Create a path channel from the user-provided FASTA file
    input_ch = Channel.fromPath(params.inputFile)

    // Run the process with the FASTA path and cutoff value
    filterByGC(input_ch, params.cutoff)
}
