process SEQUENCE_COMPARISON {

    tag { sample_id }
    publishDir path: 'blast_results', pattern: '*blast.with_cov.txt', mode: 'copy'
    publishDir path: 'blast_results_pairwise', pattern: '*pairwise.blast.txt', mode: 'copy'    

    input:
    tuple val(well), val(sample_id), path(ref_fa), path(assembled_fa)

    output:
    tuple val(sample_id), path("*")
    

    script:
    """
    # Tabular output
    blastn \\
        -query "${assembled_fa}" \\
        -subject "${ref_fa}" \\
        -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen" \\
        -out "${sample_id}.blast.txt"

    # Add header and compute coverage
    echo -e "qseqid\\tsseqid\\tpident\\tlength\\tmismatch\\tgapopen\\tqstart\\tqend\\tsstart\\tsend\\tevalue\\tbitscore\\tqlen\\tslen" \\
        | cat - "${sample_id}.blast.txt" > temp && mv temp "${sample_id}.blast.txt"

    awk 'BEGIN{OFS="\\t"} {cov=\$4/\$13; print \$0,cov}' "${sample_id}.blast.txt" > "${sample_id}.blast.with_cov.txt"

    # Pairwise alignment output
    blastn \\
        -query "${assembled_fa}" \\
        -subject "${ref_fa}" \\
        -outfmt 0 \\
        -out "${sample_id}.pairwise.blast.txt"
    """
}
