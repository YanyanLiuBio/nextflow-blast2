nextflow.enable.dsl = 2

include { SEQUENCE_COMPARISON } from './modules/sequence_comparison.nf'

params.reference_map = "reference_map.csv"
params.sample_map    = "sample_map.csv"

// ======================
// REF CHANNEL
// ======================
ref_channel = Channel
    .fromPath(params.reference_map)
    .splitCsv(header: true)
    .map { row ->
        tuple(row.well, file(row.ref))
    }

// ======================
// SAMPLE CHANNEL
// ======================
sample_channel = Channel
    .fromPath(params.sample_map)
    .splitCsv(header: true)
    .map { row ->
        def path_str  = row.assembled_fasta
        def base_name = path_str.substring(
            path_str.lastIndexOf('/') + 1,
            path_str.lastIndexOf('.')
        )
        tuple(row.well, file(path_str), base_name)
    }

// ======================
// CROSS + MATCH BY WELL
// ======================
combined_channel = ref_channel
    .cross(sample_channel)
    .filter { ref, sample ->
        ref[0].toUpperCase() == sample[0].toUpperCase()
    }
    .map { ref, sample ->
        tuple(
            ref[0],        // well
            sample[2],     // sample_id (base_name)
            ref[1],        // ref_fa
            sample[1]      // assembled_fa
        )
    }

// ======================
// DEBUG / SANITY CHECKS
// ======================
ref_channel
    .map { it[0] }
    .collect()
    .view { ">> Reference wells: ${it.unique()}" }

sample_channel
    .map { it[0] }
    .collect()
    .view { ">> Sample wells: ${it.unique()}" }

combined_channel
    .view { "COMBINED: $it" }
    .count()
    .view { ">> Combined channel count: $it" }

// ======================
// WORKFLOW
// ======================
workflow {
    SEQUENCE_COMPARISON(combined_channel)
}
