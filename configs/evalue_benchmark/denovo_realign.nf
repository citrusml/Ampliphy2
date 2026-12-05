#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
 * ==============================================================================
 * E-value Benchmark: Re-align post-MaxAlign de novo MSAs (`denovo_maxa_on`)
 *
 * Reads existing `results_evalue_bench/<taxon>/e_<ev>/denovo_maxa_on/msa/*.fa`,
 * strips gaps, re-runs MAFFT de novo, and executes downstream tree inference,
 * impoverished tree inference, and TCS/TCSr2 evaluation under variant
 * `denovo_maxa_on_realign`.
 * ==============================================================================
 */

include {
    denovo_infer_msa_ml;
    denovo_infer_fastme_poisson;
    denovo_infer_msa_nj;
    denovo_infer_gs_poisson;
    compute_denovo_tcs;
    denovo_build_imp_msa_and_matrix;
    denovo_imp_infer_msa_ml;
    denovo_imp_infer_fastme_poisson;
    denovo_imp_infer_msa_nj;
    denovo_imp_infer_gs_poisson;
    compute_denovo_imp_tcs
} from './denovo.nf'

process denovo_realign_msa {
    label 'short'
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/msa" }, mode: 'copy',
        pattern: '*.denovo.fa', saveAs: { _fn -> "${id}.fa" }

    input:
        tuple val(id), val(eval_val), val(variant), path(post_maxalign_fa, stageAs: 'post_maxalign.fa'), path(ori_fa, stageAs: 'ori.fa')

    output:
        tuple val(id), val(eval_val), val(variant), path("${id}.denovo.fa"), path("${id}.denovo.poisson.phy"), path('ori.fa'), path('_added_only.fa'), emit: denovo_data

    script:
        def threads = task.cpus ?: 4
        """
        set -euo pipefail
        awk '/^>/{print; next} {gsub(/-/, ""); print}' post_maxalign.fa > _unaligned.fa

        awk '/^>/{print substr(\$1,2)}' ori.fa > _ori_ids.txt
        awk -v kf="_ori_ids.txt" '
            BEGIN { while ((getline l < kf) > 0) ori[l] = 1 }
            /^>/ {
                sid = substr(\$1, 2)
                keep = !(sid in ori)
            }
            keep { print }
        ' _unaligned.fa > _added_only.fa

        mafft --anysymbol --quiet --auto --thread ${threads} --threadit 0 _unaligned.fa \
        | awk '/^>/{if(x) print x; print; x=""; next} {x=x\$0} END{print x}' \
        > "${id}.denovo.fa"

        python3 -m src.msa_distance matrix "${id}.denovo.fa" "${id}.denovo.poisson.phy"
        """
}

workflow {
    def eval_list = (params.evalues ?: '1e-100,1e-10,1e-3,1e-1,1e-0').toString().split(',').collect { it.trim() }.findAll { it }
    def target_variant = 'denovo_maxa_on_realign'

    def mad_script   = file(params.mad_script)
    def tcs_script   = file(params.tcs_script)
    def lineage_file = file(params.lineage_file)

    channel
        .fromPath("${params.input_dir}/*.{fa,fasta}", checkIfExists: true)
        .map { f -> tuple(f.getSimpleName().replaceFirst(/\.(fa|fasta)$/, ''), f) }
        .set { ori_fa_ch }

    channel
        .fromList(eval_list)
        .flatMap { ev ->
            files("${params.output_dir}/e_${ev}/denovo_maxa_on/msa/*.fa").collect { f ->
                def id = f.getSimpleName().replaceFirst(/\.fa$/, '')
                tuple(id, ev, target_variant, f)
            }
        }
        .combine(ori_fa_ch, by: 0)
        .map { id, ev, vr, maxa_fa, ori_fa -> tuple(id, ev, vr, maxa_fa, ori_fa) }
        .set { realign_inputs }

    denovo_realign_msa(realign_inputs)
    denovo_infer_msa_ml(denovo_realign_msa.out.denovo_data, mad_script)
    denovo_infer_fastme_poisson(denovo_realign_msa.out.denovo_data, mad_script)
    denovo_infer_msa_nj(denovo_realign_msa.out.denovo_data, mad_script)
    denovo_infer_gs_poisson(denovo_realign_msa.out.denovo_data)

    denovo_infer_msa_ml.out.trees
        .mix(
            denovo_infer_fastme_poisson.out.trees,
            denovo_infer_msa_nj.out.trees,
            denovo_infer_gs_poisson.out.trees
        )
        .set { all_realign_trees }

    compute_denovo_tcs(all_realign_trees, lineage_file, tcs_script)
    compute_denovo_tcs.out.tcs_row
        .map { f -> f.text.trim() }
        .collectFile(
            name: 'denovo_realign_tcs_summary.tsv',
            seed: "family_id\tevalue\tvariant\tmethod\ttcs_amp\ttcs_enr\ttcsr2_amp\ttcsr2_enr",
            newLine: true,
            sort: true,
            storeDir: "${params.output_dir}/report"
        )

    denovo_build_imp_msa_and_matrix(denovo_realign_msa.out.denovo_data)
    denovo_imp_infer_msa_ml(denovo_build_imp_msa_and_matrix.out.imp_data, mad_script)
    denovo_imp_infer_fastme_poisson(denovo_build_imp_msa_and_matrix.out.imp_data, mad_script)
    denovo_imp_infer_msa_nj(denovo_build_imp_msa_and_matrix.out.imp_data, mad_script)
    denovo_imp_infer_gs_poisson(denovo_build_imp_msa_and_matrix.out.imp_data)

    denovo_imp_infer_msa_ml.out.imp_trees
        .mix(
            denovo_imp_infer_fastme_poisson.out.imp_trees,
            denovo_imp_infer_msa_nj.out.imp_trees,
            denovo_imp_infer_gs_poisson.out.imp_trees
        )
        .set { all_realign_imp_trees }

    compute_denovo_imp_tcs(all_realign_imp_trees, lineage_file, tcs_script)
    compute_denovo_imp_tcs.out.tcs_row
        .map { f -> f.text.trim() }
        .collectFile(
            name: 'denovo_realign_imp_tcs_summary.tsv',
            seed: "family_id\tevalue\tvariant\tmethod\ttcs_imp\ttcsr2_imp",
            newLine: true,
            sort: true,
            storeDir: "${params.output_dir}/report"
        )
}
