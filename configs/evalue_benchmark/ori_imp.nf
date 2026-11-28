#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
 * ==============================================================================
 * Ori & Impoverished (keep_off only) Tree & TCS/TCSr2 Pipeline
 * ==============================================================================
 * Computes:
 *   1. ori trees & TCS/TCSr2 for all 10 methods from input_fasta/ and msa_ori/
 *   2. imp trees & TCS/TCSr2 for keep_off variants (maxa_on_keep_off, maxa_off_keep_off)
 *      from existing e_<eval>/<variant>/msa/<id>.fa
 */

process ori_msa_poisson_matrix {
    label 'minimal'
    publishDir { "${params.output_dir}/ori/matrix" }, mode: 'copy', pattern: '*.ori.poisson.phy'

    input:
        tuple val(id), path(ori_msa)

    output:
        tuple val(id), path("${id}.ori.poisson.phy"), emit: ori_msa_phy

    script:
        """
        python3 -m src.msa_distance matrix "${ori_msa}" "${id}.ori.poisson.phy"
        """
}

process ori_infer_msa_ml {
    label 'tree'
    publishDir { "${params.output_dir}/ori/tree/msa_ml" }, mode: 'copy', pattern: '*.ori.nwk'

    input:
        tuple val(id), path(ori_msa)
        path mad_script

    output:
        tuple val(id), val('msa_ml'), path("${id}.ori.nwk"), emit: ori_trees

    script:
        def threads = task.cpus ?: 4
        """
        set -euo pipefail
        NSEQ=\$(grep -c '^>' "${ori_msa}" || true)
        if [[ "\${NSEQ}" -lt 4 ]]; then
            iqtree -s "${ori_msa}" -pre "${id}.ori" -T ${threads} -m JTT+I+G4 -keep-ident
        else
            iqtree -s "${ori_msa}" -pre "${id}.ori" -T ${threads} -m JTT+I+G4 -B 1000 -keep-ident
        fi
        cp "${id}.ori.treefile" _raw.nwk
        python3 "${mad_script}" _raw.nwk -n
        head -n 1 _raw.nwk.rooted > "${id}.ori.nwk"
        python3 -m src.msa_distance clean-tree "${id}.ori.nwk"
        """
}

process ori_infer_fastme_poisson {
    label 'short'
    publishDir { "${params.output_dir}/ori/tree/fastme_poisson" }, mode: 'copy', pattern: '*.ori.nwk'

    input:
        tuple val(id), path(phy_file)
        path mad_script

    output:
        tuple val(id), val('fastme_poisson'), path("${id}.ori.nwk"), emit: ori_trees

    script:
        """
        set -euo pipefail
        fastme -m N -n -s -i "${phy_file}" -o _raw.nwk
        python3 -m src.msa_distance clean-tree _raw.nwk
        python3 "${mad_script}" _raw.nwk -n
        head -n 1 _raw.nwk.rooted > "${id}.ori.nwk"
        python3 -m src.msa_distance clean-tree "${id}.ori.nwk"
        """
}

process ori_infer_msa_nj {
    label 'short'
    publishDir { "${params.output_dir}/ori/tree/msa_nj" }, mode: 'copy', pattern: '*.ori.nwk'

    input:
        tuple val(id), path(phy_file)
        path mad_script

    output:
        tuple val(id), val('msa_nj'), path("${id}.ori.nwk"), emit: ori_trees

    script:
        """
        set -euo pipefail
        rapidnj "${phy_file}" -i pd -x _raw.nwk
        python3 -m src.msa_distance clean-tree _raw.nwk
        python3 "${mad_script}" _raw.nwk -n
        head -n 1 _raw.nwk.rooted > "${id}.ori.nwk"
        python3 -m src.msa_distance clean-tree "${id}.ori.nwk"
        """
}

process ori_infer_gs_poisson {
    label 'short'
    publishDir { "${params.output_dir}/ori/tree/gs_poisson" }, mode: 'copy', pattern: '*.ori.nwk'

    input:
        tuple val(id), path(phy_file)

    output:
        tuple val(id), val('gs_poisson'), path("${id}.ori.nwk"), emit: ori_trees

    script:
        def gs2_bin = params.gs2_bin ?: 'gs2'
        """
        set -euo pipefail
        "${gs2_bin}" -d -s -l "${phy_file}" > "${id}.ori.nwk"
        python3 -m src.msa_distance clean-tree "${id}.ori.nwk"
        """
}

process ori_psa_matrices {
    label 'short'

    input:
        tuple val(id), path(ori_fa)

    output:
        tuple val(id), path("${id}.nw.phy"), path("${id}.nw20.phy"), path("${id}.sss.phy"), emit: psa_phys

    script:
        def threads = task.cpus ?: 4
        """
        set -euo pipefail
        python3 -m src.pwa_pipeline matrix "${ori_fa}" "${id}.nw.phy" --method ver2 -t ${threads}
        python3 -m src.pwa_pipeline matrix "${ori_fa}" "${id}.nw20.phy" --method ver2 -t ${threads} --gap-open -20.0 --gap-extend -2.0
        python3 -m src.sss_distance matrix "${ori_fa}" "${id}.sss.phy" --model linear --threads ${threads} --sensitivity 7.5 --evalue 10.0
        """
}

process ori_infer_psa_trees {
    label 'short'

    input:
        tuple val(id), path(nw_phy), path(nw20_phy), path(sss_phy)
        path mad_script

    output:
        tuple val(id), val('psa_nj_nw'), path("${id}.psa_nj_nw.ori.nwk"), emit: t1
        tuple val(id), val('psa_fastme_nw'), path("${id}.psa_fastme_nw.ori.nwk"), emit: t2
        tuple val(id), val('psa_nj_nw20'), path("${id}.psa_nj_nw20.ori.nwk"), emit: t3
        tuple val(id), val('psa_fastme_nw20'), path("${id}.psa_fastme_nw20.ori.nwk"), emit: t4
        tuple val(id), val('psa_nj_sss_linear'), path("${id}.psa_nj_sss_linear.ori.nwk"), emit: t5
        tuple val(id), val('psa_fastme_sss_linear'), path("${id}.psa_fastme_sss_linear.ori.nwk"), emit: t6

    script:
        """
        set -euo pipefail
        run_rapid() {
            local phy="\$1"; local out="\$2"
            rapidnj "\$phy" -i pd -x _r.nwk
            python3 -m src.msa_distance clean-tree _r.nwk
            python3 "${mad_script}" _r.nwk -n
            head -n 1 _r.nwk.rooted > "\$out"
            python3 -m src.msa_distance clean-tree "\$out"
            rm -f _r.nwk _r.nwk.rooted
        }
        run_fastme() {
            local phy="\$1"; local out="\$2"
            fastme -m N -n -s -i "\$phy" -o _f.nwk
            python3 -m src.msa_distance clean-tree _f.nwk
            python3 "${mad_script}" _f.nwk -n
            head -n 1 _f.nwk.rooted > "\$out"
            python3 -m src.msa_distance clean-tree "\$out"
            rm -f _f.nwk _f.nwk.rooted "\${phy}_fastme_stat.txt"
        }
        run_rapid  "${nw_phy}"   "${id}.psa_nj_nw.ori.nwk"
        run_fastme "${nw_phy}"   "${id}.psa_fastme_nw.ori.nwk"
        run_rapid  "${nw20_phy}" "${id}.psa_nj_nw20.ori.nwk"
        run_fastme "${nw20_phy}" "${id}.psa_fastme_nw20.ori.nwk"
        run_rapid  "${sss_phy}"  "${id}.psa_nj_sss_linear.ori.nwk"
        run_fastme "${sss_phy}"  "${id}.psa_fastme_sss_linear.ori.nwk"
        """
}

process compute_ori_tcs {
    label 'minimal'

    input:
        tuple val(id), val(method), path(ori_tree)
        path lineage_file
        path tcs_script

    output:
        path "${id}.${method}.ori.tcs.tsv", emit: tcs_row

    script:
        """
        TCS_ORI=\$(python3 "${tcs_script}" "${ori_tree}" "${lineage_file}" 2>/dev/null | cut -f2 || echo "0.0")
        TCSR2_ORI=\$(python3 -m src.tcsr2 "${ori_tree}" "${lineage_file}" 2>/dev/null || echo "nan")
        printf '%s\\t%s\\t%s\\t%s\\n' "${id}" "${method}" "\${TCS_ORI}" "\${TCSR2_ORI}" > "${id}.${method}.ori.tcs.tsv"
        """
}

// ==============================================================================
// Impoverished MSA & Trees (keep_off variants only)
// ==============================================================================

process build_imp_msa_and_matrix {
    label 'minimal'
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/msa_imp" }, mode: 'copy', pattern: '*.imp.fa'

    input:
        tuple val(id), val(eval_val), val(variant), path(amp_msa), path(ori_fa)

    output:
        tuple val(id), val(eval_val), val(variant), path("${id}.imp.fa"), path("${id}.imp.poisson.phy"), emit: imp_data

    script:
        """
        set -euo pipefail
        python3 -m src.impoverished_tree msa "${amp_msa}" "${ori_fa}" "${id}.imp.fa"
        python3 -m src.msa_distance matrix "${id}.imp.fa" "${id}.imp.poisson.phy"
        """
}

process imp_infer_msa_ml {
    label 'tree'
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/msa_ml/tree_imp" }, mode: 'copy', pattern: '*.imp.nwk'

    input:
        tuple val(id), val(eval_val), val(variant), path(imp_fa), path(imp_phy)
        path mad_script

    output:
        tuple val(id), val(eval_val), val(variant), val('msa_ml'), path("${id}.imp.nwk"), emit: imp_trees

    script:
        def threads = task.cpus ?: 4
        """
        set -euo pipefail
        NSEQ=\$(grep -c '^>' "${imp_fa}" || true)
        if [[ "\${NSEQ}" -lt 4 ]]; then
            iqtree -s "${imp_fa}" -pre "${id}.imp" -T ${threads} -m JTT+I+G4 -keep-ident
        else
            iqtree -s "${imp_fa}" -pre "${id}.imp" -T ${threads} -m JTT+I+G4 -B 1000 -keep-ident
        fi
        cp "${id}.imp.treefile" _raw.nwk
        python3 "${mad_script}" _raw.nwk -n
        head -n 1 _raw.nwk.rooted > "${id}.imp.nwk"
        python3 -m src.msa_distance clean-tree "${id}.imp.nwk"
        """
}

process imp_infer_fastme_poisson {
    label 'short'
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/fastme_poisson/tree_imp" }, mode: 'copy', pattern: '*.imp.nwk'

    input:
        tuple val(id), val(eval_val), val(variant), path(imp_fa), path(imp_phy)
        path mad_script

    output:
        tuple val(id), val(eval_val), val(variant), val('fastme_poisson'), path("${id}.imp.nwk"), emit: imp_trees

    script:
        """
        set -euo pipefail
        fastme -m N -n -s -i "${imp_phy}" -o _raw.nwk
        python3 -m src.msa_distance clean-tree _raw.nwk
        python3 "${mad_script}" _raw.nwk -n
        head -n 1 _raw.nwk.rooted > "${id}.imp.nwk"
        python3 -m src.msa_distance clean-tree "${id}.imp.nwk"
        """
}

process imp_infer_msa_nj {
    label 'short'
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/msa_nj/tree_imp" }, mode: 'copy', pattern: '*.imp.nwk'

    input:
        tuple val(id), val(eval_val), val(variant), path(imp_fa), path(imp_phy)
        path mad_script

    output:
        tuple val(id), val(eval_val), val(variant), val('msa_nj'), path("${id}.imp.nwk"), emit: imp_trees

    script:
        """
        set -euo pipefail
        rapidnj "${imp_phy}" -i pd -x _raw.nwk
        python3 -m src.msa_distance clean-tree _raw.nwk
        python3 "${mad_script}" _raw.nwk -n
        head -n 1 _raw.nwk.rooted > "${id}.imp.nwk"
        python3 -m src.msa_distance clean-tree "${id}.imp.nwk"
        """
}

process imp_infer_gs_poisson {
    label 'short'
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/gs_poisson/tree_imp" }, mode: 'copy', pattern: '*.imp.nwk'

    input:
        tuple val(id), val(eval_val), val(variant), path(imp_fa), path(imp_phy)

    output:
        tuple val(id), val(eval_val), val(variant), val('gs_poisson'), path("${id}.imp.nwk"), emit: imp_trees

    script:
        def gs2_bin = params.gs2_bin ?: 'gs2'
        """
        set -euo pipefail
        "${gs2_bin}" -d -s -l "${imp_phy}" > "${id}.imp.nwk"
        python3 -m src.msa_distance clean-tree "${id}.imp.nwk"
        """
}

process compute_imp_tcs {
    label 'minimal'

    input:
        tuple val(id), val(eval_val), val(variant), val(method), path(imp_tree)
        path lineage_file
        path tcs_script

    output:
        path "${id}.${eval_val}.${variant}.${method}.imp.tcs.tsv", emit: tcs_row

    script:
        """
        TCS_IMP=\$(python3 "${tcs_script}" "${imp_tree}" "${lineage_file}" 2>/dev/null | cut -f2 || echo "0.0")
        TCSR2_IMP=\$(python3 -m src.tcsr2 "${imp_tree}" "${lineage_file}" 2>/dev/null || echo "nan")
        printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "${id}" "${eval_val}" "${variant}" "${method}" "\${TCS_IMP}" "\${TCSR2_IMP}" \
            > "${id}.${eval_val}.${variant}.${method}.imp.tcs.tsv"
        """
}

workflow {
    def eval_list     = (params.evalues ?: '1e-100,1e-10,1e-3,1e-1,1e-0').toString().split(',').collect { it.trim() }.findAll { it }
    def keep_off_vars = ['maxa_on_keep_off', 'maxa_off_keep_off']

    def mad_script   = file(params.mad_script)
    def tcs_script   = file(params.tcs_script)
    def lineage_file = file(params.lineage_file)

    channel
        .fromPath("${params.input_dir}/*.{fa,fasta}", checkIfExists: true)
        .map { f -> tuple(f.getSimpleName().replaceFirst(/\.(fa|fasta)$/, ''), f) }
        .set { ori_fa_ch }

    channel
        .fromPath("${params.output_dir}/msa_ori/*.msa.fa", checkIfExists: true)
        .map { f -> tuple(f.getSimpleName().replaceFirst(/\.msa$/, ''), f) }
        .set { ori_msa_ch }

    // 1. Ori trees
    ori_msa_poisson_matrix(ori_msa_ch)
    ori_infer_msa_ml(ori_msa_ch, mad_script)
    ori_infer_fastme_poisson(ori_msa_poisson_matrix.out.ori_msa_phy, mad_script)
    ori_infer_msa_nj(ori_msa_poisson_matrix.out.ori_msa_phy, mad_script)
    ori_infer_gs_poisson(ori_msa_poisson_matrix.out.ori_msa_phy)

    ori_psa_matrices(ori_fa_ch)
    ori_infer_psa_trees(ori_psa_matrices.out.psa_phys, mad_script)

    ori_infer_msa_ml.out.ori_trees
        .mix(
            ori_infer_fastme_poisson.out.ori_trees,
            ori_infer_msa_nj.out.ori_trees,
            ori_infer_gs_poisson.out.ori_trees,
            ori_infer_psa_trees.out.t1,
            ori_infer_psa_trees.out.t2,
            ori_infer_psa_trees.out.t3,
            ori_infer_psa_trees.out.t4,
            ori_infer_psa_trees.out.t5,
            ori_infer_psa_trees.out.t6
        )
        .set { all_ori_trees }

    compute_ori_tcs(all_ori_trees, lineage_file, tcs_script)
    compute_ori_tcs.out.tcs_row
        .map { f -> f.text.trim() }
        .collectFile(
            name: 'ori_tcs_summary.tsv',
            seed: "family_id\tmethod\ttcs_ori\ttcsr2_ori",
            newLine: true,
            sort: true,
            storeDir: "${params.output_dir}/report"
        )

    // 2. Imp trees (keep_off only)
    channel
        .fromList(eval_list)
        .combine(channel.fromList(keep_off_vars))
        .flatMap { ev, vr ->
            file("${params.output_dir}/e_${ev}/${vr}/msa/*.fa").collect { f ->
                def id = f.getSimpleName()
                tuple(id, ev, vr, f)
            }
        }
        .combine(ori_fa_ch, by: 0)
        .map { id, ev, vr, amp_msa, ori_fa -> tuple(id, ev, vr, amp_msa, ori_fa) }
        .set { imp_inputs }

    build_imp_msa_and_matrix(imp_inputs)
    imp_infer_msa_ml(build_imp_msa_and_matrix.out.imp_data, mad_script)
    imp_infer_fastme_poisson(build_imp_msa_and_matrix.out.imp_data, mad_script)
    imp_infer_msa_nj(build_imp_msa_and_matrix.out.imp_data, mad_script)
    imp_infer_gs_poisson(build_imp_msa_and_matrix.out.imp_data)

    imp_infer_msa_ml.out.imp_trees
        .mix(
            imp_infer_fastme_poisson.out.imp_trees,
            imp_infer_msa_nj.out.imp_trees,
            imp_infer_gs_poisson.out.imp_trees
        )
        .set { all_imp_trees }

    compute_imp_tcs(all_imp_trees, lineage_file, tcs_script)
    compute_imp_tcs.out.tcs_row
        .map { f -> f.text.trim() }
        .collectFile(
            name: 'imp_tcs_summary.tsv',
            seed: "family_id\tevalue\tvariant\tmethod\ttcs_imp\ttcsr2_imp",
            newLine: true,
            sort: true,
            storeDir: "${params.output_dir}/report"
        )
}
