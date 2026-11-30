#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
 * ==============================================================================
 * E-value Benchmark: IQ-TREE 2 ModelFinder (-m MFP -B 1000 -keep-ident)
 * ==============================================================================
 * Target MSA variants (3):
 *   1. maxa_off_keep_on  (addfragments + keeplength + no MaxAlign)
 *   2. denovo_maxa_on    (de novo + MaxAlign)
 *   3. denovo_maxa_off   (de novo + no MaxAlign)
 * Computes ori, amp/enr, and imp (denovo only) trees + TCS/TCSr2 + best_model.
 */

process mfp_infer_ori {
    label 'tree'
    publishDir { "${params.output_dir}/mfp/ori/tree" }, mode: 'copy', pattern: '*.ori.nwk'

    input:
        tuple val(id), path(ori_msa)
        path mad_script
        path lineage_file
        path tcs_script

    output:
        tuple val(id), path("${id}.ori.nwk"), emit: ori_tree
        path "${id}.ori.mfp.tsv", emit: tcs_row

    script:
        def threads = task.cpus ?: 4
        """
        set -euo pipefail
        NSEQ=\$(grep -c '^>' "${ori_msa}" || true)
        if [[ "\${NSEQ}" -lt 4 ]]; then
            iqtree -s "${ori_msa}" -pre "${id}.ori" -T ${threads} -m MFP -keep-ident
        else
            iqtree -s "${ori_msa}" -pre "${id}.ori" -T ${threads} -m MFP -B 1000 -keep-ident
        fi
        BEST_MODEL=\$(grep -m1 "Best-fit model according to BIC:" "${id}.ori.iqtree" 2>/dev/null | awk -F': ' '{print \$2}' | tr -d '\r' || echo "Unknown")
        cp "${id}.ori.treefile" _raw.nwk
        python3 "${mad_script}" _raw.nwk -n
        head -n 1 _raw.nwk.rooted > "${id}.ori.nwk"
        python3 -m src.msa_distance clean-tree "${id}.ori.nwk"

        TCS_ORI=\$(python3 "${tcs_script}" "${id}.ori.nwk" "${lineage_file}" 2>/dev/null | cut -f2 || echo "0.0")
        TCSR2_ORI=\$(python3 -m src.tcsr2 "${id}.ori.nwk" "${lineage_file}" 2>/dev/null || echo "nan")
        printf '%s\\t%s\\t%s\\t%s\\t%s\\n' "${id}" "msa_ml_mfp" "\${TCS_ORI}" "\${TCSR2_ORI}" "\${BEST_MODEL}" > "${id}.ori.mfp.tsv"
        """
}

process mfp_infer_amp_enr {
    label 'tree'
    publishDir { "${params.output_dir}/mfp/e_${eval_val}/${variant}/tree_amp" }, mode: 'copy', pattern: '*.amp.nwk'
    publishDir { "${params.output_dir}/mfp/e_${eval_val}/${variant}/tree_enr" }, mode: 'copy', pattern: '*.enr.nwk'

    input:
        tuple val(id), val(eval_val), val(variant), path(msa_fa), path(hom_fa)
        path mad_script
        path lineage_file
        path tcs_script

    output:
        path "${id}.${eval_val}.${variant}.mfp.tsv", emit: tcs_row

    script:
        def threads = task.cpus ?: 4
        """
        set -euo pipefail
        NSEQ=\$(grep -c '^>' "${msa_fa}" || true)
        if [[ "\${NSEQ}" -lt 4 ]]; then
            iqtree -s "${msa_fa}" -pre "${id}.ml" -T ${threads} -m MFP -keep-ident
        else
            iqtree -s "${msa_fa}" -pre "${id}.ml" -T ${threads} -m MFP -B 1000 -keep-ident
        fi
        BEST_MODEL=\$(grep -m1 "Best-fit model according to BIC:" "${id}.ml.iqtree" 2>/dev/null | awk -F': ' '{print \$2}' | tr -d '\r' || echo "Unknown")
        cp "${id}.ml.treefile" _raw.nwk
        python3 "${mad_script}" _raw.nwk -n
        head -n 1 _raw.nwk.rooted > "${id}.amp.nwk"

        if [[ -s "${hom_fa}" ]]; then
            awk '/^>/{print substr(\$1,2)}' "${hom_fa}" > tips.txt
            if command -v gotree &>/dev/null; then
                gotree prune -i "${id}.amp.nwk" -f tips.txt -o "${id}.enr.nwk"
            else
                cp "${id}.amp.nwk" "${id}.enr.nwk"
            fi
            rm -f tips.txt
        else
            cp "${id}.amp.nwk" "${id}.enr.nwk"
        fi
        python3 -m src.msa_distance clean-tree "${id}.enr.nwk"

        TCS_AMP=\$(python3 "${tcs_script}" "${id}.amp.nwk" "${lineage_file}" 2>/dev/null | cut -f2 || echo "0.0")
        TCS_ENR=\$(python3 "${tcs_script}" "${id}.enr.nwk" "${lineage_file}" 2>/dev/null | cut -f2 || echo "0.0")
        TCSR2_AMP=\$(python3 -m src.tcsr2 "${id}.amp.nwk" "${lineage_file}" 2>/dev/null || echo "nan")
        TCSR2_ENR=\$(python3 -m src.tcsr2 "${id}.enr.nwk" "${lineage_file}" 2>/dev/null || echo "nan")
        printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' \
            "${id}" "${eval_val}" "${variant}" "msa_ml_mfp" "\${TCS_AMP}" "\${TCS_ENR}" "\${TCSR2_AMP}" "\${TCSR2_ENR}" "\${BEST_MODEL}" \
            > "${id}.${eval_val}.${variant}.mfp.tsv"
        """
}

process mfp_infer_imp {
    label 'tree'
    publishDir { "${params.output_dir}/mfp/e_${eval_val}/${variant}/tree_imp" }, mode: 'copy', pattern: '*.imp.nwk'

    input:
        tuple val(id), val(eval_val), val(variant), path(imp_fa)
        path mad_script
        path lineage_file
        path tcs_script

    output:
        path "${id}.${eval_val}.${variant}.imp.mfp.tsv", emit: tcs_row

    script:
        def threads = task.cpus ?: 4
        """
        set -euo pipefail
        NSEQ=\$(grep -c '^>' "${imp_fa}" || true)
        if [[ "\${NSEQ}" -lt 4 ]]; then
            iqtree -s "${imp_fa}" -pre "${id}.imp" -T ${threads} -m MFP -keep-ident
        else
            iqtree -s "${imp_fa}" -pre "${id}.imp" -T ${threads} -m MFP -B 1000 -keep-ident
        fi
        BEST_MODEL=\$(grep -m1 "Best-fit model according to BIC:" "${id}.imp.iqtree" 2>/dev/null | awk -F': ' '{print \$2}' | tr -d '\r' || echo "Unknown")
        cp "${id}.imp.treefile" _raw.nwk
        python3 "${mad_script}" _raw.nwk -n
        head -n 1 _raw.nwk.rooted > "${id}.imp.nwk"
        python3 -m src.msa_distance clean-tree "${id}.imp.nwk"

        TCS_IMP=\$(python3 "${tcs_script}" "${id}.imp.nwk" "${lineage_file}" 2>/dev/null | cut -f2 || echo "0.0")
        TCSR2_IMP=\$(python3 -m src.tcsr2 "${id}.imp.nwk" "${lineage_file}" 2>/dev/null || echo "nan")
        printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' \
            "${id}" "${eval_val}" "${variant}" "msa_ml_mfp" "\${TCS_IMP}" "\${TCSR2_IMP}" "\${BEST_MODEL}" \
            > "${id}.${eval_val}.${variant}.imp.mfp.tsv"
        """
}

workflow {
    def eval_list      = (params.evalues ?: '1e-100,1e-10,1e-3,1e-1,1e-0').toString().split(',').collect { it.trim() }.findAll { it }
    def target_vars    = ['maxa_off_keep_on', 'denovo_maxa_on', 'denovo_maxa_off']
    def denovo_vars    = ['denovo_maxa_on', 'denovo_maxa_off']

    def mad_script   = file(params.mad_script)
    def tcs_script   = file(params.tcs_script)
    def lineage_file = file(params.lineage_file)

    // 1. Ori
    channel
        .fromPath("${params.output_dir}/msa_ori/*.msa.fa", checkIfExists: true)
        .map { f -> tuple(f.getSimpleName().replaceFirst(/\.msa$/, ''), f) }
        .set { ori_msa_ch }

    mfp_infer_ori(ori_msa_ch, mad_script, lineage_file, tcs_script)
    mfp_infer_ori.out.tcs_row
        .map { f -> f.text.trim() }
        .collectFile(
            name: 'mfp_ori_tcs_summary.tsv',
            seed: "family_id\tmethod\ttcs_ori\ttcsr2_ori\tbest_model",
            newLine: true,
            sort: true,
            storeDir: "${params.output_dir}/report"
        )

    // 2. Amp / Enr for the 3 target variants
    channel
        .fromList(eval_list)
        .flatMap { ev ->
            files("${params.output_dir}/homologs/e_${ev}/*.homologs.fa").collect { f ->
                def id = f.getSimpleName().replaceFirst(/\.homologs$/, '')
                tuple(id, ev, f)
            }
        }
        .set { hom_ch }

    channel
        .fromList(eval_list)
        .combine(channel.fromList(target_vars))
        .flatMap { ev, vr ->
            files("${params.output_dir}/e_${ev}/${vr}/msa/*.fa").collect { f ->
                def id = f.getSimpleName()
                tuple(id, ev, vr, f)
            }
        }
        .combine(hom_ch, by: [0, 1])
        .map { id, ev, vr, msa_fa, hom_fa -> tuple(id, ev, vr, msa_fa, hom_fa) }
        .set { amp_inputs }

    mfp_infer_amp_enr(amp_inputs, mad_script, lineage_file, tcs_script)
    mfp_infer_amp_enr.out.tcs_row
        .map { f -> f.text.trim() }
        .collectFile(
            name: 'mfp_tcs_summary.tsv',
            seed: "family_id\tevalue\tvariant\tmethod\ttcs_amp\ttcs_enr\ttcsr2_amp\ttcsr2_enr\tbest_model",
            newLine: true,
            sort: true,
            storeDir: "${params.output_dir}/report"
        )

    // 3. Imp for denovo variants
    channel
        .fromList(eval_list)
        .combine(channel.fromList(denovo_vars))
        .flatMap { ev, vr ->
            files("${params.output_dir}/e_${ev}/${vr}/msa_imp/*.imp.fa").collect { f ->
                def id = f.getSimpleName().replaceFirst(/\.imp$/, '')
                tuple(id, ev, vr, f)
            }
        }
        .set { imp_inputs }

    mfp_infer_imp(imp_inputs, mad_script, lineage_file, tcs_script)
    mfp_infer_imp.out.tcs_row
        .map { f -> f.text.trim() }
        .collectFile(
            name: 'mfp_imp_tcs_summary.tsv',
            seed: "family_id\tevalue\tvariant\tmethod\ttcs_imp\ttcsr2_imp\tbest_model",
            newLine: true,
            sort: true,
            storeDir: "${params.output_dir}/report"
        )
}
