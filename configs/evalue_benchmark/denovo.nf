#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
 * ==============================================================================
 * E-value Benchmark: de novo MSA (MaxAlign ON / OFF) -> amp, enr, imp & TCS/TCSr2
 * ==============================================================================
 */

process denovo_build_msa {
    label 'short'
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/msa" }, mode: 'copy',
        pattern: '*.denovo.fa', saveAs: { _fn -> "${id}.fa" }

    input:
        tuple val(id), val(eval_val), val(variant), path(ori_fa), path(hom_fa)
        path maxalign_pl

    output:
        tuple val(id), val(eval_val), val(variant), path("${id}.denovo.fa"), path("${id}.denovo.poisson.phy"), path(ori_fa), path(hom_fa), emit: denovo_data

    script:
        def threads      = task.cpus ?: 4
        def use_maxalign = variant.contains('maxa_on')
        """
        set -euo pipefail
        if [[ ! -s "${hom_fa}" ]]; then
            mafft --anysymbol --quiet --auto --thread ${threads} --threadit 0 "${ori_fa}" \
            | awk '/^>/{if(x) print x; print; x=""; next} {x=x\$0} END{print x}' \
            > _amp.fa
        else
            cat "${ori_fa}" "${hom_fa}" > combined.fa
            mafft --anysymbol --quiet --auto --thread ${threads} --threadit 0 combined.fa \
            | awk '/^>/{if(x) print x; print; x=""; next} {x=x\$0} END{print x}' \
            > _amp.fa
        fi

        if [[ "${use_maxalign}" == "true" ]]; then
            awk '/^>/{print substr(\$1,2)}' "${ori_fa}" > _keepids.txt
            awk -v kf="_keepids.txt" '
                BEGIN { while ((getline l < kf) > 0) keep[l] = 1 }
                /^>/ {
                    sid = substr(\$1, 2)
                    if (sid in keep) { print ">+" substr(\$0, 2) }
                    else             { print }
                    next
                }
                { print }
            ' _amp.fa > _preprocessed.fa

            perl "${maxalign_pl}" -p _preprocessed.fa \
            | awk '/^>/{if(x) print x; print; x=""; next} {x=x\$0} END{print x}' \
            > "${id}.denovo.fa"
        else
            cp _amp.fa "${id}.denovo.fa"
        fi

        python3 -m src.msa_distance matrix "${id}.denovo.fa" "${id}.denovo.poisson.phy"
        """
}

process denovo_infer_msa_ml {
    label 'tree'
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/msa_ml/tree_amp" }, mode: 'copy',
        pattern: '*.amp.rooted.nwk', saveAs: { _fn -> "${id}.amp.nwk" }
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/msa_ml/tree_enr" }, mode: 'copy',
        pattern: '*.enr.nwk'

    input:
        tuple val(id), val(eval_val), val(variant), path(msa_fa), path(phy_file), path(ori_fa), path(hom_fa)
        path mad_script

    output:
        tuple val(id), val(eval_val), val(variant), val('msa_ml'), path("${id}.amp.rooted.nwk"), path("${id}.enr.nwk"), emit: trees

    script:
        def threads = task.cpus ?: 4
        """
        set -euo pipefail
        NSEQ=\$(grep -c '^>' "${msa_fa}" || true)
        if [[ "\${NSEQ}" -lt 4 ]]; then
            iqtree -s "${msa_fa}" -pre "${id}.ml" -T ${threads} -m JTT+I+G4 -keep-ident
        else
            iqtree -s "${msa_fa}" -pre "${id}.ml" -T ${threads} -m JTT+I+G4 -B 1000 -keep-ident
        fi
        cp "${id}.ml.treefile" _raw.nwk
        python3 "${mad_script}" _raw.nwk -n
        head -n 1 _raw.nwk.rooted > "${id}.amp.rooted.nwk"

        if [[ -s "${hom_fa}" ]]; then
            awk '/^>/{print substr(\$1,2)}' "${hom_fa}" > tips.txt
            if command -v gotree &>/dev/null; then
                gotree prune -i "${id}.amp.rooted.nwk" -f tips.txt -o "${id}.enr.nwk"
            else
                cp "${id}.amp.rooted.nwk" "${id}.enr.nwk"
            fi
            rm -f tips.txt
        else
            cp "${id}.amp.rooted.nwk" "${id}.enr.nwk"
        fi
        python3 -m src.msa_distance clean-tree "${id}.enr.nwk"
        """
}

process denovo_infer_fastme_poisson {
    label 'short'
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/fastme_poisson/tree_amp" }, mode: 'copy',
        pattern: '*.amp.rooted.nwk', saveAs: { _fn -> "${id}.amp.nwk" }
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/fastme_poisson/tree_enr" }, mode: 'copy',
        pattern: '*.enr.nwk'

    input:
        tuple val(id), val(eval_val), val(variant), path(msa_fa), path(phy_file), path(ori_fa), path(hom_fa)
        path mad_script

    output:
        tuple val(id), val(eval_val), val(variant), val('fastme_poisson'), path("${id}.amp.rooted.nwk"), path("${id}.enr.nwk"), emit: trees

    script:
        """
        set -euo pipefail
        fastme -m N -n -s -i "${phy_file}" -o _raw.nwk
        python3 -m src.msa_distance clean-tree _raw.nwk
        python3 "${mad_script}" _raw.nwk -n
        head -n 1 _raw.nwk.rooted > "${id}.amp.rooted.nwk"

        if [[ -s "${hom_fa}" ]]; then
            awk '/^>/{print substr(\$1,2)}' "${hom_fa}" > tips.txt
            if command -v gotree &>/dev/null; then
                gotree prune -i "${id}.amp.rooted.nwk" -f tips.txt -o "${id}.enr.nwk"
            else
                cp "${id}.amp.rooted.nwk" "${id}.enr.nwk"
            fi
            rm -f tips.txt
        else
            cp "${id}.amp.rooted.nwk" "${id}.enr.nwk"
        fi
        python3 -m src.msa_distance clean-tree "${id}.enr.nwk"
        """
}

process denovo_infer_msa_nj {
    label 'short'
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/msa_nj/tree_amp" }, mode: 'copy',
        pattern: '*.amp.rooted.nwk', saveAs: { _fn -> "${id}.amp.nwk" }
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/msa_nj/tree_enr" }, mode: 'copy',
        pattern: '*.enr.nwk'

    input:
        tuple val(id), val(eval_val), val(variant), path(msa_fa), path(phy_file), path(ori_fa), path(hom_fa)
        path mad_script

    output:
        tuple val(id), val(eval_val), val(variant), val('msa_nj'), path("${id}.amp.rooted.nwk"), path("${id}.enr.nwk"), emit: trees

    script:
        """
        set -euo pipefail
        rapidnj "${phy_file}" -i pd -x _raw.nwk
        python3 -m src.msa_distance clean-tree _raw.nwk
        python3 "${mad_script}" _raw.nwk -n
        head -n 1 _raw.nwk.rooted > "${id}.amp.rooted.nwk"

        if [[ -s "${hom_fa}" ]]; then
            awk '/^>/{print substr(\$1,2)}' "${hom_fa}" > tips.txt
            if command -v gotree &>/dev/null; then
                gotree prune -i "${id}.amp.rooted.nwk" -f tips.txt -o "${id}.enr.nwk"
            else
                cp "${id}.amp.rooted.nwk" "${id}.enr.nwk"
            fi
            rm -f tips.txt
        else
            cp "${id}.amp.rooted.nwk" "${id}.enr.nwk"
        fi
        python3 -m src.msa_distance clean-tree "${id}.enr.nwk"
        """
}

process denovo_infer_gs_poisson {
    label 'short'
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/gs_poisson/tree_amp" }, mode: 'copy',
        pattern: '*.amp.nwk'
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/gs_poisson/tree_enr" }, mode: 'copy',
        pattern: '*.enr.nwk'

    input:
        tuple val(id), val(eval_val), val(variant), path(msa_fa), path(phy_file), path(ori_fa), path(hom_fa)

    output:
        tuple val(id), val(eval_val), val(variant), val('gs_poisson'), path("${id}.amp.nwk"), path("${id}.enr.nwk"), emit: trees

    script:
        def gs2_bin = params.gs2_bin ?: 'gs2'
        """
        set -euo pipefail
        "${gs2_bin}" -d -s -l "${phy_file}" > "${id}.amp.nwk"
        python3 -m src.msa_distance clean-tree "${id}.amp.nwk"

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
        """
}

process compute_denovo_tcs {
    label 'minimal'

    input:
        tuple val(id), val(eval_val), val(variant), val(method), path(amp_tree), path(enr_tree)
        path lineage_file
        path tcs_script

    output:
        path "${id}.${eval_val}.${variant}.${method}.denovo.tcs.tsv", emit: tcs_row

    script:
        """
        TCS_AMP=\$(python3 "${tcs_script}" "${amp_tree}" "${lineage_file}" 2>/dev/null | cut -f2 || echo "0.0")
        TCS_ENR=\$(python3 "${tcs_script}" "${enr_tree}" "${lineage_file}" 2>/dev/null | cut -f2 || echo "0.0")
        TCSR2_AMP=\$(python3 -m src.tcsr2 "${amp_tree}" "${lineage_file}" 2>/dev/null || echo "nan")
        TCSR2_ENR=\$(python3 -m src.tcsr2 "${enr_tree}" "${lineage_file}" 2>/dev/null || echo "nan")
        printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "${id}" "${eval_val}" "${variant}" "${method}" "\${TCS_AMP}" "\${TCS_ENR}" "\${TCSR2_AMP}" "\${TCSR2_ENR}" \
            > "${id}.${eval_val}.${variant}.${method}.denovo.tcs.tsv"
        """
}

process denovo_build_imp_msa_and_matrix {
    label 'minimal'
    publishDir { "${params.output_dir}/e_${eval_val}/${variant}/msa_imp" }, mode: 'copy', pattern: '*.imp.fa'

    input:
        tuple val(id), val(eval_val), val(variant), path(amp_msa), path(_phy), path(ori_fa), path(_hom_fa)

    output:
        tuple val(id), val(eval_val), val(variant), path("${id}.imp.fa"), path("${id}.imp.poisson.phy"), emit: imp_data

    script:
        """
        set -euo pipefail
        python3 -m src.impoverished_tree msa "${amp_msa}" "${ori_fa}" "${id}.imp.fa"
        python3 -m src.msa_distance matrix "${id}.imp.fa" "${id}.imp.poisson.phy"
        """
}

process denovo_imp_infer_msa_ml {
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

process denovo_imp_infer_fastme_poisson {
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

process denovo_imp_infer_msa_nj {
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

process denovo_imp_infer_gs_poisson {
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

process compute_denovo_imp_tcs {
    label 'minimal'

    input:
        tuple val(id), val(eval_val), val(variant), val(method), path(imp_tree)
        path lineage_file
        path tcs_script

    output:
        path "${id}.${eval_val}.${variant}.${method}.denovo.imp.tcs.tsv", emit: tcs_row

    script:
        """
        TCS_IMP=\$(python3 "${tcs_script}" "${imp_tree}" "${lineage_file}" 2>/dev/null | cut -f2 || echo "0.0")
        TCSR2_IMP=\$(python3 -m src.tcsr2 "${imp_tree}" "${lineage_file}" 2>/dev/null || echo "nan")
        printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "${id}" "${eval_val}" "${variant}" "${method}" "\${TCS_IMP}" "\${TCSR2_IMP}" \
            > "${id}.${eval_val}.${variant}.${method}.denovo.imp.tcs.tsv"
        """
}

workflow {
    def eval_list   = (params.evalues ?: '1e-100,1e-10,1e-3,1e-1,1e-0').toString().split(',').collect { it.trim() }.findAll { it }
    def denovo_vars = ['denovo_maxa_on', 'denovo_maxa_off']

    def mad_script      = file(params.mad_script)
    def tcs_script      = file(params.tcs_script)
    def maxalign_script = file(params.maxalign_script)
    def lineage_file    = file(params.lineage_file)

    channel
        .fromPath("${params.input_dir}/*.{fa,fasta}", checkIfExists: true)
        .map { f -> tuple(f.getSimpleName().replaceFirst(/\.(fa|fasta)$/, ''), f) }
        .set { ori_fa_ch }

    channel
        .fromList(eval_list)
        .flatMap { ev ->
            files("${params.output_dir}/homologs/e_${ev}/*.homologs.fa").collect { f ->
                def id = f.getSimpleName().replaceFirst(/\.homologs$/, '')
                tuple(id, ev, f)
            }
        }
        .combine(ori_fa_ch, by: 0)
        .combine(channel.fromList(denovo_vars))
        .map { id, ev, hom_fa, ori_fa, vr -> tuple(id, ev, vr, ori_fa, hom_fa) }
        .set { denovo_inputs }

    denovo_build_msa(denovo_inputs, maxalign_script)
    denovo_infer_msa_ml(denovo_build_msa.out.denovo_data, mad_script)
    denovo_infer_fastme_poisson(denovo_build_msa.out.denovo_data, mad_script)
    denovo_infer_msa_nj(denovo_build_msa.out.denovo_data, mad_script)
    denovo_infer_gs_poisson(denovo_build_msa.out.denovo_data)

    denovo_infer_msa_ml.out.trees
        .mix(
            denovo_infer_fastme_poisson.out.trees,
            denovo_infer_msa_nj.out.trees,
            denovo_infer_gs_poisson.out.trees
        )
        .set { all_denovo_trees }

    compute_denovo_tcs(all_denovo_trees, lineage_file, tcs_script)
    compute_denovo_tcs.out.tcs_row
        .map { f -> f.text.trim() }
        .collectFile(
            name: 'denovo_tcs_summary.tsv',
            seed: "family_id\tevalue\tvariant\tmethod\ttcs_amp\ttcs_enr\ttcsr2_amp\ttcsr2_enr",
            newLine: true,
            sort: true,
            storeDir: "${params.output_dir}/report"
        )

    denovo_build_imp_msa_and_matrix(denovo_build_msa.out.denovo_data)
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
        .set { all_denovo_imp_trees }

    compute_denovo_imp_tcs(all_denovo_imp_trees, lineage_file, tcs_script)
    compute_denovo_imp_tcs.out.tcs_row
        .map { f -> f.text.trim() }
        .collectFile(
            name: 'denovo_imp_tcs_summary.tsv',
            seed: "family_id\tevalue\tvariant\tmethod\ttcs_imp\ttcsr2_imp",
            newLine: true,
            sort: true,
            storeDir: "${params.output_dir}/report"
        )
}
