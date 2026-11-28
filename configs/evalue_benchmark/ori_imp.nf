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
        tuple val(id), path("${id}.nw.phy"), path("${id}.nw20.phy"), path("${id}.sss.phy"), path("${id}.nw10.phy"), path("${id}.sw10.phy"), path("${id}.sw20.phy"), emit: psa_phys

    script:
        def threads = task.cpus ?: 4
        """
        set -euo pipefail
        python3 -m src.pwa_pipeline matrix "${ori_fa}" "${id}.nw.phy" --method ver2 -t ${threads}
        python3 -m src.pwa_pipeline matrix "${ori_fa}" "${id}.nw20.phy" --method ver2 -t ${threads} --gap-open -20.0 --gap-extend -2.0
        python3 -m src.sss_distance matrix "${ori_fa}" "${id}.sss.phy" --model linear --threads ${threads} --sensitivity 7.5 --evalue 10.0
        python3 -m src.pwa_pipeline matrix "${ori_fa}" "${id}.nw10.phy" --method ver2 -t ${threads} --align-mode global --gap-open -10.0 --gap-extend -1.0
        python3 -m src.pwa_pipeline matrix "${ori_fa}" "${id}.sw10.phy" --method ver2 -t ${threads} --align-mode local --gap-open -10.0 --gap-extend -1.0
        python3 -m src.pwa_pipeline matrix "${ori_fa}" "${id}.sw20.phy" --method ver2 -t ${threads} --align-mode local --gap-open -20.0 --gap-extend -2.0
        """
}

process ori_infer_psa_trees {
    label 'short'

    input:
        tuple val(id), path(nw_phy), path(nw20_phy), path(sss_phy), path(nw10_phy), path(sw10_phy), path(sw20_phy)
        path mad_script

    output:
        tuple val(id), val('psa_nj_nw'), path("${id}.psa_nj_nw.ori.nwk"), emit: t1
        tuple val(id), val('psa_fastme_nw'), path("${id}.psa_fastme_nw.ori.nwk"), emit: t2
        tuple val(id), val('psa_nj_nw20'), path("${id}.psa_nj_nw20.ori.nwk"), emit: t3
        tuple val(id), val('psa_fastme_nw20'), path("${id}.psa_fastme_nw20.ori.nwk"), emit: t4
        tuple val(id), val('psa_nj_sss_linear'), path("${id}.psa_nj_sss_linear.ori.nwk"), emit: t5
        tuple val(id), val('psa_fastme_sss_linear'), path("${id}.psa_fastme_sss_linear.ori.nwk"), emit: t6
        tuple val(id), val('psa_nj_nw10'), path("${id}.psa_nj_nw10.ori.nwk"), emit: t7
        tuple val(id), val('psa_fastme_nw10'), path("${id}.psa_fastme_nw10.ori.nwk"), emit: t8
        tuple val(id), val('psa_nj_sw10'), path("${id}.psa_nj_sw10.ori.nwk"), emit: t9
        tuple val(id), val('psa_fastme_sw10'), path("${id}.psa_fastme_sw10.ori.nwk"), emit: t10
        tuple val(id), val('psa_nj_sw20'), path("${id}.psa_nj_sw20.ori.nwk"), emit: t11
        tuple val(id), val('psa_fastme_sw20'), path("${id}.psa_fastme_sw20.ori.nwk"), emit: t12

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
        run_rapid  "${nw10_phy}" "${id}.psa_nj_nw10.ori.nwk"
        run_fastme "${nw10_phy}" "${id}.psa_fastme_nw10.ori.nwk"
        run_rapid  "${sw10_phy}" "${id}.psa_nj_sw10.ori.nwk"
        run_fastme "${sw10_phy}" "${id}.psa_fastme_sw10.ori.nwk"
        run_rapid  "${sw20_phy}" "${id}.psa_nj_sw20.ori.nwk"
        run_fastme "${sw20_phy}" "${id}.psa_fastme_sw20.ori.nwk"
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

// ==============================================================================
// Extra PSA Experiments: nw10 (global -10/-1), sw10 (local -10/-1), sw20 (local -20/-2)
// ==============================================================================

process extra_psa_matrices {
    label 'short'

    input:
        tuple val(id), val(eval_val), path(ori_fa), path(hom_fa)

    output:
        tuple val(id), val(eval_val), path("${id}.nw10.phy"), path("${id}.sw10.phy"), path("${id}.sw20.phy"), path(hom_fa), emit: phys

    script:
        def threads = task.cpus ?: 4
        """
        set -euo pipefail
        if [[ -s "${hom_fa}" ]]; then
            python3 -m src.pwa_pipeline merge "${ori_fa}" "${hom_fa}" _amp.fa
        else
            cp "${ori_fa}" _amp.fa
        fi
        python3 -m src.pwa_pipeline matrix _amp.fa "${id}.nw10.phy" --method ver2 -t ${threads} --align-mode global --gap-open -10.0 --gap-extend -1.0
        python3 -m src.pwa_pipeline matrix _amp.fa "${id}.sw10.phy" --method ver2 -t ${threads} --align-mode local  --gap-open -10.0 --gap-extend -1.0
        python3 -m src.pwa_pipeline matrix _amp.fa "${id}.sw20.phy" --method ver2 -t ${threads} --align-mode local  --gap-open -20.0 --gap-extend -2.0
        """
}

process extra_psa_infer_trees {
    label 'short'

    input:
        tuple val(id), val(eval_val), path(nw10_phy), path(sw10_phy), path(sw20_phy), path(hom_fa)
        path mad_script

    output:
        tuple val(id), val(eval_val), val('psa_nw10'), val('psa_nj_nw10'),     path("${id}.psa_nj_nw10.amp.nwk"),     path("${id}.psa_nj_nw10.enr.nwk"),     emit: t1
        tuple val(id), val(eval_val), val('psa_nw10'), val('psa_fastme_nw10'), path("${id}.psa_fastme_nw10.amp.nwk"), path("${id}.psa_fastme_nw10.enr.nwk"), emit: t2
        tuple val(id), val(eval_val), val('psa_sw10'), val('psa_nj_sw10'),     path("${id}.psa_nj_sw10.amp.nwk"),     path("${id}.psa_nj_sw10.enr.nwk"),     emit: t3
        tuple val(id), val(eval_val), val('psa_sw10'), val('psa_fastme_sw10'), path("${id}.psa_fastme_sw10.amp.nwk"), path("${id}.psa_fastme_sw10.enr.nwk"), emit: t4
        tuple val(id), val(eval_val), val('psa_sw20'), val('psa_nj_sw20'),     path("${id}.psa_nj_sw20.amp.nwk"),     path("${id}.psa_nj_sw20.enr.nwk"),     emit: t5
        tuple val(id), val(eval_val), val('psa_sw20'), val('psa_fastme_sw20'), path("${id}.psa_fastme_sw20.amp.nwk"), path("${id}.psa_fastme_sw20.enr.nwk"), emit: t6

    script:
        """
        set -euo pipefail
        if [[ -s "${hom_fa}" ]]; then
            awk '/^>/{print substr(\$1,2)}' "${hom_fa}" > tips.txt
        else
            : > tips.txt
        fi

        infer_pair() {
            local phy="\$1"; local tool="\$2"; local amp_out="\$3"; local enr_out="\$4"
            if [[ "\$tool" == "rapid" ]]; then
                rapidnj "\$phy" -i pd -x _raw.nwk
            else
                fastme -m N -n -s -i "\$phy" -o _raw.nwk
                rm -f "\${phy}_fastme_stat.txt"
            fi
            python3 -m src.msa_distance clean-tree _raw.nwk
            python3 "${mad_script}" _raw.nwk -n
            head -n 1 _raw.nwk.rooted > "\$amp_out"
            if [[ -s tips.txt ]] && command -v gotree &>/dev/null; then
                gotree prune -i "\$amp_out" -f tips.txt -o "\$enr_out"
            else
                cp "\$amp_out" "\$enr_out"
            fi
            python3 -m src.msa_distance clean-tree "\$enr_out"
            rm -f _raw.nwk _raw.nwk.rooted
        }

        infer_pair "${nw10_phy}" rapid  "${id}.psa_nj_nw10.amp.nwk"     "${id}.psa_nj_nw10.enr.nwk"
        infer_pair "${nw10_phy}" fastme "${id}.psa_fastme_nw10.amp.nwk" "${id}.psa_fastme_nw10.enr.nwk"
        infer_pair "${sw10_phy}" rapid  "${id}.psa_nj_sw10.amp.nwk"     "${id}.psa_nj_sw10.enr.nwk"
        infer_pair "${sw10_phy}" fastme "${id}.psa_fastme_sw10.amp.nwk" "${id}.psa_fastme_sw10.enr.nwk"
        infer_pair "${sw20_phy}" rapid  "${id}.psa_nj_sw20.amp.nwk"     "${id}.psa_nj_sw20.enr.nwk"
        infer_pair "${sw20_phy}" fastme "${id}.psa_fastme_sw20.amp.nwk" "${id}.psa_fastme_sw20.enr.nwk"
        rm -f tips.txt
        """
}

process compute_extra_psa_tcs {
    label 'minimal'

    input:
        tuple val(id), val(eval_val), val(variant), val(method), path(amp_tree), path(enr_tree)
        path lineage_file
        path tcs_script

    output:
        path "${id}.${eval_val}.${variant}.${method}.extra.tcs.tsv", emit: tcs_row

    script:
        """
        TCS_AMP=\$(python3 "${tcs_script}" "${amp_tree}" "${lineage_file}" 2>/dev/null | cut -f2 || echo "0.0")
        TCS_ENR=\$(python3 "${tcs_script}" "${enr_tree}" "${lineage_file}" 2>/dev/null | cut -f2 || echo "0.0")
        TCSR2_AMP=\$(python3 -m src.tcsr2 "${amp_tree}" "${lineage_file}" 2>/dev/null || echo "nan")
        TCSR2_ENR=\$(python3 -m src.tcsr2 "${enr_tree}" "${lineage_file}" 2>/dev/null || echo "nan")
        printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "${id}" "${eval_val}" "${variant}" "${method}" "\${TCS_AMP}" "\${TCS_ENR}" "\${TCSR2_AMP}" "\${TCSR2_ENR}" \
            > "${id}.${eval_val}.${variant}.${method}.extra.tcs.tsv"
        """
}

// ==============================================================================
// Section 4: de novo MSA (MaxAlign ON / OFF) -> amp, enr, imp & TCS/TCSr2
// ==============================================================================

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

workflow {
    def eval_list     = (params.evalues ?: '1e-100,1e-10,1e-3,1e-1,1e-0').toString().split(',').collect { it.trim() }.findAll { it }
    def keep_off_vars = ['maxa_on_keep_off', 'maxa_off_keep_off']

    def mad_script      = file(params.mad_script)
    def tcs_script      = file(params.tcs_script)
    def maxalign_script = file(params.maxalign_script)
    def lineage_file    = file(params.lineage_file)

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
            ori_infer_psa_trees.out.t6,
            ori_infer_psa_trees.out.t7,
            ori_infer_psa_trees.out.t8,
            ori_infer_psa_trees.out.t9,
            ori_infer_psa_trees.out.t10,
            ori_infer_psa_trees.out.t11,
            ori_infer_psa_trees.out.t12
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

    // 2. Imp trees (keep_off + denovo)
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
        .set { keep_off_imp_inputs }

    // 4. de novo MSA (MaxAlign ON / OFF) across all 5 E-values
    def denovo_vars = ['denovo_maxa_on', 'denovo_maxa_off']

    channel
        .fromList(eval_list)
        .flatMap { ev ->
            file("${params.output_dir}/homologs/e_${ev}/*.homologs.fa").collect { f ->
                def id = f.getSimpleName().replaceFirst(/\.homologs$/, '')
                tuple(id, ev, f)
            }
        }
        .combine(ori_fa_ch, by: 0)
        .map { id, ev, hom_fa, ori_fa -> tuple(id, ev, ori_fa, hom_fa) }
        .set { extra_psa_inputs }

    extra_psa_inputs
        .combine(channel.fromList(denovo_vars))
        .map { id, ev, ori_fa, hom_fa, vr -> tuple(id, ev, vr, ori_fa, hom_fa) }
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

    denovo_build_msa.out.denovo_data
        .map { id, ev, vr, denovo_fa, _phy, ori_fa, _hom_fa -> tuple(id, ev, vr, denovo_fa, ori_fa) }
        .mix(keep_off_imp_inputs)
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

    // 3. Extra PSA (nw10, sw10, sw20) across all 5 E-values
    extra_psa_matrices(extra_psa_inputs)
    extra_psa_infer_trees(extra_psa_matrices.out.phys, mad_script)

    extra_psa_infer_trees.out.t1
        .mix(
            extra_psa_infer_trees.out.t2,
            extra_psa_infer_trees.out.t3,
            extra_psa_infer_trees.out.t4,
            extra_psa_infer_trees.out.t5,
            extra_psa_infer_trees.out.t6
        )
        .set { all_extra_psa_trees }

    compute_extra_psa_tcs(all_extra_psa_trees, lineage_file, tcs_script)
    compute_extra_psa_tcs.out.tcs_row
        .map { f -> f.text.trim() }
        .collectFile(
            name: 'extra_psa_tcs_summary.tsv',
            seed: "family_id\tevalue\tvariant\tmethod\ttcs_amp\ttcs_enr\ttcsr2_amp\ttcsr2_enr",
            newLine: true,
            sort: true,
            storeDir: "${params.output_dir}/report"
        )
}
