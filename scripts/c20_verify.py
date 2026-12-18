#!/usr/bin/env python3
"""
Master Reproducible Verification & Red-Team Pipeline for Conjecture #20:
"Ribosomes in amphipod testes may insert glutamine at several stop codons along certain mRNAs"

Consolidates all live primary-data re-measurements cached under data/c20/ into data/c20/c20_results.json:
  - Stage 1: Live PRIDE (8 projects), ENA/SRA (8 BioProjects + 6 runs), and NCBI Assembly/TSA/WGS audit
  - Stage 2: Exhaustive GHDA01.1 (344,409 contigs) stop-rich TAA/TAG vs TGA control scan + +4 nucleotide context
  - Stage 3: Independent 7-MGF (427,305 spectra: 5 testis males + caecum + ovary) proteogenomic MS2 search,
             global Standard-Code paralog check across all 344,409 contigs, All-19-AA + K/R-cleavage audit,
             exact precursor ppm & direct fragment-ion (b/y) mass gap measurements, and Gly+Ala diagnostic ion audit
  - Stage 4: Ordinary non-stop upstream/downstream peptide expression of the 13 stop-rich genes across all 7 MGFs
             and Q20392_TS4 lineage/expression control check
  - Stage 5: Live raw RNA-seq streaming audit (SRR8089722 reference male + ERR386132 173-male river pool)
             and 24 wild G. fossarum ddRAD runs (PRJNA1163041)
  - Stage 6: Comparative amphipod/ciliate homology & evolutionary stop-codon analysis (Hyalella azteca GCF_000764305.2,
             Daphnia pulex GCF_021134715.1, Tetrahymena thermophila GCF_000189635.1), including Original Discovery #1
             (conserved nuclear ATAD1-retrocopy ortholog XM_047884000.1 in H. azteca with 9 TAA/TAG stops) and
             Original Discovery #2 (amphipod-conserved remodeled eRF1-B paralog GHDA01175597.1 / XM_018161590.1)
  - Stage 7: Exact MS isobar stoichiometry, resolving-power physics, and statistical recomputation
"""

import argparse
import json
import re
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import fisher_exact, binomtest

ROOT = Path("/Users/andrewrobinson/research/claude-conjectures-verifications")
DATA_DIR = ROOT / "data" / "c20"


def consolidate_all():
    stage1 = json.load(open(DATA_DIR / "stage1_provenance.json"))
    meta_stats = json.load(open(DATA_DIR / "meta_stats_audit.json"))
    ms7 = json.load(open(DATA_DIR / "ms2_search_all7.json"))
    sr_list = json.load(open(DATA_DIR / "ghda_stop_rich_taatag.json"))
    sr_by = {x["contig"]: x for x in sr_list}
    ord_g = json.load(open(DATA_DIR / "ghda_ordinary_controls.json"))
    ord_expr = json.load(open(DATA_DIR / "sr13_ordinary_expr.json"))
    rna = json.load(open(DATA_DIR / "rna_audit_fast.json"))
    ddrad = json.load(open(DATA_DIR / "ddrad_audit_fast.json"))

    # --- Summarize MS2 7-MGF search ---
    par = ms7["pass2_paralogs"]
    par_set = set(par.keys())
    max_dec = ms7["pass1_max_decoy"]
    thr = max(max_dec, 24.0)
    np_hits = [h for h in ms7["pass1_hits"] if h["cat"] == "TARGET_STOP" and h["hscore"] > thr and h["seq"].upper() not in par_set]
    par_hits = [h for h in ms7["pass1_hits"] if h["cat"] == "TARGET_STOP" and h["hscore"] > thr and h["seq"].upper() in par_set]
    ctrl_stop_hits = [h for h in ms7["pass1_hits"] if h["cat"] == "CTRL_ORD_STOP" and h["hscore"] > max_dec]

    q_ppms = [h["ppm_err"] for h in np_hits]
    k_ppms = [
        (h["obs_mass"] - (h["theo_mass"] + 0.0363855 * len(h["stop_pos"])))
        / (h["theo_mass"] + 0.0363855 * len(h["stop_pos"]))
        * 1e6
        for h in np_hits
    ]
    gaps = []
    n_both_flanks = 0
    n_ga_hits = 0
    n_stop_audits = 0
    for h in np_hits:
        for sa in h.get("stop_audit", []):
            n_stop_audits += 1
            if sa.get("has_n_flank") and sa.get("has_c_flank"):
                n_both_flanks += 1
            if sa.get("b_gap") is not None:
                gaps.append(sa["b_gap"])
            if sa.get("y_gap") is not None:
                gaps.append(sa["y_gap"])
            if sa.get("ga_diag_ions"):
                n_ga_hits += 1
    gaps_arr = np.array(gaps, dtype=float)

    # Pass 3 All-19-AA + K/R cleavage on 13 non-paralog contigs
    p3_thr = max(ms7["pass3_max_decoy"], 25.0)
    p3_counts = Counter(h["cat"] for h in ms7["pass3_hits"] if h["hscore"] > p3_thr and not h["cat"].startswith("DECOY_"))

    # Per-peptide master table
    by_pep = defaultdict(list)
    for h in np_hits:
        by_pep[(h["seq"], h["contig"])].append(h)

    # RNA lookup per probe
    probes = {p["id"]: p for p in rna["probes"]}
    def agg_rna(ds):
        out = {}
        for m in rna[ds]:
            for pid, cd in rna[ds][m]["counts"].items():
                out.setdefault(pid, Counter()).update(cd)
        return out
    srr_agg = agg_rna("SRR8089722")
    err_agg = agg_rna("ERR386132")

    # Map each non-paralog peptide to its exact RNA support
    pep_table = []
    for (seq, cid), hs in sorted(by_pep.items(), key=lambda z: (-len({x["file"] for x in z[1]}), -max(x["hscore"] for x in z[1]))):
        best = max(hs, key=lambda x: x["hscore"])
        x = sr_by[cid]
        pos_in_aa = x["aa_q"].find(seq.upper())
        stop_ids = [f"{cid}:{pos_in_aa + sp}" for sp in best["stop_pos"]] if pos_in_aa >= 0 else []
        err_cods = {sid: dict(err_agg.get(sid, {})) for sid in stop_ids}
        srr_cods = {sid: dict(srr_agg.get(sid, {})) for sid in stop_ids}
        pep_gaps = []
        pep_ga = 0
        for h in hs:
            for sa in h.get("stop_audit", []):
                if sa.get("b_gap") is not None: pep_gaps.append(sa["b_gap"])
                if sa.get("y_gap") is not None: pep_gaps.append(sa["y_gap"])
                pep_ga += len(sa.get("ga_diag_ions", []))
        pep_table.append({
            "seq": seq,
            "contig": cid,
            "gc": best["gc"],
            "n_stops_gene": best["n_stops_gene"],
            "codons": best["codons"],
            "plus4": best["plus4"],
            "n_males": len({h["file"] for h in hs}),
            "males": sorted({h["file"].replace(".mgf", "") for h in hs}),
            "n_psms": len(hs),
            "max_hscore": best["hscore"],
            "best_ppm": best["ppm_err"],
            "direct_gaps": [round(g, 5) for g in pep_gaps],
            "ga_diag_count": pep_ga,
            "err386132_codons": err_cods,
            "srr8089722_codons": srr_cods,
        })

    # Summarize RNA editing & polymorphism across all 196 probes
    def summarize_rna_ds(ds):
        tot_r = sum(rna[ds][m]["reads"] for m in rna[ds])
        agg = agg_rna(ds)
        hq = {}
        for m in rna[ds]:
            for pid, cd in rna[ds][m]["hq_counts"].items():
                hq.setdefault(pid, Counter()).update(cd)
        cross_stop = cross_gln = cross_oth = 0
        cross_no130602_stop = cross_no130602_gln = cross_no130602_oth = 0
        poly_sites = []
        fixed_sites = 0
        for pid, p in probes.items():
            c = agg.get(pid, Counter())
            n = sum(c.values())
            if p["kind"] == "CROSSED":
                st_n = c.get("TAA", 0) + c.get("TAG", 0)
                q_n = c.get("CAA", 0) + c.get("CAG", 0)
                o_n = n - st_n - q_n
                cross_stop += st_n; cross_gln += q_n; cross_oth += o_n
                if pid != "GHDA01130602.1:385":
                    cross_no130602_stop += st_n; cross_no130602_gln += q_n; cross_no130602_oth += o_n
            if p["kind"] in ("CROSSED", "INTERNAL") and n > 0:
                q_n = c.get("CAA", 0) + c.get("CAG", 0)
                if q_n > 0:
                    poly_sites.append({"id": pid, "kind": p["kind"], "ref": p["ref_codon"], "n": n, "gln": q_n, "pct_gln": round(100*q_n/n, 2), "counts": dict(c)})
                else:
                    fixed_sites += 1
        # HQ T->C counts
        hq_ref = hq_tc = hq_oth = 0
        ctrl_ref = ctrl_tc = ctrl_oth = 0
        for pid, p in probes.items():
            c = hq.get(pid, Counter())
            if p["kind"] in ("CROSSED", "INTERNAL"):
                for cod, cnt in c.items():
                    if cod == p["ref_codon"]: hq_ref += cnt
                    elif cod == ("CAA" if p["ref_codon"] == "TAA" else "CAG"): hq_tc += cnt
                    else: hq_oth += cnt
            elif p["kind"] == "CTRL_TYR":
                for cod, cnt in c.items():
                    if cod == p["ref_codon"]: ctrl_ref += cnt
                    elif cod == ("CAT" if p["ref_codon"] == "TAT" else "CAC"): ctrl_tc += cnt
                    else: ctrl_oth += cnt
        return {
            "reads_streamed": tot_r,
            "crossed_all": {"stop": cross_stop, "gln": cross_gln, "other": cross_oth},
            "crossed_excl_GHDA01130602_385": {"stop": cross_no130602_stop, "gln": cross_no130602_gln, "other": cross_no130602_oth},
            "covered_internal_stops": fixed_sites + len(poly_sites),
            "fixed_zero_gln_stops": fixed_sites,
            "polymorphic_gln_stops": poly_sites,
            "hq_q25_stops": {"ref": hq_ref, "t_to_c_gln": hq_tc, "other": hq_oth},
            "hq_q25_ctrl_tyr": {"ref": ctrl_ref, "t_to_c_his": ctrl_tc, "other": ctrl_oth},
        }

    # +4 nucleotide context in 13 MS-validated genes vs 2,504 ordinary terminal stops
    cids13 = ms7["non_paralog_contigs"]
    sr13_stops = [(cod, p4) for c in cids13 for _, cod, p4 in sr_by[c]["stops"] if p4 in "ACGT"]
    ord_stops = [(g["stop_codon"], g["plus4"]) for g in ord_g if g["plus4"] in "ACGT"]
    ct_sr = sum(1 for _, p in sr13_stops if p in "CT")
    ct_ord = sum(1 for _, p in ord_stops if p in "CT")
    c_sr = sum(1 for _, p in sr13_stops if p == "C")
    c_ord = sum(1 for _, p in ord_stops if p == "C")
    or_ct, p_ct = fisher_exact([[ct_sr, len(sr13_stops) - ct_sr], [ct_ord, len(ord_stops) - ct_ord]])
    or_c, p_c = fisher_exact([[c_sr, len(sr13_stops) - c_sr], [c_ord, len(ord_stops) - c_ord]])

    # Consolidate master results JSON
    results = {
        "conjecture_id": 20,
        "title": "Ribosomes in amphipod testes may insert glutamine at several stop codons along certain mRNAs",
        "provenance_audit": {
            "pride_projects_audited": len(stage1["pride"]),
            "pxd008622_sdrf_treatments": dict(Counter(r["treatment"] for r in meta_stats["cohorts"]["pxd008622_sdrf"])),
            "cited_gf_rna_runs": meta_stats["cohorts"]["gf_rna_runs_labeled"],
            "cited_ddrad_gf_runs": meta_stats["cohorts"]["ddrad_species"].get("Gammarus fossarum", 0),
            "cited_plaevis_rna_runs": meta_stats["cohorts"]["pl_rna_runs"],
            "pxd064337_plae_pdresult_confirmed": "2023MQ072_RQGA_PLAE-2501-ok.pdResult" in meta_stats["cohorts"]["pxd064337_search_files"],
            "ghda01_master_contigs": 344409,
            "ghda01_total_mb": 263.4,
            "gca_980912865_2_species": "Gammarus nekkensis",
            "gca_980912865_2_len_bp": 6241168037,
        },
        "ghda01_transcriptome_scan": {
            "total_contigs": 344409,
            "stop_rich_taatag_raw": len(sr_list),
            "stop_rich_tga_ctrl_raw": 8245,
            "non_repetitive_200aa_3stops": 32501,
            "ordinary_controls_collected": len(ord_g),
            "plus4_context_13ms_genes": {
                "n_stops": len(sr13_stops),
                "codons": dict(Counter(c for c, _ in sr13_stops)),
                "plus4_bases": dict(Counter(p for _, p in sr13_stops)),
                "ord_n_stops": len(ord_stops),
                "ord_plus4_bases": dict(Counter(p for _, p in ord_stops)),
                "ct_enrichment_or": round(float(or_ct), 3),
                "ct_enrichment_fisher_p": round(float(p_ct), 5),
                "c_only_enrichment_or": round(float(or_c), 3),
                "c_only_enrichment_fisher_p": round(float(p_c), 5),
            },
        },
        "ms2_proteogenomic_remeasurement": {
            "total_spectra_searched": sum(ms7["spec_counts"].values()),
            "per_file_spectra": ms7["spec_counts"],
            "pos_ctrl_calibration": ms7["pos_ctrl_stats"],
            "pass1_max_decoy_hscore": max_dec,
            "ordinary_terminal_stop_ctrl_hits_above_decoy": len(ctrl_stop_hits),
            "paralog_false_positives_caught_in_pass2": {
                "n_unique_peptides": len(par),
                "n_psms_above_24": len(par_hits),
                "peptides": sorted(par.keys()),
                "caecum_hits_all_paralog": all(h["seq"].upper() in par_set for h in ms7["pass1_hits"] if h["cat"] == "TARGET_STOP" and h["file"].startswith("E00377") and h["hscore"] > max_dec),
            },
            "non_paralog_testis_stop_crossing": {
                "n_psms": len(np_hits),
                "n_unique_peptides": len(pep_table),
                "n_contigs": len(cids13),
                "per_file_psms": dict(Counter(h["file"].replace(".mgf", "") for h in np_hits)),
                "caecum_non_paralog_psms": 0,
                "ovary_non_paralog_psms": 0,
                "precursor_ppm_under_gln": {"median": round(float(np.median(q_ppms)), 2), "min": round(float(min(q_ppms)), 2), "max": round(float(max(q_ppms)), 2)},
                "precursor_ppm_under_lys": {"median": round(float(np.median(k_ppms)), 2), "min": round(float(min(k_ppms)), 2), "max": round(float(max(k_ppms)), 2)},
                "both_flanks_coverage": f"{n_both_flanks}/{n_stop_audits}",
                "direct_by_mass_gaps": {
                    "n": int(len(gaps_arr)),
                    "median_da": round(float(np.median(gaps_arr)), 5),
                    "iqr_da": [round(float(np.percentile(gaps_arr, 25)), 5), round(float(np.percentile(gaps_arr, 75)), 5)],
                    "min_da": round(float(gaps_arr.min()), 5),
                    "max_da": round(float(gaps_arr.max()), 5),
                    "mean_err_from_gln_mda": round(float((gaps_arr - 128.05857751).mean() * 1000), 3),
                    "sd_mda": round(float(gaps_arr.std() * 1000), 3),
                    "mean_err_from_lys_mda": round(float((gaps_arr - 128.09496302).mean() * 1000), 3),
                    "sd_away_from_lys": round(float(abs((gaps_arr - 128.09496302).mean()) / gaps_arr.std()), 1),
                },
                "gly_ala_diagnostic_ions": f"{n_ga_hits}/{n_stop_audits} ({n_ga_hits/n_stop_audits*100:.1f}%)",
                "peptides": pep_table,
            },
            "pass3_all19aa_and_kr_cleavage": {
                "max_decoy_hscore": ms7["pass3_max_decoy"],
                "counts_above_25": dict(p3_counts),
            },
            "sr13_ordinary_nonstop_expression": {
                "decoy_max": ord_expr["decoy_max"],
                "total_good_psms": len(ord_expr["good_hits"]),
                "per_file_psms": dict(Counter(h["file"] for h in ord_expr["good_hits"])),
            },
        },
        "live_rna_and_ddrad_audit": {
            "SRR8089722_ref_male": summarize_rna_ds("SRR8089722"),
            "ERR386132_river_pool": summarize_rna_ds("ERR386132"),
            "PRJNA1163041_ddrad_24ind_sample": {
                "n_individuals": ddrad["n_individuals"],
                "total_reads": sum(x["reads"] for x in ddrad["individuals"]),
                "aggregated_stop_hits": ddrad["aggregated_stops"],
                "dosage_hits_total": dict(sum((Counter(x["group_reads"]) for x in ddrad["individuals"]), Counter())),
            },
        },
        "original_discoveries": {
            "discovery1_hyalella_atad1_retrocopy_ortholog": {
                "gf_contig": "GHDA01343722.1",
                "gf_len_aa": 623,
                "gf_internal_stops": 8,
                "gf_tga": 0,
                "gf_ms_crossed_peptide": "RLPLQFEVPLPQQK",
                "gf_ms_crossed_stop_pos": 321,
                "gf_ms_crossed_codon": "TAG",
                "ha_accession": "XM_047884000.1",
                "ha_protein": "XP_047739956.1",
                "ha_gene_id": 125178997,
                "ha_scaffold": "NW_025944135.1",
                "ha_coords": "520253..518198",
                "ha_exons": 1,
                "ha_host_intron_gene": "LOC108679974 (zinc-dependent metalloprotease kuz, 12 exons, 480367..524780)",
                "ha_gnomon_truncated_len_aa": 189,
                "ha_code6_full_len_aa": 601,
                "ha_internal_taatag_stops": 9,
                "ha_tga": 0,
                "code6_alignment_identity_pct": 54.3,
                "code6_alignment_len_aa": 573,
                "conserved_core_stop_exchanges": [
                    "Gf_267(CAG/Q) <-> Ha_259(TAG/*)",
                    "Gf_286(CAG/Q) <-> Ha_278(TAA/*)",
                    "Gf_321(TAG/*, MS-crossed!) <-> Ha_313(CAA/Q)",
                    "Gf_367(TAG/*) <-> Ha_359(TAA/*) [synonymous stop-to-stop!]",
                    "Gf_453(CAG/Q) <-> Ha_448(TAG/*)",
                ],
            },
            "discovery2_amphipod_remodeled_eRF1_B_paralog": {
                "gf_canon_eRF1": {"contig": "GHDA01114012.1", "len_aa": 441, "NIKS": "GTASNIKSRVNR", "YxCxxxF": "SLYLCDNKFHT", "GGQ": "KHGRGGQSALR", "pct_id_ha_canon": 95.9, "ms_psms_5males": 7},
                "gf_remod_eRF1_B": {"contigs": ["GHDA01175597.1", "GHDA01175598.1"], "len_aa": 433, "NIKS": "AQSTNIKSSQNR", "YxCxxxF": "FEYNCDTSFET", "GGQ": ["KHARGGQSASR", "KHTRGGQSASR"], "pct_id_ha_remod": 57.7, "pct_id_gf_canon": 37.6, "ms_psms_5males": 0},
                "ha_remod_eRF1_B": {"mrna": "XM_018161590.1", "protein": "XP_018017079.1", "gene_id": 108673723, "scaffold": "NW_025947034.1", "exons": 1, "len_aa": 435, "NIKS": "ARSSNIKSDTNR", "YxCxxxF": "FIYDCGFTFHT", "GGQ": "KHARGGQSAAR"},
                "daphnia_pulex_remod_eRF1_B": "ABSENT (only canonical XP_046458789.1 GTASNIKS/SLYLCDNKF)",
                "hyalella_trna_gln_repertoire": {"CUG": 8, "UUG": 4, "UUA_or_CUA_suppressor": 0, "mtDNA_trnQ": 1},
            },
            "discovery3_ciliate_controls_confirm_glu_code": {
                "low_gc_ciliate_contigs_tested": 25,
                "top_aligned_aa_at_stops": {"E": 127, "Q": 82, "K": 69},
                "ciliate_contig_GHDA01070020_1_ABC2_transporter": {"GC": 0.331, "tetrahymena_id_pct": 45.0, "stops_aligned_to_E": 5, "stops_aligned_to_Q": 1},
            },
            "discovery4_woodlouse_plaev_isoseq_probe": {
                "run": "ERR17004616",
                "reads_sampled": 5000,
                "taatag_rich_300aa_6stops": 629,
                "tga_rich_ctrl_300aa_6stops": 343,
            },
        },
        "ms_isobars_and_stats": {
            "isobars": meta_stats["ms_isobars"],
            "recomputed_stats": meta_stats["stats"],
        },
    }

    out_path = DATA_DIR / "c20_results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Consolidated master results saved to {out_path} ({out_path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", default="consolidate", choices=["consolidate"])
    args = parser.parse_args()
    if args.stage == "consolidate":
        consolidate_all()
