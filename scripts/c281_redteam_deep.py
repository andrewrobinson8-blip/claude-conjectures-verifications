#!/usr/bin/env python3
"""
Round 2 Deep-Dive Re-Measurement & Adversarial Red-Team Script for Conjecture #281.
Reuses cache helpers from c281_verify.py and saves deep-dive results to data/c281_deep_results.json.
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from c281_verify import fetch_json, fetch_text, post_graphql, WORKSPACE, RESULTS_PATH

DEEP_PATH = WORKSPACE / "data" / "c281_deep_results.json"
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"


def run_deep_dive():
    base = json.loads(RESULTS_PATH.read_text())
    out = {}

    # ------------------------------------------------------------------
    # 1. TRUE LONG ISOFORM COMPARISONS (Human Q86TD4-1, Mouse, Rabbit, CAD89901.1)
    # ------------------------------------------------------------------
    print("=" * 80)
    print("DEEP 1: TRUE LONG ISOFORMS (Human Q86TD4-1, Mouse, Rabbit) & SPLICE SITES")
    print("=" * 80)

    def fetch_up_fasta(acc):
        txt = fetch_text(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", cache_prefix=f"upfa_{acc}")
        return "".join(l.strip() for l in txt.splitlines() if not l.startswith(">"))

    h_iso1 = fetch_up_fasta("Q86TD4-1")
    h_iso2 = fetch_up_fasta("Q86TD4-2")
    h_iso3 = fetch_up_fasta("Q86TD4-3")
    m_iso1 = fetch_up_fasta("Q7TQ48-1")
    m_iso2 = fetch_up_fasta("Q7TQ48-2")
    r_iso1 = fetch_up_fasta("P13666-1")
    r_iso2 = fetch_up_fasta("P13666-2")

    excised = base["module1_sequence"]["excised_segment"]["sequence"]
    mouse_long = m_iso1 if len(m_iso1) > len(m_iso2) else m_iso2
    rabbit_long = r_iso1 if len(r_iso1) > len(r_iso2) else r_iso2
    long_unique_human = h_iso1[17:480]
    c_term_human = h_iso1[480:]

    def comp_stats(s):
        return {
            "len": len(s),
            "DE_pct": round(100 * sum(c in "DE" for c in s) / len(s), 1),
            "KR_pct": round(100 * sum(c in "KR" for c in s) / len(s), 1),
            "net_charge": sum(c in "KR" for c in s) - sum(c in "DE" for c in s),
        }

    def best_local(q, tgt):
        best = (0, 0, "")
        L = len(q)
        for i in range(max(1, len(tgt) - L + 1)):
            sub = tgt[i : i + L]
            if len(sub) < L:
                continue
            sc = sum(a == b for a, b in zip(q, sub))
            if sc > best[0]:
                best = (sc, i + 1, sub)
        return round(100 * best[0] / L, 1), best[1], best[2]

    tail30 = excised[-30:]
    orth = {}
    for sp, seq in [("Mouse_long", mouse_long), ("Rabbit_long", rabbit_long)]:
        id75, p75, sub75 = best_local(excised, seq)
        id30, p30, sub30 = best_local(tail30, seq)
        idct, pct, _ = best_local(c_term_human[:100], seq)
        orth[sp] = {"len": len(seq), "excised_75aa_pct": id75, "tail_30aa_pct": id30, "tail_30aa_sub": sub30, "cterm_100aa_pct": idct}
        print(f"  vs {sp:12s} (len={len(seq)}): excised_75aa={id75}% (@{p75}) | tail_30aa={id30}% (@{p30}) | Cterm_100aa={idct}%")
    out["long_isoforms"] = {
        "human_iso1_len": len(h_iso1), "human_iso2_len": len(h_iso2), "human_iso3_len": len(h_iso3),
        "comp_long_exon": comp_stats(long_unique_human),
        "comp_excised_75aa": comp_stats(excised),
        "comp_cterm_shared": comp_stats(c_term_human),
        "orthologs": orth,
    }

    # ------------------------------------------------------------------
    # 2. GTEx v10 sQTL EXACT VARIANT IDs & RANKS
    # ------------------------------------------------------------------
    gid = "ENSG00000185739.13"
    gtex_deep = {}
    for tis in ["Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Muscle_Skeletal"]:
        sdata = fetch_json(
            f"https://gtexportal.org/api/v2/association/singleTissueSqtl?gencodeId={gid}&tissueSiteDetailId={tis}&datasetId=gtex_v10&itemsPerPage=1000",
            cache_prefix=f"gtex_sqtl_{tis}",
        )["data"]
        by_pheno = {}
        for r in sdata:
            by_pheno.setdefault(r["phenotypeId"], []).append(r)
        gtex_deep[tis] = {}
        for pid in sorted(by_pheno.keys()):
            if not any(x in pid for x in ["4206727", "4206953", "4242007"]):
                continue
            rows = sorted(by_pheno[pid], key=lambda x: x["pValue"])
            fs_rank = next(((i, r) for i, r in enumerate(rows, 1) if r["variantId"] == "chr16_4206754_TC_T_b38"), None)
            ms_rank = next(((i, r) for i, r in enumerate(rows, 1) if r["variantId"] == "chr16_4207285_T_C_b38"), None)
            gtex_deep[tis][pid] = {
                "n": len(rows),
                "top3": [(r["variantId"], r.get("snpId"), r["pValue"], round(r["nes"], 4)) for r in rows[:3]],
                "rs58255304": {"rank": fs_rank[0], "p": fs_rank[1]["pValue"], "nes": fs_rank[1]["nes"]} if fs_rank else None,
                "rs9924822": {"rank": ms_rank[0], "p": ms_rank[1]["pValue"], "nes": ms_rank[1]["nes"]} if ms_rank else None,
            }
    out["gtex_sqtl_exact"] = gtex_deep

    # ------------------------------------------------------------------
    # 3. OPEN TARGETS DEEP DIVE: rs9924822, rs201805957, rs9922726, rs5815197
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("DEEP 3: OPEN TARGETS — rs9924822, rs201805957, rs9922726, rs5815197 & QRS/HR/HCM COLOC")
    print("=" * 80)

    q_var_safe = """
    query VarSafe($vid: String!) {
      variant(variantId: $vid) {
        id rsIds chromosome position referenceAllele alternateAllele
        mostSevereConsequence { label }
        credibleSets(page: { index: 0, size: 100 }) {
          count
          rows {
            studyLocusId studyId studyType beta standardError pValueMantissa pValueExponent
            finemappingMethod confidence qtlGeneId sampleSize
            variant { id rsIds }
            study { id traitFromSource projectId publicationFirstAuthor publicationDate pubmedId nSamples nCases biosample { biosampleName } }
            locus(page: { index: 0, size: 30 }) {
              count
              rows { variant { id rsIds position } posteriorProbability beta pValueMantissa pValueExponent r2Overall }
            }
            l2GPredictions(page: { index: 0, size: 5 }) {
              rows { target { approvedSymbol } score }
            }
            colocalisation(page: { index: 0, size: 50 }) {
              count
              rows {
                h3 h4 clpp numberColocalisingVariants colocalisationMethod
                otherStudyLocus {
                  studyLocusId studyId studyType qtlGeneId
                  variant { id rsIds }
                  study { traitFromSource projectId biosample { biosampleName } }
                }
              }
            }
          }
        }
      }
    }
    """

    ev_581 = fetch_json("https://rest.ensembl.org/variation/human/rs5815197", cache_prefix="ens_v_5815197")
    m_581 = [x for x in ev_581["mappings"] if x.get("coord_system") == "chromosome" and x.get("seq_region_name") == "16"][0]
    print(f"rs5815197 Ensembl mapping: {m_581}")

    for label, vid in [
        ("rs9924822", "16_4207285_T_C"),
        ("rs201805957", "16_4207640_G_A"),
        ("rs9922726", "16_4207280_A_C"),
        ("rs5815197", "16_4205568_TG_T"),
    ]:
        try:
            res = post_graphql(OT_URL, q_var_safe, {"vid": vid}, cache_prefix=f"ot_safe_{label}")["data"]["variant"]
        except Exception as e:
            print(f"OT {label} ({vid}) err: {e}")
            res = None
        if not res:
            print(f"\nOT {label} ({vid}): NOT FOUND / None")
            out[f"ot_{label}"] = None
            continue
        rows = res["credibleSets"]["rows"]
        gwas = [r for r in rows if r["studyType"] == "gwas"]
        pqtls = [r for r in rows if r["studyType"] == "pqtl"]
        print(f"\nOT {label} ({vid}): total CS={res['credibleSets']['count']} (GWAS={len(gwas)}, pQTL={len(pqtls)}, other QTL={len(rows)-len(gwas)-len(pqtls)})")
        for r in gwas:
            st = r["study"] or {}
            my_pip = next((lr["posteriorProbability"] for lr in r["locus"]["rows"] if lr["variant"]["id"] == vid), None)
            print(f"  [GWAS] {r['studyId']:24s} | {str(st.get('traitFromSource'))[:45]:45s} | beta={r['beta']} p={r['pValueMantissa']}e{r['pValueExponent']} | CS={r['locus']['count']} | PIP={my_pip} | lead={r['variant']['rsIds']}")
        for r in pqtls:
            st = r["study"] or {}
            print(f"  [pQTL] {r['studyId']:35s} | proj={st.get('projectId')} | gene={r['qtlGeneId']} | beta={r['beta']} p={r['pValueMantissa']}e{r['pValueExponent']} | lead={r['variant']['rsIds']} | CS={r['locus']['count']}")
        out[f"ot_{label}"] = {
            "id": vid,
            "total_cs": res["credibleSets"]["count"],
            "gwas": gwas,
            "pqtls": pqtls,
        }

    # Detailed inspection of rs58255304 GWAS credible sets & colocalisations from base!
    print("\n--- DETAILED CREDIBLE SETS & COLOCALISATION FOR rs58255304 GWAS SIGNALS ---")
    fs_cs = base["module4_redteam"]["ot_variants"]["rs58255304"]["credibleSets"]
    gwas_details = {}
    for cs in fs_cs:
        if cs["studyType"] != "gwas":
            continue
        sid = cs["studyId"]
        trait = (cs.get("study") or {}).get("traitFromSource")
        print(f"\n>>> {sid} | {trait} | lead={cs['variant']['rsIds']} | beta={cs['beta']} SE={cs['standardError']} p={cs['pValueMantissa']}e{cs['pValueExponent']} | method={cs['finemappingMethod']} | N={cs['sampleSize']}")
        lrows = sorted(cs["locus"]["rows"], key=lambda x: x["posteriorProbability"] or 0, reverse=True)
        print(f"    Top 8 variants in {cs['locus']['count']}-variant credible set:")
        for lr in lrows[:8]:
            print(f"      {lr['variant']['id']:20s} {str(lr['variant']['rsIds']):14s} PIP={lr['posteriorProbability']:.4f} r2={lr['r2Overall']} p={lr['pValueMantissa']}e{lr['pValueExponent']}")
        crows = (cs.get("colocalisation") or {}).get("rows", [])
        crows_s = sorted(crows, key=lambda x: (x.get("h4") or 0, x.get("clpp") or 0), reverse=True)
        print(f"    Top colocalisations (total {len(crows)}):")
        for c in crows_s[:12]:
            osl = c["otherStudyLocus"]
            ost = osl.get("study") or {}
            bio = (ost.get("biosample") or {}).get("biosampleName", "")
            print(f"      method={c.get('colocalisationMethod')} H4={c.get('h4')} H3={c.get('h3')} CLPP={c.get('clpp')} | {osl['studyType']} {osl['studyId']} ({bio}) lead={osl['variant']['rsIds']} trait={ost.get('traitFromSource')}")
        gwas_details[sid] = {
            "trait": trait,
            "beta": cs["beta"], "se": cs["standardError"],
            "p": f"{cs['pValueMantissa']}e{cs['pValueExponent']}",
            "cs_size": cs["locus"]["count"],
            "top_locus": lrows[:10],
            "top_colocs": crows_s[:15],
        }
    out["rs58255304_gwas_details"] = gwas_details

    # ------------------------------------------------------------------
    # 4. SARCALUMENIN PLASMA pQTL STUDIES (Fenland, deCODE, MS, UKB-PPP) & ALL SRL GWAS EVIDENCES!
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("DEEP 4: SARCALUMENIN PLASMA pQTL STUDIES & ALL SRL GWAS EVIDENCES (FinnGen/UKB/HCM)")
    print("=" * 80)

    q_study = """
    query StudyDetail($sid: String!) {
      study(studyId: $sid) {
        id studyType projectId traitFromSource publicationFirstAuthor publicationDate pubmedId
        publicationTitle nSamples nCases
        credibleSets(page: { index: 0, size: 50 }) {
          count
          rows {
            studyLocusId chromosome position beta standardError pValueMantissa pValueExponent
            effectAlleleFrequencyFromSource finemappingMethod
            variant { id rsIds referenceAllele alternateAllele }
            locus(page: { index: 0, size: 15 }) {
              count
              rows { variant { id rsIds } posteriorProbability r2Overall }
            }
            colocalisation(page: { index: 0, size: 20 }) {
              count
              rows {
                h4 clpp colocalisationMethod
                otherStudyLocus {
                  studyId studyType qtlGeneId variant { id rsIds }
                  study { traitFromSource projectId biosample { biosampleName } }
                }
              }
            }
          }
        }
      }
    }
    """
    # Search for SRL / sarcalumenin studies in Open Targets
    s_search = post_graphql(
        OT_URL,
        '{ search(queryString: "sarcalumenin", entityNames: ["study"], page: {index: 0, size: 30}) { total hits { id name } } }',
        cache_prefix="ot_search_sarcalumenin",
    )["data"]["search"]["hits"]
    s_search2 = post_graphql(
        OT_URL,
        '{ search(queryString: "SRL", entityNames: ["study"], page: {index: 0, size: 30}) { total hits { id name } } }',
        cache_prefix="ot_search_srl",
    )["data"]["search"]["hits"]
    study_ids = sorted({h["id"] for h in s_search + s_search2})
    print(f"Found Open Targets studies matching 'sarcalumenin'/'SRL': {study_ids}")

    pqtl_studies_detail = {}
    pqtl_leads_chr16 = set()
    for sid in study_ids:
        st = post_graphql(OT_URL, q_study, {"sid": sid}, cache_prefix=f"ot_study_{sid}")["data"]["study"]
        if not st:
            continue
        chr16_cs = [c for c in st["credibleSets"]["rows"] if c["chromosome"] == "16"]
        print(f"\n  Study {sid} ({st['studyType']} | {st['projectId']} | {st['publicationFirstAuthor']} {st['publicationDate']} PMID={st['pubmedId']} N={st['nSamples']}):")
        print(f"    Trait: {st['traitFromSource']} | total CS={st['credibleSets']['count']} | chr16 cis CS={len(chr16_cs)}")
        for c in chr16_cs:
            v = c["variant"]
            if v.get("rsIds"):
                pqtl_leads_chr16.add(v["rsIds"][0])
            fs_in_cs = [lr for lr in c["locus"]["rows"] if lr["variant"]["id"] == "16_4206754_TC_T"]
            print(f"    cis-pQTL: lead={v['id']} ({v['rsIds']}) ref={v['referenceAllele']} alt={v['alternateAllele']} | beta={c['beta']} SE={c['standardError']} p={c['pValueMantissa']}e{c['pValueExponent']} EAF={c['effectAlleleFrequencyFromSource']} | CS={c['locus']['count']} | rs58255304_in_CS={fs_in_cs}")
            # Print top 5 colocs
            colocs = sorted(c["colocalisation"]["rows"], key=lambda x: x.get("h4") or 0, reverse=True)
            for col in colocs[:5]:
                osl = col["otherStudyLocus"]
                print(f"       coloc: H4={col.get('h4')} CLPP={col.get('clpp')} | {osl['studyType']} {osl['studyId']} lead={osl['variant']['rsIds']} trait={(osl['study'] or {}).get('traitFromSource')}")
        pqtl_studies_detail[sid] = {"meta": {k: st[k] for k in ["id", "studyType", "projectId", "traitFromSource", "publicationFirstAuthor", "publicationDate", "pubmedId", "nSamples"]}, "chr16_cs": chr16_cs}
    out["srl_pqtl_studies"] = pqtl_studies_detail

    # Check LD between rs58255304 and ALL chr16 cis-pQTL lead variants!
    pqtl_ld = {}
    if pqtl_leads_chr16:
        print("\n  --- EUR LD BETWEEN rs58255304 AND ALL SRL cis-pQTL LEAD VARIANTS ---")
        for lrs in sorted(pqtl_leads_chr16):
            if lrs == "rs58255304":
                pqtl_ld[lrs] = {"r2": 1.0, "d_prime": 1.0}
                print(f"    rs58255304 <-> {lrs:14s}: r2=1.0000 D'=1.0000 (SAME VARIANT)")
                continue
            try:
                pw = fetch_json(
                    f"https://rest.ensembl.org/ld/human/pairwise/rs58255304/{lrs}?population_name=1000GENOMES:phase_3:EUR",
                    cache_prefix=f"ens_ld_pqtl_{lrs}",
                )
                eur = [x for x in pw if x.get("population_name") == "1000GENOMES:phase_3:EUR"]
                pqtl_ld[lrs] = eur[0] if eur else pw[:1]
                print(f"    rs58255304 <-> {lrs:14s}: EUR {pqtl_ld[lrs]}")
            except Exception as e:
                print(f"    rs58255304 <-> {lrs:14s}: err={e}")
    out["pqtl_ld"] = pqtl_ld

    # Also query Open Targets target.evidences for SRL (gwas_credible_sets) to see ALL clinical disease/trait GWAS mapped to SRL (FinnGen, UKB, HCM, AF, etc.)!
    q_ev = """
    {
      target(ensemblId: "ENSG00000185739") {
        evidences(datasourceIds: ["gwas_credible_sets"], size: 100) {
          count
          rows {
            score
            disease { id name }
            studyId
            credibleSet {
              studyId studyType beta standardError pValueMantissa pValueExponent
              variant { id rsIds position }
              study { traitFromSource projectId publicationFirstAuthor publicationDate nSamples nCases }
              locus(page: { index: 0, size: 5 }) { count }
              l2GPredictions(page: { index: 0, size: 3 }) { rows { target { approvedSymbol } score } }
            }
          }
        }
      }
    }
    """
    ev_res = post_graphql(OT_URL, q_ev, cache_prefix="ot_srl_gwas_ev")["data"]["target"]["evidences"]
    print(f"\n--- ALL OPEN TARGETS GWAS CREDIBLE SET EVIDENCES FOR SRL (count={ev_res['count']}) ---")
    srl_gwas_ev = []
    for r in ev_res["rows"]:
        cs = r["credibleSet"] or {}
        st = cs.get("study") or {}
        v = cs.get("variant") or {}
        l2g = [(x["target"]["approvedSymbol"], round(x["score"], 2)) for x in (cs.get("l2GPredictions") or {}).get("rows", [])]
        rec = {
            "disease": r["disease"]["name"],
            "score": round(r["score"], 3),
            "studyId": cs.get("studyId"),
            "projectId": st.get("projectId"),
            "trait": st.get("traitFromSource"),
            "lead_id": v.get("id"),
            "lead_rs": v.get("rsIds"),
            "beta": cs.get("beta"),
            "p": f"{cs.get('pValueMantissa')}e{cs.get('pValueExponent')}",
            "nSamples": st.get("nSamples"),
            "nCases": st.get("nCases"),
            "cs_size": (cs.get("locus") or {}).get("count"),
            "l2g": l2g,
        }
        srl_gwas_ev.append(rec)
        print(f"  {rec['studyId']:25s} [{str(rec['projectId']):12s}] | {rec['disease'][:34]:34s} | lead={str(rec['lead_rs']):14s} ({rec['lead_id']}) | beta={rec['beta']} p={rec['p']} | cases={rec['nCases']} | L2G={l2g[:2]}")
    out["srl_gwas_evidences"] = srl_gwas_ev

    # Also check GWAS Catalog v2 API for rs58255304, rs9924822, rs889807, rs201805957!
    print("\n--- GWAS CATALOG v2 API CHECK ---")
    gwas_cat = {}
    for rs in ["rs58255304", "rs9924822", "rs889807", "rs201805957"]:
        try:
            gc = fetch_json(
                f"https://www.ebi.ac.uk/gwas/rest/api/v2/single-nucleotide-polymorphisms/{rs}/associations?size=50",
                cache_prefix=f"gwascat_v2_{rs}",
            )
            assocs = gc.get("_embedded", {}).get("associations", [])
            gwas_cat[rs] = assocs
            print(f"  GWAS Catalog v2 {rs}: {len(assocs)} associations")
            for a in assocs[:12]:
                print(f"    p={a.get('pvalue')} beta={a.get('beta_num')} {a.get('beta_direction')} {a.get('beta_unit')} or={a.get('or_per_copy_num')} trait={a.get('efo_traits')} risk={a.get('risk_allele')}")
        except Exception as e:
            print(f"  GWAS Catalog v2 {rs}: {e}")
    out["gwas_cat_v2"] = {k: len(v) for k, v in gwas_cat.items()}

    # ------------------------------------------------------------------
    # 5. ANNOTATE ALL 20 EUR HIGH-LD PROXIES (r2 >= 0.8) OF rs58255304
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("DEEP 5: ANNOTATE ALL 20 EUR HIGH-LD PROXIES (r2 >= 0.8) OF rs58255304")
    print("=" * 80)
    eur_ld_list = [x for x in base["module4_redteam"]["ld_proxies"]["EUR"]["top25"] if float(x["r2"]) >= 0.8]
    proxy_annots = []
    for x in eur_ld_list:
        prs = x["variation2"]
        try:
            ev = fetch_json(f"https://rest.ensembl.org/variation/human/{prs}", cache_prefix=f"ens_proxy_{prs}")
            m = [z for z in ev.get("mappings", []) if z.get("coord_system") == "chromosome" and z.get("seq_region_name") == "16"]
            m0 = m[0] if m else {}
            rec = {
                "rsid": prs,
                "r2_eur": float(x["r2"]),
                "dprime_eur": float(x["d_prime"]),
                "pos": m0.get("start"),
                "alleles": m0.get("allele_string"),
                "consequence": ev.get("most_severe_consequence"),
                "dist_to_fs": (m0.get("start") - 4206754) if m0.get("start") else None,
            }
            proxy_annots.append(rec)
            print(f"  {prs:14s} r2={rec['r2_eur']:.4f} D'={rec['dprime_eur']:.4f} chr16:{str(rec['pos']):9s} ({rec['dist_to_fs']:+7d} bp) {str(rec['alleles']):12s} {rec['consequence']}")
        except Exception as e:
            print(f"  {prs}: err {e}")
    out["eur_proxy_annots"] = proxy_annots

    # ------------------------------------------------------------------
    # 6. NEIGHBORING GENES ON chr16p13.3
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("DEEP 6: NEIGHBORING PROTEIN-CODING GENES ON chr16p13.3 (chr16:4.0-4.4Mb)")
    print("=" * 80)
    neigh = fetch_json("https://rest.ensembl.org/overlap/region/human/16:4000000-4400000?feature=gene", cache_prefix="ens_neigh_genes")
    pc_neigh = [g for g in neigh if g.get("biotype") == "protein_coding"]
    for g in sorted(pc_neigh, key=lambda x: x["start"]):
        dist = min(abs(g["start"] - 4206754), abs(g["end"] - 4206754)) if not (g["start"] <= 4206754 <= g["end"]) else 0
        print(f"  {g.get('external_name', g['id']):12s} ({g['id']}) chr16:{g['start']}-{g['end']} strand={g['strand']:+d} dist_to_rs58255304={dist:,d} bp")
    out["neighboring_genes"] = [{"symbol": g.get("external_name"), "id": g["id"], "start": g["start"], "end": g["end"]} for g in pc_neigh]

    DEEP_PATH.write_text(json.dumps(out, indent=2, default=str))
    print(f"\n[DONE] Saved deep-dive results to {DEEP_PATH}")


if __name__ == "__main__":
    run_deep_dive()
