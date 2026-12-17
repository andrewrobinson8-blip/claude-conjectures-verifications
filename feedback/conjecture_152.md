# Feedback for Claude Conjecture #152

**Conjecture:** [De novo 3–4-bp duplications in human genomic hotspots may be predominantly maternal, unlike most germline mutations](https://conjectures.claude.com/genome-gazing/152)  
**Full Reports:** [Peer Review](../reports/c152_peer_reviewer.md) · [External 5-Cohort Replication & PRDM9/DMC1 Control](../reports/c152_external_replication.md)

---

## Part 1: Initial Verification Note (3,465 characters)

```text
Independent verification of Conjecture #152 (Zenodo 14025565, PMC11429951 Table S2A, GRCh38 flanks, GENCODE v46):

1. Exact reproducibility & zero-gnomAD validation (strengthens core claim)
- Reapplying the unrepeated aperiodic 3–4-bp tandem-duplication rule reproduces exact counts: 818 unique Icelandic sites (833 calls; 13/15 recurrent pairs are MZ twins collapsed by dedup) and 81 Korean sites (all MEDIUM). Reported Fisher P-values and Korean Clopper-Pearson CIs verify exactly.
- Without gnomAD, GENCODE v46 convergent protein-coding 3' ends (sep <=20 kb, +/-2 kb) show 5.78x enrichment of Icelandic dup818 vs SNVs (57/818, P=2.1e-25) with a sharp maternal flip (25.8% pat vs 65.5% outside, P=2.3e-5; 11.1% pat in >80%-phased children at +/-5 kb, P=1.1e-3), replicating in Korea (4.05x at sep <=10 kb +/-5 kb, 5/81, P=8.2e-3; +1 Mb shifted & 5' TSS controls null). Purely de novo Icelandic self-clusters (<=5 kb, 5 unrelated pairs) are 0 F / 6 M (P=2.7e-3). Even if all 36 untraced hotspot calls were paternal, maternal enrichment survives (P=3.4e-4).

2. Specificity & recombination confounders ruled out
- Across 9 control indel classes (del_1-5bp, ins_1-2/5bp, existing STRs, non-dup 3-4-bp ins), none flips maternal in <=10 kb clusters or convergent 3' ends. 3-4-bp deletions show mild convergent-3' enrichment (1.54x, P=9.4e-12, consistent with TOP1) yet remain 70.9% paternal (100 F, 41 M, P=0.21), refuting a generic regional indel maternal bias.
- Maternal dup818 do not colocalize with Palsson oNCOs (1/91 <=10 kb) or chr8p/16p (P=0.72) and lie in lower 1-Mb maternal NCO/DSB bins (P=0.016-0.042). A kb-scale check against PRDM9/DMC1 hotspots (Hinch et al. 2023) is still worth adding given the chrX null.

3. Decisive missing test for Question 1 (maternal age in proband.info.tsv)
- In Poisson regression across 5,400 Icelandic probands with parental ages (controlling for 3-gen phasing), genome-wide maternal dup818 (n=89 unique sites) show a flat maternal age slope (RR/10 yr=0.915, 95% CI 0.64-1.31), significantly flatter than maternal C>G (1.83, P=1.6e-4), 3-4-bp STRs (1.64, P=0.017), and SNVs (1.33, P=0.041). Our convergent-3' maternal subset (n=16, RR=1.38, CI 0.62-3.07) is underpowered; testing maternal age directly on your 41 maternal hotspot calls in proband.info.tsv would decisively separate decades-long dictyate cohesin arrest from an age-independent window (fetal oogenesis, pre-ovulatory burst, or early cleavage).

4. Key caveats & additions
- Please report M:F:U separately for the 38 non-gnomAD vs 40 gnomAD-listed Icelandic hotspot calls (omitted from ev-parents).
- Maternal dup818 are sharply AT-rich (21-bp GC 37.2% vs 43.1% pat, P=1.7e-4; inside convergent 3' ends: 31.4% vs 48.1%, P=0.0036), and 15% (123/818) overlap mismatched-period STRs or >=85% AT tracts (signal holds after removal). Given the Korean MEDIUM (35-42x) -> gnomAD/ToMMo (23-24x) -> Iceland (17x) -> HiFi (4.5x) gradient, stratifying HiFi vs short-read enrichment by GC/STR-masking would clarify true effect size.
- Minor notes: subtracting published outside counts (244 F, 107 M) from public dnms.tsv totals (245 F, 148 M) recovers the <5-suppressed hotspot paternal count (k=1). Replication targets: Noyes et al. 2026 (long-read phased), Sasani et al. 2019 (CEPH 3-gen), Kaplanis et al. 2022 (GEL/DDD), Qin et al. 2026 (Chinese trios); mechanistic links: Silva et al. 2020 (oocyte Rec8-cohesin) & Uuskula-Reimand et al. 2025 (TOP2B-cohesin hotspots).
```

---

## Part 2: External Out-of-Sample Replication & PRDM9/DMC1 Addendum

```text
Follow-up external out-of-sample replication & kb-scale PRDM9/DMC1 control for Conjecture #152 (zero gnomAD, zero Iceland overlap):

1. Multi-cohort open-access WGS replication at GENCODE v46 convergent protein-coding 3' ends (<=20 kb +/-2 kb):
- Strictly non-overlapping stratified CMH meta-analysis across 4 new cohorts (Sasani 2019 CEPH 3-gen, Noyes 2026 long-read HiFi+ONT, SSC Turner/Werling, MSSNG Yuen; n=764 dup34, excluding Porubsky-in-Sasani & Noyes-in-SSC overlap): 34/764, OR=3.94x (95% CI 2.78–5.57, P=2.45e-16); adding Korea (n=845): OR=3.96x (P=2.45e-18). Controls null (+1 Mb shift 0.83x, P=0.75; 5' TSS 1.23x, P=0.16; same-caller MSSNG non_dup_ins34 1.03x, P=0.85).
- Ultra-clean singletons (no recurrence, no dbSNP rsID, no hidden STR/>=85% AT; n=523): 19/523, OR=3.18x (CI 2.01–5.05, P=5.43e-7; +1 Mb shift 1.04x).
- Long-read phased validation (Noyes et al. 2026): 1/6 germline dup34 (14.0x, P=0.070) lands 367 bp from convergent ITGBL1(+)/FGF14(-) (chr13:101721223:C:CAGTT) — long-read validated, germline, maternal, non-STR, and AT-rich (gc21=28.6%). External dup34 also replicate the AT-richness shift inside convergent 3' ends (gc21 35.9% vs 43.2% outside, P=0.0046) and cluster near Icelandic dup818 (<=20 kb: 2.13x, P=0.0033; 4 clean singleton MSSNG hits within 82 bp–9 kb of Icelandic dup818 at FMNL2/PRPF40A, PIAS1/CALML4, MFSD4B/REV3L, RUNDC3B/SLC25A40).

2. kb-scale PRDM9/DMC1 meiotic DSB hotspot control (Pratto et al. 2014 GSE59836 / Hinch et al. 2023):
- Positive control verified: Palsson paternal/maternal oNCOs are 25.3x / 12.7x enriched in PRDM9_A_union (P<1e-300).
- Icelandic dup818 show zero enrichment (all 1.16x, P=0.44; maternal 1.07x, P=0.79; PRDM9_A_intersect 0.42x). Exactly 0/23 maternal convergent-3' dup818 overlap PRDM9_A_union or intersect, and dup818 inside PRDM9_A_union are 75.0% paternal (12 F, 4 M) — decisively ruling out PRDM9/DMC1 meiotic DSB confounding.
```
