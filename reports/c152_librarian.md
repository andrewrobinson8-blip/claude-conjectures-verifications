# Librarian Literature Audit: Conjecture #152

**Conjecture Audited:** *"De novo 3–4-bp duplications in human genomic hotspots may be predominantly maternal, unlike most germline mutations"* (linked to 2,785 gnomAD rare 3–4-bp duplication hotspots, convergent 3′ ends of oocyte-expressed gene pairs, and hypothesized cohesin/Topoisomerase II activity).  
**Audit Date:** December 17, 2026  
**Databases & Full-Text Sources Audited:** Europe PMC (peer-reviewed literature + bioRxiv/medRxiv preprints through Dec 2026), NCBI PubMed & PMC full-text XML, OpenAlex (including complete forward-citation graphs of Palsson et al. 2025, Boot et al. 2022, Stantial et al. 2020, Reijns et al. 2022, Canela et al. 2017/2019, Busslinger et al. 2017, and Goldmann et al. 2018), and targeted web searches.

---

## Executive Verdict on Novelty

**Verdict: GENUINELY NOVEL.**

No published paper or preprint through December 2026 has reported:
1. A genome-wide catalog of thousands of kilobase-scale (~1–2 kb) hotspots of **rare 3–4-bp tandem duplications** in human population variation (gnomAD or TOPMed);
2. **Predominantly maternal parent-of-origin bias** for **de novo 3–4-bp duplications** within localized genomic hotspots (reversing the genome-wide ~70–80% paternal bias);
3. Enrichment of germline 3–4-bp duplication hotspots at **convergent 3′ ends of oocyte-expressed genes**; or
4. An endogenous **oocyte cohesin + Topoisomerase II (TOP2)** mutational mechanism generating heritable maternal 3–4-bp tandem duplications in the human germline.

All individual mechanistic components exist in **separate, previously unconnected literatures** (yeast/cancer TOP2 mutagenesis; somatic fibroblast cohesin positioning; cancer TOP2B-cohesin mutagenesis; germline TOP1 deletion mutagenesis; oocyte SNV transcription-associated mutagenesis; meiotic recombination-associated indel/SV mutagenesis). Conjecture #152 makes a genuinely novel empirical observation and cross-domain synthesis.

---

## Structured Classification of the Literature

### (a) Already Directly Reported (Established Building Blocks)
* **Trapped Topoisomerase II causes 1–4-bp (specifically 2–4-bp) de novo tandem duplications via NHEJ in yeast and somatic cancer:**
  * **Stantial et al. (2020)**, *PNAS* (`10.1073/pnas.2008721117`, PMID: `33046655`, PMCID: `PMC7604471`): Overexpression of hyper-cleavage yeast `top2-F1025Y,R1128G` produces 1–4-bp de novo tandem duplications requiring NHEJ fill-in of 4-bp staggered overhangs after clean enzyme removal.
  * **Boot et al. (2022)**, *PNAS* (`10.1073/pnas.2114024119`, PMID: `35058360`, PMCID: `PMC8795545`): Recurrent somatic *TOP2A* p.K743N mutations in human tumors cause an indel mutator signature (`ID_TOP2α`, matching COSMIC **ID17**) dominated by 2–4-bp duplications and small deletions, plus genomic rearrangements.
  * **Follow-up TOP2 mutagenesis work (2023–2026, somatic/experimental only):** **Bandak et al. (2023)** (*PNAS* `10.1073/pnas.2302064120`, PMID: `37406101`, naturally occurring *TOP2B* hypercleavage variants in cancer databases); **Nitiss et al. (2024)** (*IJMS* `10.3390/ijms251910247`, PMID: `39408578`, review); **Koh et al. (2025)** (*Nat Genet* `10.1038/s41588-025-02152-y`, PMID: `40210680`, redefined cancer InDel taxonomy citing Boot 2022 and Reijns 2022); **Skinner et al. (2026)** (*Genome Res* `10.1101/gr.281868.126`, PMID: `43009285`, doxorubicin signatures in cancer); **Ontoso et al. (2026)** (*PNAS* `10.1073/pnas.2616452123`, PMID: `42679034`, multispecies TOP2-hc toolkit in yeast/mouse). None examine the human germline or maternal/oocyte indels.
* **Transcription relocates cohesin to convergent gene 3′ ends (in `Ctcf`/`Wapl`-deficient somatic cells) and cohesin positions TOP2B:**
  * **Busslinger et al. (2017)**, *Nature* (`10.1038/nature22063`, PMID: `28445458`): In `Ctcf`/`Wapl` double-knockout mouse fibroblasts, Scc1-cohesin accumulates specifically at 3′ ends of active convergent gene pairs.
  * **Canela et al. (2017)**, *Cell* (`10.1016/j.cell.2017.06.034`, PMID: `28735753`) and **Canela et al. (2019)**, *Mol Cell* (`10.1016/j.molcel.2019.04.030`, PMID: `31178350`): Cohesin positions TOP2B at loop anchors/CTCF sites, and active transcription doubles the rate at which TOP2 cleavage complexes convert into irreversible DSBs.
  * **Silva et al. (2020)**, *J Cell Biol* (`10.1083/jcb.201906100`, PMID: `32328639`, PMCID: `PMC7147110`): In mammalian oocytes, Wapl releases Scc1-cohesin, whereas meiosis-specific **Rec8-cohesin** is resistant to Wapl release and persists on chromosomes throughout decades-long prophase I arrest—providing a biologically concrete parallel to Wapl-depleted somatic cells (though not yet mapped to convergent 3′ ends or mutations in oocytes).
* **Oocyte transcription-associated mutagenesis exists for SNVs:**
  * **Seplyarskiy et al. (2021)**, *Science* (`10.1126/science.aba7408`, PMID: `34385354`, PMCID: `PMC9217108`): Decomposed TOPMed rare **SNVs** into 9 processes, identifying a transcriptionally asymmetric oocyte-specific mutational process. Full-text scan confirms **0 mentions of `indel` or `duplication`**.
  * **Wyman et al. (2026)**, *Genetics* (`10.1093/genetics/iyag144`, PMID: `42237936`, PMCID: `PMC13439702`): Showed maternal **SNV** de novo mutation rates rise with gene expression in fetal female germline, adult oocytes, and adult ovary. Full-text scan confirms **0 mentions of `indel`, `duplication`, `convergent`, `cohesin`, or `3′ end`**.

### (b) Closely Related but Distinct Literature (Potential Confounders & Parallels)
1. **TOP2B–cohesin binding delineates localized mutational hotspots in *cancer* genomes — Uusküla-Reimand et al. (2025)**, *Nature Communications* (`10.1038/s41467-025-65005-6`, PMID: `41271620`, PMCID: `PMC12638796`):
   * *Closest somatic/mechanistic parallel found.* Mapped TOP2B, CTCF, and cohesin (RAD21) binding and analyzed 97 million somatic SNVs/indels and SVs across 6,500 whole cancer genomes. Found TOP2B–CTCF–RAD21 and TOP2B–RAD21 sites are enriched for somatic mutations, indels (in melanoma and other cancers), and SV breakpoints at highly transcribed, evolutionarily conserved loci.
   * *How it differs:* Purely somatic cancer genomics; did not analyze 3–4-bp tandem duplications (only 1 hit for "duplication" in SV annotation, 0 hits for `ID17` or `convergent`), did not examine gnomAD or germline DNMs (only one speculative sentence noting TOP2B *"may exert a broader influence on the evolutionary dynamics of the germline genome"*), and no maternal/oocyte analysis.
2. **TOP1 transcription-associated mutagenesis drives germline 2–5-bp *deletions* — Reijns et al. (2022)**, *Nature* (`10.1038/s41586-022-04403-y`, PMID: `35140396`, PMCID: `PMC8866115`):
   * Showed TOP1 cleavage at genome-embedded ribonucleotides causes COSMIC **ID4** (2–5-bp **deletions** at `TNT` motifs) in cancer and human germline de novo indels (analyzed via Gene4Denovo), correlating with germ-cell transcription.
   * *How it differs:* Opposite mutation polarity (**deletions** vs **3–4-bp duplications**; `duplication` appears **0 times** in full text), driven by **TOP1** (TOP2 mentioned only once in passing regarding cancer ID17), and did **not** analyze parent-of-origin (maternal vs paternal) bias or convergent gene 3′ ends.
3. **Meiotic recombination (PRDM9/DMC1) hotspots drive insertion-biased indels & SVs in human germline — Hinch et al. (2023)**, *Science* (`10.1126/science.adh2531`, PMID: `38033082`, PMCID: `PMC7615360`):
   * *Critical potential confounder to check!* Showed programmed meiotic DSB (PRDM9/DMC1) hotspots (~2% of the genome) have 100–1300-fold elevated indel and SV mutation rates per break, with a **strong excess of insertions over deletions** in unique DNA and tandem repeats on autosomes (reversing the 2:1 genome-wide deletion bias), while the insertion bias is **reversed on the X chromosome**.
   * *How it differs:* Driven by SPO11/PRDM9 meiotic breaks (~3-fold more mutagenic in **paternal** meiosis [0.234 DNMs/sperm] than maternal [0.080 DNMs/egg]), spans broad indel/SV sizes (especially elevated near telomeres), and does not involve TOP2 (0 hits) or convergent gene 3′ ends. **Action item for analysts:** Test whether Conjecture #152's 2,785 hotspots are disjoint from PRDM9/DMC1 recombination hotspots (note that Conjecture #152 also saw a lack of expected X-chromosome enrichment, which warrants comparing against Hinch et al.'s X-chromosome reversal!).
4. **Known maternal-biased germline mutation phenomena (all distinct):**
   * **Maternal C>G-enriched regions (CGERs) & oocyte-aging DSB clusters:** **Jónsson et al. (2017)** (*Nature* `10.1038/nature24018`), **Goldmann et al. (2018)** (*Nat Genet* `10.1038/s41588-018-0071-6`, PMID: `29507425`), **Gao et al. (2019)** (*PNAS* `10.1073/pnas.1901259116`, PMID: `31019089`), and **Palsson et al. (2025)** (*Nature* `10.1038/s41586-024-08450-5`). These are megabase-scale regions (notably chr8p, chr9, chr16p) enriched for maternal C>G SNV clusters, long-range maternal NCOs, and maternal deletions—not 1–2 kb 3–4-bp duplication hotspots at convergent 3′ ends.
   * **Single-locus maternal bias at *RNU4-2*:** **Chen et al. (2024)** (*Nature* `10.1038/s41586-024-07773-7`, PMID: `38991538`) and **Nava et al. (2025)** (*Nat Genet* `10.1038/s41588-025-02184-4`) found pathogenic de novo variants (mostly a 1-bp insertion) in *RNU4-2* are overwhelmingly maternal (54/54 traced cases), and **Xue et al. (2026)** (bioRxiv `10.64898/2026.10.12.758683`) implicated APOBEC3 in Pol II snRNA hypermutability. Distinct single-gene/snRNA phenomenon.
   * **Maternal-biased large recurrent CNVs:** e.g., 16p11.2 (**Duyzend et al. 2016**, *AJHG* `10.1016/j.ajhg.2015.11.017`) and 22q11.2 (**Delio et al. 2013**, *AJHG* `10.1016/j.ajhg.2013.01.018`), driven by NAHR between large segmental duplications.
   * **5′ TSS germline mutation hotspots & spermatogonial selection hotspots:** **Cortés Guzmán et al. (2025)** (*Nat Commun* `10.1038/s41467-025-66201-0`, PMID: `41298429`, PMCID: `PMC12658150`) reported germline SNV hypermutability at 5′ transcription start sites fueled by early embryonic mutagenesis (not 3′ convergent ends or maternal 3–4-bp duplications); **Seplyarskiy et al. (2025)** (*Nature* `10.1038/s41586-025-09579-7`) and **Neville et al. (2025)** (*Nature* `10.1038/s41586-025-09448-3`) characterized paternal spermatogonial selection hotspots.
5. **Post-mitotic neuronal somatic indels:** **Luquette et al. (2022)** (*Nat Genet* `10.1038/s41588-022-01180-2`) and **Ganz et al. (2024)** (*Cell* `10.1016/j.cell.2024.02.025`, PMCID: `PMC11062076`) found TOP1-linked ID4 deletions and clock-like ID5/ID8 in aging human neurons, with **0 mentions** of ID17, TOP2, or 3–4-bp duplications.

### (c) Genuinely Novel Claims of Conjecture #152
1. Existence of **2,785 narrow (~1.9 kb) autosomal hotspots** of rare 3–4-bp tandem duplications in gnomAD (23.8-fold replicated in held-out East/South Asian variants).
2. **~17-fold de novo enrichment** of 3–4-bp duplications inside those hotspots in Icelandic families (after excluding gnomAD sites to avoid circularity).
3. **Dramatic maternal parent-of-origin reversal** inside those hotspots (41 maternal vs ≤4 paternal, vs 244 paternal : 107 maternal outside hotspots).
4. Strong enrichment of these hotspots at **convergent 3′ ends of oocyte-expressed gene pairs** (47% for top-tertile pairs vs 0.7% for bottom-tertile pairs), motivating a novel **oocyte cohesin + TOP2** hypothesis for heritable maternal mutagenesis.

---

## Specific Investigation 1: Palsson et al. (2025), Earlier deCODE Studies, and Porubsky et al. (2025)

* **Palsson et al. (2025)**, *"Complete human recombination maps"*, *Nature* (`10.1038/s41586-024-08450-5`, PMID: `39843742`, PMCID: `PMC11922761`):
  * **Direct full-text audit confirms they did NOT notice maternal enrichment of 3–4-bp duplications or localized maternal duplication hotspots.**
  * The string `duplication` appears only once in the entire text (*"Meiosis is initiated by duplication of the genetic material..."*). `topoisomerase`, `TOP2`, `TOP1`, `cohesin`, and `convergent` have **0 occurrences**.
  * Indels are analyzed in only two places:
    1. **Polymorphic indel gene-conversion bias:** Among 623,624 common indels (MAF > 0.5%) used as informative markers for NCO detection, maternal NCOs showed an **insertion-retention bias** (the longer pre-existing allele was retained 62.5% of the time, 95% CI: 60.4–64.4%, $P = 1.7\times 10^{-?}$—strictly a transmission bias at pre-existing polymorphisms, not de novo mutations).
    2. **NCO-proximal DNM spectra:** Among 382,566 DNMs evaluated near oNCOs (Extended Data Fig. 5 includes phased SNP/indel counts vs distance to oNCO center), the mutation spectrum analysis (Fig. 3a) focuses on SNV classes and shows maternal NCO-proximal DNMs are heavily enriched for **C>G transversions** (37.2% vs 7.55% genome-wide, $P = 4.65 \times 10^{-49}$), explaining previously known megabase-scale C>G-enriched regions (CGERs).
  * *Note on Conjecture #152 Limitation (line 57):* Conjecture #152 cites `[6]` (Palsson et al. 2025) when noting *"The maternal bias could reflect a regional effect on several indel types [6]."* That refers to the authors' own exploratory reanalysis of other indel types in the Palsson et al. Zenodo DNM table (`10.5281/zenodo.14025565`), **not** a result published by Palsson et al.
* **Earlier deCODE papers — Jónsson et al. (2017)** (*Nature*, `10.1038/nature24018`, PMID: `28959963`; 1,548 trios, 108,778 DNMs including indels, 42,961 phased) and **Halldorsson et al. (2019)** (*Science*, `10.1126/science.aau1043`, PMID: `30679340`; 200,435 DNMs):
  * Identified megabase-scale maternal C>G hotspots (chr8p, chr9, chr16p), age-related maternal DNM clusters, and long-range (up to 40 kb) maternal crossover-proximal DNM elevation. Neither reported localized kilobase-scale maternal 3–4-bp duplication hotspots.
* **Porubsky et al. (2025)**, *"Human de novo mutation rates from a four-generation pedigree reference"*, *Nature* (`10.1038/s41586-025-08922-2`, PMID: `40269156`, PMCID: `PMC12240836`):
  * Full-text audit confirms **0 mentions** of `oocyte`, `topoisomerase`, or `TOP2`. Found 81.4% of germline small DNMs, 75% of de novo tandem-repeat alleles, and 68% (28/41) of de novo SVs were paternal, with no report of maternal 3–4-bp duplication hotspots.

---

## Specific Investigation 2: Public & Controlled-Access Human Trio DNM Datasets for Replication

**None** of the other major human trio DNM studies have reported maternal bias of 3–4-bp duplications in hotspots. Below is a concrete inventory of external cohorts that **could be used to replicate** Conjecture #152 (both hotspot enrichment and maternal parent-of-origin bias):

| Cohort / Study | Citation (DOI / PMCID) | Scale & Sequencing | Indel & Phasing Availability | Access & Suitability for Replication |
| :--- | :--- | :--- | :--- | :--- |
| **Utah CEPH 3-gen families** (Sasani et al. 2019) | *eLife* `10.7554/eLife.46922` (`PMC6759356`) | 33 three-generation families (603 individuals), Illumina WGS | ~5.9 dnIndels/genome (~2,500+ total); **>80% 3-gen phased** | **Open-access** (`github.com/quinlan-lab/ceph-dnm-manuscript`). Ultra-clean phasing; small power (~3–6 hotspot 3–4-bp dups expected), but immediately testable! |
| **Long-read autism families** (Noyes et al. 2026) | *Nat Commun* `10.1038/s41467-026-70342-1` (`PMC13102968`) | 73 children (42 families), PacBio HiFi + ONT + Illumina | ~570 dnIndels (7.8/child, median ±4 bp); **long-read phased** (3.35:1 pat:mat germline indel ratio) | **Open-access** (Supplementary Data 1). Eliminates short-read indel calling & phasing artifacts; small N. |
| **CEPH 1463 4-gen T2T** (Porubsky et al. 2025) | *Nature* `10.1038/s41586-025-08922-2` (`PMC12240836`) | 1 four-generation family (28 individuals), T2T long-read | High-accuracy phased dnIndels | **Open-access**, but too small (single family) for statistical power alone. |
| **Simons Simplex Collection (SSC)** (An et al. 2018; Turner et al. 2017) | *Science* `10.1126/science.aat6576` (`PMC6432922`); *Cell* `10.1016/j.cell.2017.08.047` | 1,902 quartets (3,804 children), 30× Illumina WGS | 255,106 DNMs (~20,000+ dnIndels) | **Partially open / SFARI Base controlled.** Unphased DNM tables (also in **denovo-db** `10.1093/nar/gkw865` & **Gene4Denovo** `10.1093/nar/gkz923`) allow immediate **enrichment** replication; phasing requires SFARI Base BAM/VCF access. |
| **Genomics England 100kGP + DDD** (Kaplanis et al. 2022) | *Nature* `10.1038/s41586-022-04712-2` (`PMC9117138`) | 13,949 WGS trios (10,126 GEL + 3,823 DDD) | Median 5 dnIndels/child (~70,000+ dnIndels), **read-backed phased** | **Controlled-access** (GEL Research Environment; DDD via EGA `EGAD00001008497`). **Highest-power non-Icelandic dataset** to decisively test maternal bias. |
| **Chinese parent-offspring WGS cohort** (Qin et al. 2026) | *Nat Med* `10.1038/s41591-026-04585-2` (`PMC13668677`) | 7,851 families (24,030 individuals), Illumina WGS | **28,032 dnIndels**; **9,378 phased** (7,083 pat, 2,295 mat) | **Controlled-access** (NGDC `GVM001081`). Ideal East Asian replication cohort for both enrichment and maternal bias. |
| **MSSNG & SPARK WGS** (Trost et al. 2022; Ng et al. 2022) | *Cell* `10.1016/j.cell.2022.10.009` (`PMC10726699`) | MSSNG: 11,312 WGS individuals; SPARK: large WES + WGS subset | Thousands of blood-derived WGS dnIndels | **Controlled-access** (MSSNG portal / SFARI Base). Requires phasing pipeline on BAMs/VCFs. |
| **1000 Genomes Project 602 trios** (Byrska-Bishop et al. 2022) | *Cell* `10.1016/j.cell.2022.08.004` (`PMC9439720`) | 602 trios, 30× Illumina WGS | Fully open CRAMs/VCFs | **Open-access, NOT recommended** without extreme caution: derived from lymphoblastoid cell lines (LCLs) carrying heavy cell-line somatic mutation artifacts (**Ng et al. 2022**, *Hum Mutat* `10.1002/humu.24455`). |
| **GoNL / Inova / TOPMed trios** (Francioli 2015; Wong 2016; Goldmann 2016; Kessler 2020) | `10.1038/ng.3292`; `10.1038/ncomms10486`; `10.1038/ng.3597`; `10.1073/pnas.1902766117` | 250 / 693 / 816 / 1,465 trios | Released callsets are **SNV-only** (not genome-wide phased dnIndels) | **Not directly usable** for 3–4-bp duplication replication from published tables. |

---

## Key Takeaways for the Verification Team
1. **Novelty is solid:** Conjecture #152 is **not** a rediscovery of Palsson et al. (2025), earlier deCODE papers, Reijns et al. (2022), Boot et al. (2022), Hinch et al. (2023), Uusküla-Reimand et al. (2025), or Wyman et al. (2026).
2. **Two high-value literature-driven checks for our empirical analysts:**
   * **Check overlap with PRDM9/DMC1 meiotic recombination hotspots (Hinch et al. 2023, *Science*):** Hinch et al. established that autosomal meiotic DSB hotspots have strong insertion-biased indel enrichment that reverses on the X chromosome. Verifying that Conjecture #152's 2,785 hotspots are distinct from DMC1/PRDM9 hotspots will cleanly separate this phenomenon from programmed meiotic recombination mutagenesis.
   * **Immediate external replication:** **Sasani et al. (2019)** (Utah CEPH 3-gen GitHub DNM table) and **Noyes et al. (2026)** (long-read Supplementary Data 1) are open-access and phased, while **An et al. (2018)** / **denovo-db** / **Gene4Denovo** allow immediate large-scale replication of hotspot enrichment in unphased non-Icelandic WGS cohorts.
