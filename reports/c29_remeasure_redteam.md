# Independent Re-Measurement & Adversarial Red-Team Audit of Conjecture #29

**Target Conjecture:** *Conjecture #29 — "Viral tRNAs with two anticodon-like loops may read 8–16 nucleotides as a single codon"* ([conjecture_29.md](../data/conjectures/conjecture_29.md))  
**Roles:** Specialist Re-Measurer + Adversarial Red Team (Supplementary Fig. 7j Verification Protocol)  
**Reproducible Script & Cached Outputs:**
- Primary verification & red-team suite: [c29_verify.py](../scripts/c29_verify.py)
- Structured numerical results: [c29_results.json](../data/c29/c29_results.json)
- Extracted live Logan S3 viral contigs & ENA metadata cache: `data/c29/` (`named_contigs.fa`, `err17500359_hits.fa`, `ERR3281027_viral.fa`, `SRR12852557_ms.fa`, `SRR12852574_ms.fa`, `ena_metadata.json`)

---

## Executive Verdict

| Claim Pillar | Independent Live Re-Measurement | Adversarial Red-Team Verdict |
|---|---|---|
| **Dataset Provenance & Raw Reads (`dat1`–`dat4`, `ev-reads`)** | **VERIFIED.** All 22 core SRA/ENA accessions resolved via ENA Portal API. Confirmed `PRJNA1475440` (`SRR39021947`, `SRR39021949`–`53`, `SRR39021956`) and `PRJNA1137933` (`SRR29948366`) are metagenomic viromes mislabeled as `RNA-Seq` (live stream of 1,960,727 `SRR39021949_1` reads: `mean_len = 151.0 bp`, `GC = 48.5%`, `polyA10 = 0.086%`). Live stream of 2.64M reads from WGA library `ERR17500359` confirms exact `9-nt TAGCCCGTA` spanning read (1 spanning + 19 partial flanks; `0` ordinary-codon reads). | **NO MISLABELING EXPLOIT, BUT ZERO RNA/PROTEIN EVIDENCE.** Because `SRR39021949` and `SRR29948366` are DNA viromes (not true transcriptomes), there is **zero direct RNA-seq or proteomics proof** in any cited dataset that these inserts survive into mature mRNA or are decoded as a single amino acid rather than read through, bypassed, or post-transcriptionally processed. |
| **Sequence, Reading Frame, Hotspot & tRNA Structure (`ev-sites`, `ev-fifteen`, `ev-loops`)** | **STRONGLY CONFIRMED — PLUS MAJOR INDEPENDENT DISCOVERY.** Live extraction from Logan S3 of **4 complete linked viral contigs** (`ERR3281027_59508`, `SRR29948366_660856`, `ERR17500359_987`, `SRR35384741_214819`) + 7 uninterrupted capsid homologs confirms exact 8-nt (`CGGUGACG`, frameshifting, `mod 3 = 2`) and 9-nt (`UAACCCGUU`, `UAGCCCGUU`, `UAGCCCGUA`, in-frame with internal stop, `mod 3 = 0`) inserts linked 141–1,158 bp away to 98–104 nt viral tRNAs with 7/7 acceptor stems, 5/5 T-stems, and a **29–32 nt expanded variable arm (Loop 2)** showing exact Watson-Crick covariation (`AACG` $\leftrightarrow$ `CGUU` vs. `UACG` $\leftrightarrow$ `CGUA` vs. `CGUC` $\leftrightarrow$ `GACG`). **NEW FINDING (not in conjecture):** Aminoacyl-tRNA synthetase identity elements match the replaced residue **4/4 times** (`G3:U70`+`A73` AlaRS for `Ala`-replacing `ERR3281027_59508` & `SRR29948366_660856`; **`G-1:C73` HisRS** without `G3:U70` for `His`-replacing `ERR17500359_987`; canonical `C35`+`A73` ArgRS for `Arg`-replacing `SRR35384741_214819`). | **ATTACK 1 (ARCHAEAL BHB INTRON) FAILS; BUT HOST & FOLD CAVEATS EMERGE.** (1) None of the 4 viral tRNAs has a canonical 10/10 `hBHBh'` intron, and their max relaxed BHB scores (8/10–9/10) are indistinguishable from shuffled RNA ($P = 0.466\text{–}0.918$, 500 shuffles). (2) mRNA around inserts is weak/unstructured ($-0.064$ to $-0.129$ kcal/mol/nt), ruling out T4-like hyperstable bypass hairpins, and simulated 1–39 nt mRNA splicing fails to restore `Ala`/`His` in 2/2 tested capsid 9-nt sites (0 solutions), though 5-nt/6-nt excision *does* restore `Arg` in `SRR35384741_214819` and `Val` in `SRR29948366_660856`. (3) **Folding caveat:** In unconstrained Turner-2004 MFE, `G` of Loop 2 (`AACG`/`UACG`) is base-paired in 3/3 9-nt tRNAs (and `ERR17500359_987`'s variable region wraps around the T-arm rather than forming an independent hairpin). (4) **Host caveat:** Genome-encoded `G-1:C73` (`ERR17500359_987`, isolated from a *Desulfamplus* bacterial WGA library) is a classic **bacterial** `tRNA-His` hallmark, challenging the blanket "probable archaeal viruses" label. |
| **Mechanism: Simultaneous Two-Loop Single Codon vs. Alternatives (Attack 2)** | **PHYSICAL GEOMETRY REFUTES SIMULTANEOUS TWO-LOOP PAIRING FOR 8–9 NT INSERTS.** In `ERR3281027_59508`, `SRR29948366_660856`, and `ERR17500359_987`, Loop 1 pairs bases 1–5 (`UAGCC`/`UAACC`) and Loop 2 pairs bases 6–9 (`CGUU`/`CGUA`), leaving **0 unpaired bases** between them (maximum covalent P–P linker span **6.5 Å**). | **MAJOR MECHANISTIC VULNERABILITY.** Because Loop 2 sits in the **Type II variable arm** (~45–58 Å from the anticodon loop in folded L-shaped tRNAs, PDB `1SER`), simultaneous dual-loop binding as schematized in Fig. 1a is **sterically impossible** for 8–9 nt inserts. Furthermore, all four capsid insert lineages (8-, 9-, 15-, plus a 35-nt frameshift in `ERR3281027_2277020`) cluster inside the exact same **7-aa hydrophilic surface loop** (`WDNA-T-R-A-N-R-I-P-H-EDIA`, mean Kyte-Doolittle $-1.156$, 56.2% polar/charged), which is both a plausible homing-endonuclease target AND structurally tolerant of 2-aa readthrough insertions (`X-P-V`) or sequential double-stepping/bypassing. |
| **Statistical Rigor, Covariation Power & Multiple Testing (`ev-loops`, `ev-fifteen`, Attack 3)** | **ALL CLAIMED P-VALUES REPRODUCED EXACTLY**, exposing extreme small-$N$ fragility: `GGCUA` loop count $P = 1/816 = 0.001225$ (claimed `0.001`); sister linkage 9/55 vs 0/35 two-sided Fisher $P = 0.0109$ (one-sided $0.0090$, claimed `0.01`); preceding-U 5-nt ($P = 2.31 \times 10^{-10}$) vs 9-nt ($P = 0.284$, Fisher difference $P = 4.82 \times 10^{-5}$). | **FOUR SEVERE STATISTICAL RED-TEAM HITS:** (1) **Reverse-engineered 5-lineage permutation partition:** Claimed $P = 0.03$ (`1/30 = 0.0333`) and $P = 0.20$ ignoring last base (`1/5`) prove the 5 lineages have exact multiplicity `(2,2,1)` and `(4,1)` — i.e., **4 of the 5 lineages share the exact same 3'-end core (`CG-`)**, leaving **only 1 non-redundant core contrast** ($P = 0.20$, null)! (2) **Pre-specified out-of-sample test FAILED:** only **1 of 6** (`16.7%`, 95% CI `0.4%–64.1%`) pre-specified insert–tRNA predictions was found, and 10-nt/11-nt inserts showed null co-occurrence. (3) **Pipeline selection asymmetry & manual curation:** Single-loop Arg tRNAs were filtered out while two-loop Arg tRNAs were kept; 8/47 contigs (including 3/9 long-insert lineages) required manual assignment; signal collapsed to chance under looser tRNA prediction. (4) **Null match probability:** Scanning a 9–12 nt Loop 2 for a 3-nt core (4-nt ignoring last base) hits by chance with $p = 0.103\text{–}0.149$ (WC only) or $0.305\text{–}0.390$ (with G:U wobble), giving $4.7\text{–}6.2$ expected hits out of 7 across 10–20 unlinked tRNAs. |

**Bottom Line:** The **genomic phenomenon itself is unmistakably real and biologically extraordinary** — our independent live extraction of four complete viral contigs from Logan S3 confirms genuine, read-supported 8-nt frameshifting and 9-nt stop-containing structural-gene inserts linked to bona fide viral tRNAs with 29–32 nt expanded variable arms (Loop 2), **zero archaeal BHB intron signature**, exact single-base Loop 2 $\leftrightarrow$ insert covariation (`CGUU`/`AACG` vs `CGUA`/`UACG` vs `GACG`/`CGUC`), and an unreported **4/4 match between synthetase identity elements (`G3:U70` AlaRS, `G-1:C73` HisRS, `C35` ArgRS) and the exact amino acid replaced in homologs**. However, the **specific mechanistic claim** — that a single tRNA simultaneously reads 8–16 nucleotides as one giant codon via dual-loop pairing — is **unproven and geometrically implausible in its simultaneous Fig. 1a form** (0-nt / 6.5 Å linker vs 45–58 Å inter-loop distance), rests on **minimal non-redundant statistical power** (`(4,1)` core multiplicity giving $P = 0.20$ ignoring the last base; `1/6` pre-specified prediction success; manual curation of 3/9 long-insert lineages; no RNA/proteomics proof), and remains open to **sequential two-step/tRNA-mimic translocation, factor-assisted bypassing, or RNA-guided processing**.

---

## Module 1: Live Dataset Provenance & Raw Read Verification (`dat1`–`dat4`, `ev-reads`)

Querying the ENA Portal API (`read_run` and `study`) and NCBI BioProject across all 22 core SRA/ENA runs cited in `dat1`, `dat2`, `dat4`, and `ev-fifteen` (`data/c29/ena_metadata.json`):

1. **Confirmation of SRA Library-Strategy Mislabeling (`SRR39021949` & `SRR29948366`):**
   - `SRR39021947`, `SRR39021949`–`SRR39021953`, and `SRR39021956` (`PRJNA1475440`, 32.5M–38.9M reads/run) are deposited with `library_strategy = RNA-Seq`, `library_source = METAGENOMIC`, yet `PRJNA1475440` is explicitly titled *"Comparative viromics of riverbank filtration and drinking water treatment systems"* describing *"metagenomic sequencing data generated to investigate viral community dynamics"*.
   - Live streaming of **1,960,727 reads** directly from ENA `SRR39021949_1.fastq.gz` verified shotgun viral DNA characteristics: `mean_len = 151.0 bp`, `GC = 48.5%`, and `polyA10 = 43 / 50,000` (**`0.086%`**). Similarly, `SRR29948366` (`PRJNA1137933`, 50.98M reads) is deposited as `RNA-Seq` under *"Freshwater viral metagenomic analysis"*.
   - **Red-Team Consequence:** While this confirms Conjecture #29's candid `dat2` caveat, it also means **zero cited datasets provide metatranscriptomic RNA confirmation** of whether the 8–16 nt inserts persist unspliced in mature viral mRNAs (and `ev-reads` mentions scanning ">300 freshwater RNA runs" without reporting a single RNA read covering any insert!).
2. **Whole-Genome-Amplified Bacterial Library (`ERR17500359`):**
   - `ERR17500359` (`PRJEB112502`, 22.56M read pairs, `Desulfamplus sp.`, Lake Esparron / Lake Pavin magnetotactic *Desulfobacterales* WGA library) was downloaded directly from Logan S3 (`10.1 MB` compressed). Scanning all contigs recovered **15** homologous motif hits, including the complete **5,715-bp** linked viral contig **`ERR17500359_987`** (`ka:f:9.601`).
   - Live streaming of a **2,638,373-read** slice of raw `ERR17500359` R1+R2 FASTQ reads directly from ENA confirmed exact raw-read support for the `9-nt` capsid insert `TAGCCCGTA` (**1 full spanning read + 19 partial-flank reads; 0 ordinary-codon or other-length reads**), ruling out a Logan assembly artifact at this locus.
3. **Logan S3 Extraction of All Three Explicitly Named Contigs (`ev-loops`):**
   - Streamed directly from `https://logan-pub.s3.amazonaws.com/c/<ACC>/<ACC>.contigs.fa.zst`:
     - `ERR3281027_59508` (`PRJEB32173`, Saudi Arabia groundwater recharge): **4,117 bp**, `ka:f:10.837`.
     - `SRR29948366_660856` (`PRJNA1137933`, freshwater virome): **1,051 bp**, `ka:f:9.496`.
     - `SRR35384741_214819` (`PRJNA1316352`, Lake Matano 105m, Indonesia): **10,930 bp**, `ka:f:17.388`.
   - `SRR39021949` returns HTTP 404 on Logan S3, confirming `ev-fifteen`'s statement that `SRR39021949_175216` was newly assembled outside Logan.

---

## Module 2: Live Primary-Data Re-Measurement of Sequences, Reading Frames, Hotspot Conservation & Stop Usage (`ev-sites`, `ev-fifteen`)

### 2.1 Exact Characterization of Four Complete Linked Viral Contigs

| Contig (Dataset) | Length & Strand | Structural Gene (tRNA Distance) | Exact Insert (RNA) | Len (`mod 3`) | If Readthrough (3 aa) | Replaced AA in Homologs | Prev Codon (`U` before?) | Hopping `prev[:2]` Recur? | Direct Repeats ($\ge 4$ bp)? |
|---|---|---|---|---:|---|---|---|---|---|
| **`ERR3281027_59508`** (`PRJEB32173`) | 4,117 bp (`-`) | Capsid 289 aa (1,144 bp) | **`UAACCCGUU`** | 9 (`0`) | `* P V` | **`Ala (A)`** | `CGG` (No) | None (`0`) | None (`0`) |
| **`SRR29948366_660856`** (`PRJNA1137933`) | 1,051 bp (`+`) | Decoration 141 aa (141 bp) | **`UAGCCCGUU`** | 9 (`0`) | `* P V` | **`Ala/Val (A/V)`** | `TTT` (**Yes**) | None (`0`) | None (`0`) |
| **`ERR17500359_987`** (`PRJEB112502`) | 5,715 bp (`+`) | Capsid 289 aa (1,142 bp) | **`UAGCCCGUA`** | 9 (`0`) | `* P V` | **`His (H)`** | `CCC` (No) | **`CCC` at +3** *(not +6)* | None (`0`) |
| **`SRR35384741_214819`** (`PRJNA1316352`) | 10,930 bp (`-`) | Capsid 289 aa (1,158 bp) | **`CGGUGACG`** | 8 (`2`) | `R *` *(+2 FS)* | **`Arg (R)`** | `AAC` (No) | None (`0`) | None (`0`) |

Key independent verifications from these four live contigs:
1. **Reading-frame mechanics (`length mod 3`):**
   - **`SRR35384741_214819`** (`8 nt`, `mod 3 = 2`, `CGGUGACG`) genuinely causes a **+2 frameshift** between the N-terminal half of the 289-aa capsid (`frame 0`: `...TSATWDNATRAN`) and the C-terminal half (`frame 2`: `IPHEDIAEAVSIIMG...AVCLITNTQA*`). Ordinary triplet translation hits an immediate in-frame `TGA` stop codon (`CGG-TGA-CG`), proving the ribosome **cannot** produce full-length capsid protein by simple triplet readthrough; it *must* shift frame by $+5$ nt (or $-1$ nt across two steps) or excise 5 nt.
   - By contrast, all three **9-nt inserts** (`UAACCCGUU`, `UAGCCCGUU`, `UAGCCCGUA`) are **`mod 3 = 0` (in-frame)** and encode **`* P V`**. Thus, unlike the 8-nt frameshift, ordinary stop-codon readthrough *would* preserve the downstream reading frame while inserting 2 extra residues (`X-P-V` instead of 1 residue `A`/`H`).
2. **Independent Homolog Alignment & Hotspot Clustering Discovery:**
   - Extracting **7 uninterrupted capsid homologs** directly from Logan S3 (`ERR3281027_993`, `_916146`, `_1092938`, `_2696674`, `_369845`, `SRR12852574_653824`, `SRR12852557_764227`) confirms **0/7** carry extra residues anywhere across the 16-aa conserved motif **`WDNATRANRIPHEDIA`** (`H` conserved in 6/7, `Q` in 1/7; `A` in 6/7, `S` in 1/7; `R1` and `R2` in 7/7):
     ```text
     ERR3281027_993     (unint): ATSINTLATSAA WDNAT R A N R I P H EDIA EAVSLCTD
     SRR12852574_653824 (unint): ASLINTLAAAAT WNNAT R A N R I P H EDIA EAVSTTMD
     SRR39021949_175216 (15nt*):              WDNA  T [15nt:UAG...] A N R I P ... (ev-fifteen: Thr-Arg-Ala)
     ERR3281027_59508   (9nt)  :    IDSLAVAAT WDNAT R [*PV:UAACCCGUU] N R I P H EDIA EAVSVLTD
     SRR35384741_214819 (8nt)  :    IYTLATSAT WDNAT R A N [8nt:CGGUGACG] I P H EDIA EAVSIIMG
     ERR17500359_987    (9nt)  :    INTLATSAA WDNAT R A N R L P [*PV:UAGCCCGUA] EDIA EAGSKCSE
     ERR3281027_2277020 (35nt) :    IYSLATSAT WDNAT R A N R I P [35nt:CAATTTTG...GGGATT] EDIA EAVSLIAE
     ```
   - **Red-Team Hotspot Observation:** Remarkably, **five independent insertion events** (8-nt, two 9-nt, the flagship 15-nt `Thr-Arg-Ala` site, and even a **35-nt** frameshifting insertion in `ERR3281027_2277020`) all cluster inside the exact same **7-residue span (`T-R-A-N-R-I-P-H`)**. Biophysically, `WDNATRANRIPHEDIA` has a mean Kyte-Doolittle hydropathy of **`-1.156`** (**9/16 = 56.2% polar/charged** residues), characteristic of a **solvent-exposed surface loop** — which is simultaneously (a) a classic conserved DNA recognition target for a mobile homing endonuclease (consistent with `questions` #2), and (b) structurally the region of a capsid fold most likely to tolerate a 2-aa insertion (`X-P-V`) from ordinary stop-codon readthrough without fatal misfolding!
3. **Real Gene-End Stop Codon Audit (Testing Global Stop-Codon Reassignment):**
   - Across all ORFs $\ge 90$ aa on the coding strand of `ERR3281027_59508` (whose insert begins with `TAA`) and `ERR17500359_987` (whose insert begins with `TAG`):
     - In `ERR3281027_59508`: the 360-aa upstream viral gene terminates at **`TAA`** (`GAGGAA [TAA] ATATGG`, *not* followed by `CCCGTT`), while the 141-aa decoration and 289-aa capsid genes terminate at `TAG`.
     - In `ERR17500359_987`: the 368-aa upstream viral gene terminates at **`TAG`** (`ATAACT [TAG] GAGTTG`, *not* followed by `CCCGTA`), while decoration terminates at `TAA` and capsid at `TGA`.
   - **Implication:** Neither virus has globally reassigned `UAA` or `UAG` across its genome. Standard 3-nt stop-codon suppression would cause toxic readthrough of genuine gene termini — **supporting** context-dependent decoding (`UAGCC`/`UAACC`), though note that a **5-nt Loop-1 suppressor alone** (without Loop 2) already distinguishes `UAGCC`/`UAACC` from all normal gene-end stops (`TAA-ATA`, `TAG-GAG`).

---

## Module 3: Exact tRNA Secondary Structure (Turner-2004 MFE), Synthetase Identity Elements & Covariation Audit (`ev-loops`)

### 3.1 Exact Structural Decomposition & Unconstrained Turner-2004 MFE Folds

| Contig (Insert) | tRNA Len | Acceptor Stem (`5'`/`3'`, N73) | T-Arm (5-bp Stem + 7-nt Loop) | Synthetase Identity Element | Replaced AA | Global MFE (kcal/mol) | Loop 1 Match & MFE State | Loop 2 Match & MFE State |
|---|---:|---|---|---|---|---:|---|---|
| **`ERR3281027_59508`** (`UAACCCGUU`) | 103 nt | `GGGCCUU`/`AAGGUCC`, `A73` (**7/7**) | `GCGGG(UUCAACU)CCCGC` (**5/5**) | **`G3:U70` + `A73` (AlaRS)** | **`Ala`** | **$-43.20$** | `GGUUA` **5/5** (`.....`, 5/5 free) | `AACG` **4/4** (`...)`, 3/4 free) |
| **`SRR29948366_660856`** (`UAGCCCGUU`) | 102 nt | `GGGCCUU`/`AAGGUCC`, `A73` (**7/7**) | `GCGGG(UUCGACU)CCCGC` (**5/5**) | **`G3:U70` + `A73` (AlaRS)** | **`Ala/Val`** | **$-32.40$** | `GGCUA` **5/5** (`....)`, 4/5 free) | `AACG` **4/4** (`...)`, 3/4 free) |
| **`ERR17500359_987`** (`UAGCCCGUA`) | 104 nt *(105 w/ `G-1`)* | `GUGAGUG`/`CACUCAC`, `C73` (**7/7**) | `GCGGG(UUCGAUU)CCCGC` (**5/5**) | **`G-1:C73` (HisRS)**, *no `G3:U70`* | **`His`** | **$-31.60$** *($-34.90$ w/ `G-1`)* | `GGCUA` **5/5** (`....)`, 4/5 free) | `UACG` **4/4** (`...(`, 3/4 free) |
| **`SRR35384741_214819`** (`CGGUGACG`) | 98 nt | `GUGCUUG`/`CAAGCAC`, `A73` (**7/7**) | `CCGGG(UUCGACU)CCCGG` (**5/5**) | **`C35` (`CU[CCG]AA`) + `A73` (ArgRS)** | **`Arg`** | **$-25.50$** | `CCG` **3/3** (`...`, 3/3 free) | `CGUC` **4/4** (`....`, 4/4 free) |

Exact unconstrained Turner-2004 MFE dot-bracket structures:
```text
ERR3281027_59508 (103 nt, -43.20 kcal/mol):
GGGCCUUCCGUCGGAACGGACUCGGAAUCUGGUUAAAUUCCGGGCACGCCCCGCGGGGUUAACGACCCGGCGCGGGUUGCGGGUUCAACUCCCGCAAGGUCCA
(((((((((((....)))))((((((((........))))))))...(((((((.(((((...))))).))).))))((((((.......)))))))))))).
[ACC5'][D-ARM      ][   LOOP 1 (8nt:GGUUA)  ]  [      LOOP 2 (29nt var arm)  ][     T-ARM     ][ACC3']A

SRR29948366_660856 (102 nt, -32.40 kcal/mol):
GGGCCUUCUCACGGAUGAGACCAGACAUUUGGCUAGAUGUCCGGCAAGCUCCUUUGGGUUAACGACCUGUUGGGGUUGCGGGUUCGACUCCCGCAAGGUCCA
(((((((((((....)))))((.(((((((....))))))).))...(((((..((((((...))))))..)))))((((((.......)))))))))))).

ERR17500359_987 (105 nt with G-1:C73, -34.90 kcal/mol):
GGUGAGUGCGUCAAAUGGAAGACUCGACCGAAUUGGCUAGUUUGGUCGGAUCAAUAGUGAGUUUACGACCUGCUAUUGCUGCGGGUUCGAUUCCCGCCACUCACC
((((((((((..........((.(((((((((((....))))))))))).))......(((((...(((((((.......))))))).))))).)).))))))))

SRR35384741_214819 (98 nt, -25.50 kcal/mol):
GUGCUUGUGGCACGGAACUGCCGCCAUGCACUCCGAAUGUGUGGGUUGUAUUUGCUUCGUCAGCGAUACUACACCGGGUUCGACUCCCGGCAAGCACA
((((((((((((......)))))(((((((.......)))))))((.(((((.(((.....)))))))).)).(((((.......)))))))))))).
[ACC5'][   D-ARM      ][ LOOP 1:CUCCGAA 7nt][  LOOP 2: UCGUC 5nt!       ][    T-ARM      ][ACC3']A
```

### 3.2 Two Major Independent Findings (One Pro-Conjecture, Two Red-Team Caveats)

1. **PRO-CONJECTURE DISCOVERY (Unreported in Conjecture #29): 4/4 Concordance of Aminoacyl-tRNA Synthetase Identity Elements!**
   - Conjecture #29 leaves the encoded amino acid unidentified (Fig. 1a: *"may add one unidentified amino acid"*). Yet our exact acceptor-stem reconstruction reveals that **all four viral two-looped tRNAs carry the exact canonical synthetase identity element for the amino acid replaced by their linked insert**:
     - `ERR3281027_59508` (replaces `Ala`) and `SRR29948366_660856` (replaces `Ala/Val`) both carry the universal **alanyl-tRNA synthetase (`AlaRS`) `G3:U70` wobble pair + `A73`**.
     - `ERR17500359_987` (replaces `His` at `WDNATRANRLP[H]EDIAEA`) **loses `G3:U70`** (`G3:C70`) and instead acquires **`G-1:C73`** (extending the acceptor stem to 8 bp, stabilizing the MFE by **$-3.30$ kcal/mol** from $-31.60$ to $-34.90$ kcal/mol) — the universal **histidyl-tRNA synthetase (`HisRS`)** identity element!
     - `SRR35384741_214819` (replaces `Arg`) carries a textbook 7-nt anticodon loop `32-C-U-[C-C-G]-A-A-38` (`C35` + `A73` **ArgRS** identity determinants).
   - **AND** across the three homologous 9-nt tRNAs, a **single-nucleotide covariation** occurs in Loop 1 (`UAA` $\leftrightarrow$ `GGUUA` vs `UAG` $\leftrightarrow$ `GGCUA`) AND a **single-nucleotide covariation** occurs at position 9 of the insert $\leftrightarrow$ Loop 2 (`CGUU` $\leftrightarrow$ `UU`**`A`**`ACGACC` in `ERR3281027_59508` & `SRR29948366_660856` vs `CGUA` $\leftrightarrow$ `UU`**`U`**`ACGACC` in `ERR17500359_987`). This is genuine molecular signal that is very difficult to explain as pure sequencing/assembly noise.
2. **RED-TEAM CAVEAT 1 — Taxonomic Host Challenge (`G-1:C73` in a Bacterial WGA Library):**
   - Genome-encoded **`G-1:C73`** in `tRNA-His` is a signature of **bacterial** `HisRS` systems (most Archaea and Eukarya lack encoded `G-1` and add it post-transcriptionally via `Thg1` opposite `A73` or `C73`), and `ERR17500359` itself is a single-cell/WGA library of the magnetotactic bacterium *Desulfamplus* sp. (`PRJEB112502`). This challenges the conjecture's blanket characterization of these viruses as *"probable archaeal viruses"* (at minimum, bacterial hosts or cross-domain phage lineages must be considered).
3. **RED-TEAM CAVEAT 2 — Unconstrained MFE Zipping & Non-Canonical Folding of Loop 2:**
   - Only `SRR35384741_214819` (8-nt) leaves both Loop 1 (`CCG`, 3/3) and Loop 2 (`CGUC`, 4/4) 100% unpaired in its unconstrained global MFE.
   - In `ERR3281027_59508` and `SRR29948366_660856`, Loop 2 (`GGGUUAACGACC`) zips its `G` into a tight **3-nt hairpin `AAC`** (`(((((...)))))`), leaving `AACG` `3/4` unpaired; in `ERR17500359_987`, the unconstrained MFE folds the variable region (`CGACC`) **around the T-arm** (`(((((...(((((((.......))))))).)))))`) with no canonical D-arm stem. Thus, an open 8–12 nt Loop 2 is not always the lowest-free-energy state in naked RNA without ribosomal/protein stabilization.

---

## Module 4: Adversarial Red-Team Attack 1 — Archaeal BHB Intron & mRNA Splicing Audit

### 4.1 Explicit Archaeal BHB (`hBHBh'`) Intron Test on All Four Viral Two-Looped tRNAs

We scanned every candidate cleavage pair `(cut5, cut3)` excising 15–47 nt (yielding a canonical 68–82 nt mature single-loop tRNA) under both canonical archaeal `37/38` (`Pol2`) and mirror (`Pol1`) `hBHBh'` geometries (`4-bp` central helix $H$ flanked by two `3-nt` bulges and `3-bp` outer helices $h, h'$, max score = `10/10`), benchmarked against **500 mononucleotide-shuffled controls** per tRNA:

| Viral Two-Looped tRNA | Len (nt) | Canonical 10/10 `hBHBh'`? | Max Relaxed BHB Score | Relaxed Hits ($H=4, h\ge2, h'\ge2$) | Shuffled Null $P(\ge \text{obs})$ ($N=500$) | Shuffled Null $P(=10/10)$ |
|---|---:|---|---:|---:|---:|---:|
| `ERR3281027_59508` | 103 | **NO (0)** | 9/10 | 5 | **0.466** | 0.052 |
| `SRR29948366_660856` | 102 | **NO (0)** | 9/10 | 6 | **0.594** | 0.088 |
| `ERR17500359_987` | 104 | **NO (0)** | 8/10 | 5 | **0.918** | 0.102 |
| `SRR35384741_214819` | 98 | **NO (0)** | 9/10 | 5 | **0.466** | 0.062 |

- **Verdict on Attack 1A (tRNA BHB Intron):** **REFUTED.** Zero viral tRNAs contain a canonical 10/10 archaeal `hBHBh'` motif, and their best relaxed BHB scores occur in **47%–92%** of random shuffled RNAs of the same length and composition. Moreover, Loop 2 sits strictly in the **Type II variable arm** (between the anticodon arm and T-arm), and its conserved nucleotides (`UUAACGACC`/`UUUACGACC`) form a stem-loop rather than conserved splice-site bulges.

### 4.2 Simulated mRNA Splicing (1–39 nt) & mRNA Secondary Structure Around the Inserts

| Contig (Insert) | Target Restored Motif | Simulated 1–39 nt Excisions Restoring Target | mRNA Window ($\pm 25$ nt) MFE | MFE per nt | Insert Bases Paired |
|---|---|---|---:|---:|---:|
| `ERR3281027_59508` (`UAACCCGUU`) | `WDNATR`+**`A`**+`NRIPHE` | **0 solutions** | $-4.60$ kcal/mol | $-0.078$ | 6/9 |
| `ERR17500359_987` (`UAGCCCGUA`) | `RANRLP`+**`H`**+`EDIAEA` | **0 solutions** | $-3.78$ kcal/mol | $-0.064$ | 4/9 |
| `SRR29948366_660856` (`UAGCCCGUU`) | `MANEARVF`+**`A`**+`EGAAHA` | **0 solutions** for `Ala`; **2 solutions** (`del=6`: `TTAGCC` or `TAGCCC`) for **`Val`** | $-5.30$ kcal/mol | $-0.090$ | 8/9 |
| `SRR35384741_214819` (`CGGUGACG`) | `WDNATRAN`+**`R`**+`IPHEDI` | **2 solutions** (`del=5`: `GTGAC` or `TGACG`) for **`Arg`** | $-7.50$ kcal/mol | $-0.129$ | 7/8 |

- **Verdict on Attack 1B (mRNA Splicing & mRNA Structure):**
  - Confirming Conjecture #29's logic on `ERR3281027_59508` (`Ala`) and `ERR17500359_987` (`His`), **no single 1–39 nt excision** can restore the homologous `Ala` or `His` codon — ruling out standard cis-splicing at those 9-nt sites (since `UAACCCGUU` contains no `GC` dinucleotide and `UAGCCCGUA` contains no `CA` dinucleotide).
  - **Nuance:** Splicing *is* sequence-feasible for `SRR35384741_214819` (`5-nt` excision leaves `CGG` = `Arg`) and for `SRR29948366_660856` if its ancestral residue was `Val` (as in `ERR3281027_59508`'s `MADEARVF[V]EGAD`) rather than `Ala` (as in `ERR17500359_987`'s `MANEARVF[A]EGPD`).
  - All four mRNA windows fold very weakly ($-3.78$ to $-7.50$ kcal/mol over 58–59 nt; $-0.064$ to $-0.129$ kcal/mol/nt), showing **no T4 gene 60-like hyperstable bypass hairpin** ($\sim -20$ kcal/mol) and **no conserved mRNA BHB motif**.

---

## Module 5: Adversarial Red-Team Attack 2 — Ribosomal Decoding-Center Geometry & Alternative Mechanisms

| Insert Length (`mod 3`) | A-form Span ($2.8$ Å/nt) | Extended ssRNA Span ($6.5$ Å/nt) | Unpaired Middle Bases (if `5+4` bp paired) | Max Covalent Linker Span Between Loop 1 & Loop 2 | Simultaneous Pairing in L-Shaped Type II tRNA (~45–58 Å Inter-Loop Distance)? |
|---:|---:|---:|---:|---:|---|
| 5 nt (`2`) | 11.2 Å | 26.0 Å | 0 nt | 6.5 Å | N/A (1-loop tRNA) |
| **8 nt (`2`)** | 19.6 Å | 45.5 Å | **0 nt** *(1 nt if 3+4)* | **6.5 Å** *(13.0 Å)* | **STERICALLY IMPOSSIBLE** |
| **9 nt (`0`)** | 22.4 Å | 52.0 Å | **0 nt** | **6.5 Å** | **STERICALLY IMPOSSIBLE** |
| 10 nt (`1`) | 25.2 Å | 58.5 Å | 1 nt | 13.0 Å | **STERICALLY IMPOSSIBLE** |
| 11 nt (`2`) | 28.0 Å | 65.0 Å | 2 nt | 19.5 Å | **IMPLAUSIBLE** (requires full tRNA unfolding) |
| 15 nt (`0`) | 39.2 Å | 91.0 Å | 6 nt | 45.5 Å | Marginal even at 100% stretched ssRNA |
| 16 nt (`1`) | 42.0 Å | 97.5 Å | 7 nt | 52.0 Å | Marginal even at 100% stretched ssRNA |

1. **Fatal Geometric Contradiction of Simultaneous Dual-Loop Pairing (`Fig. 1a`) for 8–10 nt Inserts:**
   - In all three live 9-nt viral contigs (`ERR3281027_59508`, `SRR29948366_660856`, `ERR17500359_987`), Loop 1 pairs nucleotides 1–5 (`UAGCC`/`UAACC`) and Loop 2 pairs nucleotides 6–9 (`CGUU`/`CGUA`). Nucleotide 5 and nucleotide 6 are **directly covalently bonded** — their maximum possible phosphate-to-phosphate separation is **6.5 Å**.
   - In every solved Type II tRNA crystal structure (e.g., *T. thermophilus* tRNA-Ser, PDB `1SER`), the variable arm projects from the elbow/core junction **45–58 Å away** from the anticodon loop tip, separated by both the 5–7 bp anticodon stem and the 5–10 bp variable stem. Even with severe helical distortion, two distinct stem-loops cannot simultaneously base-pair to two directly adjacent halves (`5 nt | 4 nt`, 0-nt gap) of an mRNA strand inside the tightly constrained 16S rRNA decoding center (`h44`/`h18`, which accommodates a 3-nt codon spanning ~10.5 Å).
   - Notably, `ev-loops` mentions *"The tRNAs were fitted as rigid bodies to nine solved ribosome states"* yet **never reports the clash score or inter-loop distance** of those fits!
2. **More Plausible Alternative Mechanisms That Still Explain the Loop 1 / Loop 2 / Synthetase Signals:**
   - **Mechanism A — Sequential Double-Stepping / Variable-Arm tRNA Mimicry (Conjecture `questions` #1):** Loop 1 decodes the 5' end (`UAGCC`/`UAACC`/`CGG`), delivering Ala/His/Arg; upon EF-G/aEF-2 translocation, the tRNA re-orients or Loop 2 enters the decoding site sequentially (mimicking a second tRNA / CrPV-IRES-like translocation event) to pair with `CGUU`/`CGUA`/`GACG` and advance the mRNA by a second step without peptide-bond formation — effectively **tRNA-mediated programmed translational bypassing** rather than a "single giant codon."
   - **Mechanism B — Context-Specific Stop-Codon Readthrough (`*PV` = 3 aa) in 9-nt In-Frame Sites:** Cannot explain the 8-nt frameshift (`CGGUGACG`) or Loop 2 covariation (`CGUU`/`CGUA`), *unless* Loop 2 stabilizes binding to the mRNA or ribosome during readthrough; notably, the hydrophilic surface-loop hotspot (`WDNATRANRIPHEDIA`) is structurally permissive to 2-aa loop extensions.
   - **Mechanism C — Trans-Acting Guide RNA / RNA-Guided Excision (Only for 8-nt & Val-9-nt):** Excluded by our splicing simulation for `Ala` and `His` 9-nt sites unless accompanied by base editing (`C->G` / `U->C`).
   - **Check on Classical Translational Hopping (`ev-sites`):** In 3/4 live contigs (`ERR3281027_59508`, `SRR29948366_660856`, `SRR35384741_214819`), `prev_codon[:2]` never recurs inside the insert (confirming `ev-sites`'s `38/45` argument against simple T4-like identical-codon hopping). In `ERR17500359_987`, `prev_codon = CCC` *does* recur identically at offset `+3` (`CCC [TAG CCC GTA]`), though landing at `+3` would still leave `GTA` (+1 extra Val residue) rather than cleanly restoring `His`.

---

## Module 6: Adversarial Red-Team Attack 3 — Exact Statistical Audit, Permutation Partition Reverse-Engineering & Multiple-Testing Analysis

### 6.1 Exact Re-Computation of Every Claimed P-Value

| Claimed Test in Conjecture #29 | Counts / Inputs | Claimed $P$ | Re-Computed Exact $P$ | Red-Team Assessment |
|---|---|---:|---:|---|
| `ev-loops`: 2-loop tRNAs in `9/15-nt` (5/5) vs `5-nt` (0/15) | `[[5,0],[0,15]]` | *(not printed)* | $6.45 \times 10^{-5}$ | Strongly significant *if* lineages are independent & unbiasedly ascertained |
| `ev-loops`: 2-loop tRNAs in `8/9/15-nt` (9/9) vs `5-nt` (0/15) | `[[9,0],[0,15]]` | *(not printed)* | $7.65 \times 10^{-7}$ | **BIASED BY FILTER:** 1-loop Arg tRNAs were explicitly excluded! |
| `ev-loops`: 2-loop tRNAs restricted to `GGCUA` Loop 1 (3/3 vs 0/15) | `[[3,0],[0,15]]` | `0.001` | **$0.001225$** (`1/816`) | Exact match; small $N=3$ long-insert lineages |
| `ev-loops`: Loop 2 matches full 3' end in 5/5 lineages (permutation) | 5 lineages, partition `(2,2,1)` | `0.03` | **$0.0333$** (`1/30`) | **ONLY 3 distinct 3' ends** across 5 lineages! |
| `ev-loops`: Loop 2 matches 3' end ignoring last base (permutation) | 5 lineages, partition `(4,1)` | `0.20` | **$0.2000$** (`1/5`) | **NULL!** 4/5 lineages share the **exact same 3-nt core** (`CG-`)! |
| `ev-reads`: Sister-virus tRNA linkage (9/55 vs 0/35 reads) | `[[9,46],[0,35]]` | `0.01` | **$0.0109$** (2-sided) / $0.0090$ (1-sided) | Exact match; explicitly flagged as **exploratory** |
| `ev-sites`: Preceding-U avoidance before 5-nt inserts | `38/217` vs `81` exp (`37.3%`) | *(text only)* | **$2.31 \times 10^{-10}$** | Highly significant avoidance of U before 5-nt inserts |
| `ev-sites`: Preceding-U before 9-nt inserts (no avoidance) | `26/59` vs `22` exp (`37.3%`) | *(text only)* | **$0.284$** (vs 5-nt: $P = 4.82 \times 10^{-5}$) | Confirmed; *caveat*: `ev-sites` admits difference vanished in close-relative comparison |
| `ev-fifteen` / `fig`: Pre-specified out-of-sample predictions | **1 of 6** found (`16.7%`) | *(not tested)* | 95% CI **`0.4%–64.1%`** | **MAJOR FAILURE** of prospective out-of-sample validation |

### 6.2 Reverse-Engineering the `(2,2,1)` and `(4,1)` Lineage Multiplicity Trap

The single most revealing statistical audit result comes from exact permutation combinatorics on the five linked 9-/15-nt lineages (`ev-loops`):
- Permuting 5 labels with multiplicities $(m_1, \dots, m_k)$ yields exact probability $P = (\prod m_i!) / 5!$:
  - `(1,1,1,1,1)` (5 distinct ends): $P = 1/120 = 0.0083$
  - `(2,1,1,1)` (4 distinct ends): $P = 1/60 = 0.0167$
  - **`(2,2,1)` (3 distinct ends): $P = 1/30 = 0.0333$ $\longleftarrow$ Exact match to claimed `P = 0.03`!**
  - **`(4,1)` (2 distinct ends): $P = 1/5 = 0.2000$ $\longleftarrow$ Exact match to claimed `P = 0.20` (ignoring last nucleotide)!**
- **What this proves:** The five linked lineages do **not** represent five independent evolutionary matches between arbitrary Loop 2 sequences and arbitrary 3' ends. Four of the five lineages (consistent with our live contigs `ERR3281027_59508`, `SRR29948366_660856`, `ERR17500359_987`, +1 homologous 9-nt lineage) share the **exact same 3'-end core (`CG-`, specifically `CGUU` $\times 2$ and `CGUA` $\times 2$)**, leaving only **one** distinct non-redundant 3'-end core contrast (the 15-nt lineage `SRR39021949_175216`). Once the single variable last base (`U` vs `A`) is ignored, the permutation test is completely non-significant ($P = 0.20$).

### 6.3 Monte Carlo Null Probabilities & Degrees-of-Freedom Audit ($N = 50,000$ trials)

Because Conjecture #29 allows variable Loop 2 lengths (`7–12 nt`), variable insert lengths (`8–16 nt`, 9 length degrees of freedom), variable match-window offsets inside the loop, and (in exploratory tests) last-nucleotide mismatches (`4-nt` $\to$ `3-nt` core), we simulated random complementarity probabilities (`scripts/c29_verify.py`):

| Target Match Length ($k$) | Loop 2 Length ($L$) | Watson-Crick Only $P(\text{match})$ | With G:U Wobble $P(\text{match})$ |
|---:|---:|---:|---:|
| 3 bp *(4-nt ignoring last base)* | 7 nt | 0.0768 | 0.2305 |
| 3 bp *(4-nt ignoring last base)* | 9 nt | **0.1029** | **0.3048** |
| 3 bp *(4-nt ignoring last base)* | 12 nt | **0.1489** | **0.3901** |
| 4 bp *(exact 9-nt 3' end)* | 7 nt | 0.0166 | 0.0763 |
| 4 bp *(exact 9-nt 3' end)* | 9 nt | **0.0230** | **0.1090** |
| 4 bp *(exact 9-nt 3' end)* | 12 nt | **0.0341** | **0.1598** |
| 5 bp *(exact 15-nt 3' end)* | 9 nt | 0.0050 | 0.0355 |

- **Impact on the unlinked `5/7` test (`ev-loops`, claimed $P \approx 0.05$):** When scanning across $M$ distinct unlinked tRNA Loop 2 sequences (each 9 nt long, WC pairing only) for a 3-nt core (last nucleotide ignored), the expected number of matches out of 7 distinct 9-nt ends reaches **`4.68 / 7`** at $M = 10$, **`5.66 / 7`** at $M = 15$, and **`6.23 / 7`** at $M = 20$! Thus, `5/7` only appears borderline ($P \approx 0.05$) when Loop 2 match positions are strictly fixed — directly explaining `ev-loops`'s admission that *"Matches between tRNA loops and inserts fell to chance levels when tRNA genes were predicted less strictly."*
- **Additional Methodological Red Flags Documented in `ev-loops` / `ev-fifteen` / `ev-reads`:**
  1. **Selection asymmetry in lineage counting:** `ev-loops` states *"keeping only genes whose first loop was of the stop-reading type or, if two-looped, the arginine type"* — explicitly excluding single-loop arginine tRNAs from the denominator, which artificially guarantees `4/4` (100%) two-looped Arg tRNAs!
  2. **Heavy manual intervention in small-$N$ data:** On **8 of 47 contigs** — including **3 of the 9** lineages with inserts $\ge 8$ nt (`33.3%`) — the tRNA gene or its link to the insert was identified **manually** rather than by the automated classifier (and one link rested solely on a 230-nt overlap).
  3. **Null co-occurrence for 10-nt and 11-nt inserts (`ev-reads`):** Neither the 10-nt insert nor the sole 11-nt insert co-occurred in samples with its predicted matching tRNA gene more often than chance.
  4. **Prospective prediction failure (`ev-fifteen`):** Only **1 of 6** (`16.7%`) pre-specified expected insert–tRNA pairs was found.

---

## Overall Synthesis & Decisive Falsification Criteria

1. **What survives every red-team attack (High Confidence — Real Biology):**
   - Metagenomic viral structural genes (289-aa capsid, 141-aa decoration) genuinely carry read-supported, non-artifactual **8-nt frameshifting** (`CGGUGACG`) and **9-nt stop-starting** (`UAACCCGUU`, `UAGCCCGUU`, `UAGCCCGUA`) inserts replacing single conserved amino acids, linked ~141–1,158 bp away to genuine **98–104 nt viral tRNAs** carrying a **29–32 nt expanded Type II variable arm (Loop 2)**.
   - The **archaeal BHB intron artifact hypothesis fails** ($P = 0.466\text{–}0.918$ vs shuffled RNA; 0/4 canonical 10/10 `hBHBh'`), and single-intron mRNA splicing cannot restore `Ala` or `His` at the 9-nt capsid sites.
   - Our independent discovery of **4/4 synthetase identity element concordance** (`G3:U70`+`A73` AlaRS for `Ala`-replacing inserts, **`G-1:C73` HisRS** for `His`-replacing `ERR17500359_987`, `C35`+`A73` ArgRS for `Arg`-replacing `SRR35384741_214819`) alongside base-for-base Loop 1 & Loop 2 covariation strongly supports that these viral tRNAs are genuinely aminoacylated with the exact amino acid replaced by their linked inserts.
2. **What does NOT survive red-team scrutiny (Over-extended / Unproven):**
   - **Simultaneous dual-loop reading of 8–16 nt as one giant codon (`Fig. 1a`)** is sterically impossible for 8–10 nt inserts (0–1 unpaired bases = 6.5–13.0 Å max linker vs 45–58 Å inter-loop distance in folded Type II tRNAs).
   - **Statistical proof of general Loop 2 $\leftrightarrow$ 3'-end complementarity** is far weaker than advertised: 4/5 linked 9-/15-nt lineages share the exact same `CG-` 3' core ($P = 0.20$ ignoring the last base), prospective validation succeeded in only `1/6` cases, 10-/11-nt co-occurrence was null, single-loop Arg tRNAs were filtered out asymmetrically, and 3/9 long-insert lineages required manual curation.
   - **Host taxonomy** ("probable archaeal viruses") is challenged by bacterial-type genome-encoded `G-1:C73` in `ERR17500359_987` (*Desulfamplus* WGA library).
3. **Decisive Experimental Tests Needed:**
   - **LC-MS/MS proteomics** of expressed `ERR3281027_59508` / `ERR17500359_987` / `SRR35384741_214819` capsid protein + cognate viral tRNA in an archaeal and bacterial cell-free translation system to distinguish **single-residue incorporation (`A`/`H`/`R`)** from **3-residue readthrough (`X-P-V`)**, combined with **targeted RT-PCR / direct RNA sequencing** to confirm unspliced viral mRNA and **Loop 2 compensatory mutagenesis** (`CGUU`/`AACG` $\leftrightarrow$ `CGUA`/`UACG`) to test whether Loop 2 drives sequential two-step translocation/bypassing.
