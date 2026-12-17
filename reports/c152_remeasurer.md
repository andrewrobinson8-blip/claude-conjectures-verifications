# Re-Measurer Report: Independent Verification of Claude Conjecture #152

**Role:** Re-Measurer (Supplementary Fig 7j Verification Team)  
**Target:** Claude Conjecture #152 (*"De novo 3–4-bp duplications in human genomic hotspots may be predominantly maternal, unlike most germline mutations"*)  
**Primary Scripts:** [scripts/fetch_hg38_flanks.py](../scripts/fetch_hg38_flanks.py), [scripts/remeasure.py](../scripts/remeasure.py)  
**Primary Raw Inputs:**
- Icelandic DNMs: [dnms.tsv](../data/palsson2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data/DNMs/dnms.tsv), [proband.info.tsv](../data/palsson2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data/cohort/proband.info.tsv), [oNCOs.tsv](../data/palsson2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data/oNCOs/oNCOs.tsv) (Palsson et al., Zenodo 14025565)
- Korean DNMs: [korean_moesm3.xlsx](../data/korean_moesm3.xlsx) (Kim et al. 2024, PMC11429951 Additional file 3, sheet `2A`)
- Reference flanks & gene annotations: [hg38_flanks_ins34.json](../data/hg38_flanks_ins34.json) (Ensembl GRCh38 ±30 bp; 2,943 sites, 0 Ref anchor mismatches) and UCSC GENCODE v46 ([gencode_basic_v46.txt.gz](../data/gencode_basic_v46.txt.gz), [gencode_attrs_v46.txt.gz](../data/gencode_attrs_v46.txt.gz))

---

## Executive Verdict

**Every core empirical claim and count testable from the public Icelandic and Korean DNM tables reproduces to the exact integer — and the core biological phenomenon (focal clustering and dramatic maternal reversal of de novo 3–4-bp unrepeated tandem duplications at convergent 3′ protein-coding gene ends) holds strongly even when gnomAD is excluded completely.**

Key discoveries from our independent re-measurement:
1. **Exact count reproduction across both cohorts:** Applying the exact operational definition of a *3–4-bp tandem duplication of adjacent, previously unrepeated sequence* (left-aligned insertion `ins == ref[pos+1:pos+1+k]`, copy count `== 1` in hg38, and primitive non-periodic unit `ins` excluding `AAA`/`AAAA`/`ACAC`) reproduces **exactly 818** unique sites in Iceland (343 3-bp, 475 4-bp; 833 total calls) and **exactly 81** unique sites in Korea (31 3-bp, 50 4-bp; 81 calls).
2. **Exact mathematical deduction of Conjecture #152's censored `< 5` paternal hotspot count:** Across all 818 unique Icelandic sites (site-level parent-of-origin deduplication), the exact totals in `dnms.tsv` are **245 paternal, 148 maternal, 425 untraced** (0 conflicting sites). Subtracting Conjecture #152's outside-hotspot counts (**244 paternal, 107 maternal, 389 untraced**) forces the exact un-censored inside-hotspot count to be **1 paternal, 41 maternal, 36 untraced** (**2.38% paternal, 97.62% maternal; exact two-sided Fisher $P = 2.28 \times 10^{-18}$**). Conjecture #152's reported bound ("at most 4 paternal", "33–36 untraced", "at most 9% paternal", "$P \le 2.04 \times 10^{-15}$") matches `fisher_exact(4, 41, 244, 107) = 2.043e-15` exactly — confirming a `< 5` small-cell suppression convention (`≤ 4`). By the same global bound, in the 2,037 `>80%`-phased children, inside-hotspot duplications can have **at most 1 paternal** (0–1 paternal vs 17 maternal, `0–5.6%` paternal), stricter than the `≤ 4` (`≤ 19%`) bound stated in the conjecture.
3. **Zero-gnomAD validation #1 — Purely de novo self-clustering in `dnms.tsv`:** Without touching gnomAD at all, the 818 Icelandic sites cluster significantly beyond a permutation null of 818 random Icelandic SNV sites (`gap ≤ 2 kb`: 4 clusters / 8 sites vs null mean 1.09 sites, empirical $P = 0.0020$; `gap ≤ 5 kb`: 5 clusters / 10 sites vs null 2.60, $P = 0.012$; `gap ≤ 10 kb`: 9 clusters / 18 sites vs null 5.27, $P = 0.0020$). Every cluster consists of unrelated children (0 twin pairs). Inside these purely de novo clusters (`gap ≤ 5 kb`), parent-of-origin is **0 paternal, 6 maternal, 4 unknown (0.0% paternal, 95% CI 0.0–39.0%)** vs **63.3% paternal** outside ($P = 2.67 \times 10^{-3}$). At `gap ≤ 20 kb`, it is **3 paternal, 12 maternal (20.0% paternal)** vs **64.3%** outside ($P = 1.54 \times 10^{-3}$; in `>80%`-phased children: **1 F, 4 M, 0 U**, $P = 0.052$). De novo clusters of existing tandem-repeat 3–4-bp insertions (`4 F, 0 M = 100%` pat), non-duplication 3–4-bp insertions (`7 F, 0 M = 100%` pat), 3–4-bp deletions (`135 F, 68 M = 66.5%` pat), and nearby SNVs (`7 F, 2 M = 77.8%` pat) show **no maternal shift whatsoever**.
4. **Zero-gnomAD validation #2 — Direct GENCODE v46 convergent 3′ gene-end test in BOTH Iceland and Korea:** Using only GENCODE v46 autosomal protein-coding genes (19,130 genes; 2,704 adjacent convergent pairs with 3′-to-3′ gap $\le 10$ kb, matching Conjecture #152's 2,709), de novo 3–4-bp duplications are strongly enriched at convergent 3′ ends and flip sharply maternal — with zero gnomAD input:
   - **Iceland (`dup818`, `conv3p sep ≤ 20 kb ± 2 kb`, 30.22 Mb):** **57/818 (6.97%)** vs **1.21%** of 606,438 SNVs $\rightarrow$ **5.78× enrichment** (95% CI 4.49–7.43, $P = 2.09 \times 10^{-25}$); **8 F, 23 M (25.8% paternal, 74.2% maternal)** vs **65.5% paternal** outside ($P = 2.33 \times 10^{-5}$). At `sep ≤ 10 kb ± 5 kb`: **50/818 (4.20×, $P = 7.86 \times 10^{-17}$)**, **6 F, 23 M (20.7% paternal, $P = 3.08 \times 10^{-6}$)**; in `>80%`-phased children at `sep ≤ 20 kb ± 5 kb`: **1 F, 8 M (11.1% paternal, $P = 1.08 \times 10^{-3}$)**.
   - **Korea (`dup81`, independent cohort, zero gnomAD):** **5/81 (6.17%)** in `conv3p sep ≤ 10 kb ± 5 kb` vs **1.52%** of 56,837 Korean HIGH SNVs $\rightarrow$ **4.05× enrichment** (95% CI 1.73–9.50, $P = 8.16 \times 10^{-3}$); **4/81 (4.94%)** in `sep ≤ 20 kb ± 2 kb` (**4.03×**, 95% CI 1.55–10.51, $P = 0.018$).
   - **Negative controls all null:** `+1 Mb` shifted convergent mask (Iceland `1.03×, P = 0.89`, `6 F, 0 M`; Korea `0.70×, P = 1.00`), 5′ TSS ± 5 kb (`1.01×, P = 0.94`, `24 F, 6 M = 80.0%` pat), existing tandem repeats (`0.87×, P = 0.66`), non-duplication 3–4-bp insertions (`1.00×, P = 0.89`, `4 F, 0 M`), and **3–4-bp deletions** (`1.54×` mild enrichment at convergent 3′ ends, $P = 9.4 \times 10^{-12}$, **but 70.9% paternal** [`100 F, 41 M`] vs 65.5% outside, $P = 0.21$ — **refuting** the concern that the maternal bias reflects a generic regional indel effect).

---

## 1. Audit of Basic Counts & Discrepancy Table

| Quantity | Conjecture #152 Claim | Independent Re-Measurement | Status / Exact Explanation |
|---|---:|---:|---|
| Icelandic autosomal DNM rows (`dnms.tsv`) | 677,239 | **677,239** (chr1–chr22; 0 on chrX/Y/M) | **Exact match** |
| Icelandic children (`dnms.tsv` unique `pid`) | 9,651 | **9,651** unique `pid`s in `dnms.tsv` | **Exact match** (note: `dnms.tsv` header comment says `9652`, so 1 proband has 0 listed DNMs; `proband.info.tsv` has 5,420 `pid`s, of which 20 are absent from `dnms.tsv`) |
| Children with `>80%` DNMs phased | 2,037 of 9,651 | **2,037 of 9,651** (21.11%; same for `>=80%`) | **Exact match** (clean bimodal split: 7,603 in 10–60%, 11 in 60–80%, 2,037 in 80–100%) |
| Icelandic SNV calls / sites | 605,012 SNV sites in callable sequence | **618,192** SNV rows; **606,438** unique `(Chr,pos,Ref,Alt)` sites; **606,372** unique `(Chr,pos)` | **Minor expected difference (+1,426 sites / +0.24%)** due to Conjecture #152 restricting to gnomAD/hg38 callable sequence |
| Icelandic indel rows (`mut_class == 'Indel'`) | *(not explicitly totaled)* | **59,047** (`39,940` pure del, `18,943` pure ins, `57` complex del, `107` complex other) | Documented |
| Icelandic 3–4-bp insertions (all pure) | *(not stated)* | **2,760** calls / **2,708** unique sites (0 complex +3/+4 bp indels) | Documented |
| Icelandic unrepeated 3–4-bp duplication sites | **818** | **818** unique sites (`343` 3-bp, `475` 4-bp); **833** total calls | **Exact match** |
| Icelandic 818 sites: total parent-of-origin (site-level) | Outside `244 F, 107 M, 389 U` + Inside `≤4 F, 41 M, 33–36 U` | Total across all 818 sites: **245 F, 148 M, 425 U** (calls: `252 F, 150 M, 431 U`) | **Exact match + exact deduction:** implies inside hotspots = **exactly 1 F, 41 M, 36 U** (`2.38%` pat, $P = 2.28 \times 10^{-18}$) |
| Fisher $P$ (inside vs outside hotspots) | $P \le 2.04 \times 10^{-15}$ (at most 4 F of 45) | `(4 F, 41 M)` vs `(244 F, 107 M)` gives **$2.043 \times 10^{-15}$**; true `(1 F, 41 M)` gives **$2.281 \times 10^{-18}$** | **Exact match** to `< 5` small-cell cap (`≤ 4`) |
| Icelandic `>80%`-phased children (2,037): 818 dup subset | Inside hotspots: `17 M`, `≤4 F` (`≤19%` pat) | All 818 sites in 2,037 children: **168 unique sites** (`105 F, 57 M, 6 U`; calls: `175`: `111 F, 58 M, 6 U`) | **Consistent; stricter bound deduced:** since total hotspot paternal across all 9,651 children is `1`, inside hotspots in `>80%` children is at most **1 F** (`0–5.6%` pat) |
| Convergent protein-coding gene pairs (hg38) | 2,709 | **2,704** adjacent convergent PC pairs with 3′-to-3′ gap $\le 10$ kb (GENCODE v46) | **Close match** (GENCODE version / filter difference of 5 pairs) |
| Korean calls (`PMC11429951` Additional file 3, sheet `2A`) | 62,303 calls; 919 children | **62,303** autosomal calls (+2,653 blank trailing rows); **919** unique children | **Exact match** |
| Korean high-confidence calls / indels | 56,837 HIGH (all SNVs); 5,379 indels | **56,837** `HIGH SNP`, **5,379** `MEDIUM INDEL`, **87** `MEDIUM SNP` | **Exact match** |
| Korean unrepeated 3–4-bp duplication sites | **81** | **81** unique sites (`31` 3-bp, `50` 4-bp; 81 calls; all `MEDIUM`; 8 with `gnomAD_AF > 0` in sheet, 73 absent/0) | **Exact match** |

---

## 2. Exact Operational Definitions Verified

### 2.1 Identifying Unrepeated 3–4-bp Tandem Duplications
Every pure 3–4-bp insertion in both `dnms.tsv` (2,708 unique sites) and Korean sheet `2A` (235 unique sites; 0 exact site overlap with Iceland; union = 2,943 sites) was queried against Ensembl GRCh38 (`±30 bp` around `pos`; 0 of 2,943 Ref anchor mismatches). All pure 3–4-bp insertions in both datasets are already strictly VCF left-aligned (testing all alignment shifts $0 \le d \le k$ yields the exact same 2,035 Icelandic and 139 Korean tandem duplications as `R[:k] == ins`).

Let `ins = Alt[1:]` of length $k \in \{3, 4\}$, `L = seq[:anchor_idx + 1]` (ending at `pos`), and `R = seq[anchor_idx + 1:]` (starting at `pos + 1`). Nested filtering cleanly partitions the 2,708 Icelandic and 235 Korean unique sites:

| Filter Step / Subcategory | Exact Sequence Criterion | Iceland Unique Sites (3bp / 4bp) | Korea Unique Sites (3bp / 4bp) |
|---|---|---:|---:|
| All pure 3–4-bp insertions | `len(Ref)==1, len(Alt) in {4,5}, Alt[0]==Ref[0]` | 2,708 (936 / 1,772) | 235 (87 / 148) |
| $\hookrightarrow$ `non_dup_ins34` | `R[:k] != ins` (not a tandem copy of adjacent $k$-mer) | 673 (256 / 417) | 96 (31 / 65) |
| $\hookrightarrow$ Any tandem duplication | `R[:k] == ins` | 2,035 (680 / 1,355) | 139 (56 / 83) |
| $\quad\hookrightarrow$ `tandem_repeat_dup34` | `R[:k] == ins` AND (`R[k:2k] == ins` OR `L[-k:] == ins`) | 1,130 (303 / 827) | 43 (18 / 25) |
| $\quad\hookrightarrow$ Single-copy tandem dup (`copies == 1`) | `R[:k] == ins` AND `R[k:2k] != ins` AND `L[-k:] != ins` | 905 (377 / 528) | 96 (38 / 58) |
| $\qquad\hookrightarrow$ `periodic_unit_dup34` | Single-copy, but `ins` is periodic (`AAA`, `AAAA`, `ACAC`) | 87 (34 / 53) | 15 (7 / 8) |
| $\qquad\hookrightarrow$ **`unrepeated_dup34`** | **Single-copy AND primitive (`ins` has minimal period $k$)** | **818 (343 / 475)** | **81 (31 / 50)** |

Note: Requiring zero partial base overlap (`match_bases == k`) would drop the counts to 334 (Iceland) and 24 (Korea), ruling out that stricter variant. Thus **`R[:k] == ins`, `R[k:2k] != ins`, `L[-k:] != ins`, and `is_primitive(ins)`** is unambiguously the exact definition used in Conjecture #152.

### 2.2 Site Deduplication & Recurrent Exact Sites (MZ Twins)
The 818 unique Icelandic sites correspond to **833** total DNM rows, because **15 exact sites** appear in 2 children each. Checking genome-wide DNM sharing across all 677,239 rows for those 15 pairs reveals:
- **13 of 15** are **monozygotic twin pairs** sharing 75–99% (Jaccard 0.75–0.99; 48–106 shared DNMs) of all their genome-wide DNMs! (Among these, 1 pair at `chr1:65945344:T:TGGCC` has `unknown` in `P03C6C` and `mother` in `P0890B`; all other 12 twin pairs have identical `mut_orig`.)
- **1 of 15** (`chr6:104265593:T:TGACA`, `P0428E` & `P0D4C2`, both `mother`) shares **3 DNMs** genome-wide (likely maternal germline mosaicism in siblings).
- **1 of 15** (`chr8:20377088:C:CTCTT`, `P0DD85` & `P0EF7D`, both `mother`) shares **only this 1 DNM** out of 102 and 89 DNMs — a genuinely independent recurrent maternal 4-bp duplication.
- **0 of 15** have conflicting (`father` vs `mother`) assignments. Deduplicating by unique site (assigning a site as maternal/paternal if any carrier is phased) collapses twin duplicates cleanly into 1 mutational event and produces **245 paternal, 148 maternal, 425 unknown** (`148 = 107 + 41`, confirming exact agreement with Conjecture #152's deduplication rule).

---

## 3. Parent-of-Origin Across All Mutation Classes in `dnms.tsv`

### 3.1 Genome-Wide Parent-of-Origin by Variant Class (All 677,239 Calls)

| Variant Class | Total Calls | Father | Mother | Unknown | Paternal % (Phased) | Phased % |
|---|---:|---:|---:|---:|---:|---:|
| SNV | 618,192 | 241,639 | 64,037 | 312,516 | **79.05%** | 49.45% |
| +1 bp insertion | 10,856 | 3,912 | 1,071 | 5,873 | **78.51%** | 45.90% |
| +2 bp insertion | 2,303 | 784 | 247 | 1,272 | **76.04%** | 44.77% |
| +3 bp insertion (all) | 951 | 320 | 110 | 521 | **74.42%** | 45.22% |
| +4 bp insertion (all) | 1,809 | 611 | 240 | 958 | **71.80%** | 47.04% |
| +5 bp insertion | 488 | 151 | 83 | 254 | **64.53%** | 47.95% |
| +6+ bp insertion | 2,536 | 864 | 270 | 1,402 | **76.19%** | 44.72% |
| -1 bp deletion | 16,041 | 6,893 | 978 | 8,170 | **87.57%** | 49.07% |
| -2 bp deletion | 6,099 | 2,182 | 889 | 3,028 | **71.05%** | 50.35% |
| -3 bp deletion | 4,119 | 1,378 | 712 | 2,029 | **65.93%** | 50.74% |
| -4 bp deletion | 5,738 | 1,774 | 945 | 3,019 | **65.24%** | 47.39% |
| -5 bp deletion | 1,946 | 561 | 358 | 1,027 | **61.04%** | 47.23% |
| -6+ bp deletion | 5,997 | 2,114 | 758 | 3,125 | **73.61%** | 47.89% |
| Complex indel | 164 | 48 | 21 | 95 | **69.57%** | 42.07% |

### 3.2 Sharp Divergence Within 3–4-bp Insertions (Unique Site Level)

| 3–4-bp Insertion Subcategory | Unique Sites (Calls) | Father | Mother | Unknown | Paternal % (95% Wilson CI) |
|---|---:|---:|---:|---:|---:|
| **`unrepeated_dup34`** (all) | **818** (833) | **245** | **148** | **425** | **62.34% (57.5–67.0%)** |
| $\hookrightarrow$ 3-bp unrepeated dup (calls) | 343 (347) | 101 | 58 | 188 | 63.52% |
| $\hookrightarrow$ 4-bp unrepeated dup (calls) | 475 (486) | 151 | 92 | 243 | 62.14% |
| `periodic_unit_dup34` (`AAA`/`AAAA`/`ACAC`) | 87 (88) | 32 | 9 | 46 | **78.05% (63.3–88.0%)** |
| `tandem_repeat_dup34` ($\ge 2$ copies in hg38) | 1,130 (1,155) | 401 | 139 | 590 | **74.26% (70.4–77.8%)** |
| `non_dup_ins34` (not a tandem dup) | 673 (684) | 235 | 48 | 390 | **83.04% (78.2–87.0%)** |

Even genome-wide (before any hotspot partitioning), `unrepeated_dup34` is dramatically less paternal (**62.3%**) than `non_dup_ins34` (**83.0%**, Fisher $P = 3.1 \times 10^{-9}$) and `tandem_repeat_dup34` (**74.3%**, $P = 1.1 \times 10^{-4}$). This genome-wide drop is largely explained by the ~78 hotspot sites (`1 F, 41 M`), which pull the overall paternal fraction down from `244/351 = 69.5%` outside hotspots to `245/393 = 62.3%` overall.

---

## 4. Independent Verification WITHOUT Using gnomAD

### 4.1 Test A: Purely De Novo Self-Clustering of the 818 Sites in `dnms.tsv`

Single-linkage clustering of the 818 unique `unrepeated_dup34` sites by genomic gap threshold (compared against 500 random permutations of 818 unique autosomal SNV sites from `dnms.tsv`):

| Gap Threshold | Observed Clusters (Sites) | SNV Permutation Null Mean Sites (Empirical $P$) | Inside Clusters: F / M / U (Paternal %, 95% CI) | Outside Clusters: Paternal % | Fisher $P$ (In vs Out) | `>80%` Phased Children: Inside F / M ($P$) |
|---|---:|---:|---|---:|---:|---|
| `≤ 1 kb` | 2 (4) | 0.52 (0.028) | **0 / 3 / 1** (0.0%, 0.0–56.1%) | 62.8% | $5.27 \times 10^{-2}$ | 0 / 0 (1.00) |
| `≤ 2 kb` | **4 (8)** | 1.09 (**0.0020**) | **0 / 5 / 3** (**0.0%**, 0.0–43.4%) | 63.1% | **$7.26 \times 10^{-3}$** | **0 / 2** (0.12) |
| `≤ 5 kb` | **5 (10)** | 2.60 (**0.012**) | **0 / 6 / 4** (**0.0%**, 0.0–39.0%) | 63.3% | **$2.67 \times 10^{-3}$** | **0 / 2** (0.12) |
| `≤ 10 kb` | **9 (18)** | 5.27 (**0.0020**) | **3 / 10 / 5** (**23.1%**, 8.2–50.3%) | 63.7% | **$6.01 \times 10^{-3}$** | **1 / 3** (0.12) |
| `≤ 20 kb` | **12 (24)** | 10.54 (**0.0080**) | **3 / 12 / 9** (**20.0%**, 7.0–45.2%) | 64.3% | **$1.54 \times 10^{-3}$** | **1 / 4** (**0.052**) |

**All 5 purely de novo clusters at `gap ≤ 5 kb`** (every pair involves 2 distinct, unrelated probands) and their Ensembl gene context:
1. `chr3:41240429–41240661` (span 232 bp; **0 F, 2 M**; `P08956`, `P07B4C`): **Convergent protein-coding 3′ pair** `+CTNNB1` (3′ = `41,260,096`) $\rightarrow\leftarrow$ `-ULK4` (3′ = `41,246,599`, overlapping 3′ ends!).
2. `chr4:5500520–5500653` (span 133 bp; **0 F, 1 M, 1 U**; `P05532`, `P03856`): **341 bp** from 3′ end of `+STK32B` (`5,500,994`).
3. `chr5:32107739–32109102` (span 1,363 bp; **0 F, 0 M, 2 U**; `P0864A`, `P074CC`): **Convergent protein-coding 3′ pair** `+PDZD2` (3′ = `32,110,933`, 1.8 kb away) $\rightarrow\leftarrow$ `-GOLPH3` (3′ = `32,124,422`, 15.3 kb away) + overlapping antisense lncRNA.
4. `chr10:72986347–72987518` (span 1,171 bp; **0 F, 2 M** — both in `>80%`-phased children `P05AE3`, `P00DE5`): 18.3 kb downstream of 3′ end of `-P4HA1` (`73,005,811`).
5. `chr20:39775781–39778352` (span 2,571 bp; **0 F, 1 M, 1 U**; `P01CF6`, `P07CB9`): Overlapping convergent lncRNAs (`+ENSG00000229976` / `-ENSG00000297754`).

**Control classes inside purely de novo clusters (`gap ≤ 5 kb`):**
- `tandem_repeat_dup34`: 4 clusters (8 sites) $\rightarrow$ **4 F, 0 M (100.0% paternal)** vs 74.1% outside ($P = 0.58$).
- `non_dup_ins34`: 4 clusters (8 sites) $\rightarrow$ **7 F, 0 M (100.0% paternal)** vs 82.6% outside ($P = 0.61$).
- `del_3_4bp` (unique): 218 clusters (442 sites) $\rightarrow$ **135 F, 68 M (66.5% paternal)** vs 65.6% outside ($P = 0.82$).
- `ins_1`: 227 clusters $\rightarrow$ **78.4% paternal** vs 78.5% outside; `ins_2`: 19 clusters $\rightarrow$ **77.8%** vs 76.1%.
- **SNVs within ±2 kb of the 9 `dup818` de novo clusters (`gap ≤ 10 kb`):** **7 F, 2 M (77.8% paternal)** — normal paternal bias.

### 4.2 Test B: Direct GENCODE v46 Convergent 3′ Gene-End Test (Iceland & Korea, ZERO gnomAD)

Using all 19,130 autosomal protein-coding genes from GENCODE v46, adjacent tail-to-tail (`+` followed by `-`) gene pairs whose 3′ ends meet within `[-50 kb, sep_hi]` were padded by `±pad` around `[min(3′_1, 3′_2), max(3′_1, 3′_2)]` and tested directly against Icelandic and Korean DNMs:

| Genomic Mask (Span) | Cohort / Class | Sites In / Total (%) | RR vs SNVs (95% CI) | Enrichment $P$ | Inside F / M (Pat %) | Outside Pat % | Origin $P$ (In vs Out) | `>80%` Phased Inside F / M ($P$) |
|---|---|---:|---:|---:|---|---:|---:|---|
| **`conv3p sep ≤ 10 kb ± 5 kb`** (36.26 Mb; 2,591 pairs) | Iceland SNVs | 8,826 / 606,438 (1.46%) | 1.00× | — | 3,363 / 761 (81.5%) | 79.1% | — | — |
| | **Iceland `dup818`** | **50 / 818 (6.11%)** | **4.20× (3.21–5.50)** | **$7.86 \times 10^{-17}$** | **6 / 23 (20.7%)** | 65.7% | **$3.08 \times 10^{-6}$** | **1 / 6 (14.3%, $8.0 \times 10^{-3}$)** |
| | **Korea `dup81`** | **5 / 81 (6.17%)** | **4.05× (1.73–9.50)** | **$8.16 \times 10^{-3}$** | *(no phasing)* | — | — | — |
| **`conv3p sep ≤ 20 kb ± 2 kb`** (30.22 Mb; 3,096 pairs) | Iceland SNVs | 7,313 / 606,438 (1.21%) | 1.00× | — | 2,858 / 665 (81.1%) | 79.1% | — | — |
| | **Iceland `dup818`** | **57 / 818 (6.97%)** | **5.78× (4.49–7.43)** | **$2.09 \times 10^{-25}$** | **8 / 23 (25.8%)** | 65.5% | **$2.33 \times 10^{-5}$** | **1 / 6 (14.3%, $8.0 \times 10^{-3}$)** |
| | **Korea `dup81`** | **4 / 81 (4.94%)** | **4.03× (1.55–10.51)** | **$1.80 \times 10^{-2}$** | *(no phasing)* | — | — | — |
| **`conv3p sep ≤ 20 kb ± 5 kb`** (48.63 Mb; 3,096 pairs) | **Iceland `dup818`** | **68 / 818 (8.31%)** | **4.31× (3.43–5.42)** | **$4.18 \times 10^{-23}$** | **11 / 27 (28.9%)** | 65.9% | **$1.37 \times 10^{-5}$** | **1 / 8 (11.1%, $1.08 \times 10^{-3}$)** |
| | **Korea `dup81`** | **5 / 81 (6.17%)** | **3.12× (1.33–7.31)** | **$2.26 \times 10^{-2}$** | *(no phasing)* | — | — | — |
| **Control: `conv3p` shifted `+1 Mb`** (48.63 Mb) | Iceland `dup818` | 15 / 818 (1.83%) | 1.03× (0.62–1.70) | 0.89 | 6 / 0 (100.0%) | 61.8% | 0.088 | 2 / 0 (0.54) |
| | Korea `dup81` | 1 / 81 (1.23%) | 0.70× (0.10–4.90) | 1.00 | — | — | — | — |
| **Any PC 3′ end `± 5 kb`** (164.41 Mb) | Iceland `dup818` | 123 / 818 (15.04%) | **2.41× (2.04–2.83)** | **$4.51 \times 10^{-19}$** | **23 / 35 (39.7%)** | 66.3% | **$1.98 \times 10^{-4}$** | **7 / 12 (36.8%, $9.85 \times 10^{-3}$)** |
| **Control: Any PC 5′ TSS `± 5 kb`** (167.36 Mb) | Iceland `dup818` | 50 / 818 (6.11%) | **1.01× (0.77–1.32)** | 0.94 | **24 / 6 (80.0%)** | 60.9% | 0.049 *(more pat)* | 12 / 4 (75.0%, 0.42) |

### 4.3 Specificity Across Indel Lengths at Convergent 3′ Ends (`conv3p sep ≤ 20 kb ± 5 kb`)

| Class (Unique Sites) | In Mask (%) | RR vs SNV | Enrich $P$ | Inside F / M (Pat %) | Outside Pat % | Origin $P$ |
|---|---:|---:|---:|---|---:|---:|
| SNV (606,438) | 11,687 (1.93%) | 1.00× | — | 4,451 / 1,070 (80.6%) | 79.1% | $6.7 \times 10^{-3}$ *(more pat)* |
| `ins_1` (10,634) | 226 (2.13%) | 1.10× | 0.14 | 75 / 30 (71.4%) | 78.6% | 0.092 |
| `ins_2` (2,255) | 60 (2.66%) | **1.38×** | **0.017** | **12 / 11 (52.2%)** | 76.7% | **0.011** |
| **`dup_3`** (343) | **24 (7.00%)** | **3.63×** | **$9.3 \times 10^{-8}$** | **2 / 12 (14.3%)** | 68.1% | **$1.2 \times 10^{-4}$** |
| **`dup_4`** (475) | **44 (9.26%)** | **4.81×** | **$2.9 \times 10^{-17}$** | **9 / 15 (37.5%)** | 64.5% | **$1.4 \times 10^{-2}$** |
| `other_ins_3` (593) | 14 (2.36%) | 1.23× | 0.45 | 4 / 0 (100.0%) | 80.1% | 1.00 |
| `other_ins_4` (1,297) | 18 (1.39%) | 0.72× | 0.19 | 2 / 3 (40.0%) | 76.3% | 0.093 |
| `ins_5` (477) | 16 (3.35%) | 1.74× | 0.030 | 5 / 6 (45.5%) | 65.6% | 0.20 |
| `del_1` (15,747) | 313 (1.99%) | 1.03× | 0.58 | 130 / 15 (89.7%) | 87.7% | 0.61 |
| `del_2` (5,987) | 171 (2.86%) | 1.48× | $1.1 \times 10^{-6}$ | 70 / 18 (79.5%) | 71.0% | 0.094 |
| `del_3` (4,053) | 139 (3.43%) | 1.78× | $3.3 \times 10^{-10}$ | **51 / 20 (71.8%)** | 65.8% | 0.31 |
| `del_4` (5,638) | 148 (2.63%) | 1.36× | $3.1 \times 10^{-4}$ | **49 / 21 (70.0%)** | 65.2% | 0.45 |
| `del_5` (1,909) | 45 (2.36%) | 1.22× | 0.18 | 13 / 10 (56.5%) | 61.2% | 0.67 |

**Key takeaway:** Both **3-bp** (`3.63×`, `14.3%` pat) and **4-bp** (`4.81×`, `37.5%` pat) unrepeated duplications drive the convergent-3′ enrichment and maternal shift (with a weaker tail into `ins_2`, consistent with TOP2 4-bp overhang NHEJ processing producing 2–4-bp duplications). By contrast, `del_2`–`del_4` are mildly enriched at convergent 3′ ends (consistent with transcription-associated TOP1 deletions) yet remain **70–80% paternal** (actually slightly *more* paternal inside than outside), ruling out a generic regional indel maternal bias.

---

## 5. Additional Mechanistic & Confounder Checks

1. **Maternal NCOs (`oNCOs.tsv`):** Only **2 of 833** `dup818` calls (`1 mother/M`, `1 father/P`) lie within ±10 kb of a same-proband oNCO. Maternal non-crossover recombination does not explain the maternal 3–4-bp duplications.
2. **Parental Age (`proband.info.tsv`):** Among probands with recorded parental ages, mean maternal age at birth for maternal `dup818` is **27.18 ± 0.64 yr** (`n = 91`) vs **28.34 yr** for maternal SNVs (`n = 38,330`) and **27.57 yr** cohort mean; mean paternal age for paternal `dup818` is **30.73 ± 0.59 yr** (`n = 142`) vs **31.46 yr** for paternal SNVs (`n = 145,925`). Splitting maternal `dup818` by convergent 3′ zones (`sep ≤ 20 kb ± 5 kb`) gives **28.75 ± 1.23 yr** (`n = 16`) inside vs **26.84 ± 0.72 yr** (`n = 75`) outside — underpowered (`n = 16`) to distinguish oocyte-age accumulation from early-embryonic/fetal-oocyte origin.
3. **Cross-cohort proximity (Korea 81 vs Iceland 818):** 0 of the 81 Korean sites fall within 20 kb of any of the 818 Icelandic sites (2 pairs within 50 kb), and 0 Korean self-pairs fall within 50 kb — expected given $n = 81$ across ~2,785 hotspots (~10% hotspot hit rate $\rightarrow \sim 8$ hotspot hits distributed across 2,785 loci gives $<0.01$ expected collisions). Yet using GENCODE v46 convergent 3′ ends, the 81 Korean duplications independently replicate the convergent-3′ enrichment (**4.05×, $P = 8.16 \times 10^{-3}$**). Note also that **100% (81/81)** of the Korean duplications carry `confidence == MEDIUM` (confirming Conjecture #152's caveat that Korean replication rests on medium-confidence calls).

---

## 6. Reproducibility

To reproduce all numbers in this report from the workspace root:
```bash
python3 scripts/remeasure.py
```
(Flanking GRCh38 sequences were fetched once via `python3 scripts/fetch_hg38_flanks.py` and cached in `data/hg38_flanks_ins34.json`; Korean sheet `2A` was downloaded from Springer/BMC ESM to `data/korean_moesm3.xlsx`; GENCODE v46 tables were downloaded from UCSC hgdownload to `data/gencode_*_v46.txt.gz`.)
