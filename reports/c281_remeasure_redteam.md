# Independent Re-Measurement & Adversarial Red-Team Audit of Conjecture #281

**Target Conjecture:** *Conjecture #281 — "A common human frameshift may reduce and shorten the long form of the muscle protein sarcalumenin"* ([conjecture_281.md](../conjecture_281.md))  
**Roles:** Re-Measurer + Red Team (Supplementary Fig 7j Verification Protocol)  
**Reproducible Scripts & Cached Data:**
- Primary verification suite: [c281_verify.py](../scripts/c281_verify.py)
- Deep-dive red-team suite: [c281_redteam_deep.py](../scripts/c281_redteam_deep.py)
- Saved structured JSON outputs: [c281_results.json](../data/c281_results.json)

---

## Executive Verdict

| Claim Pillar | Independent Re-Measurement | Red-Team Verdict |
|---|---|---|
| **`ev-frame` (Sequence, Reading Frame, NMD, Bypass Splicing, Ancestral State)** | **100% VERIFIED.** Exact GRCh38 translation confirms 486 aa PTC (530 nt to last junction, 4 downstream junctions -> textbook NMD), 932 aa deletion allele (`Q86TD4-1`), 857 aa upstream bypass isoform (`chr16:4206953`, removing 226 bp / 75 aa), and ancestral 4-G state in 10/10 non-human primates (Ensembl EPO). | **FUNCTIONALLY MITIGATED.** The excised 75-aa internal segment (residues 405–479) is a poorly conserved (34.7% mouse, 38.7% rabbit vs 94.0% shared C-term), disordered acidic linker carrying only 12.5% of the long exon's negative charge ($-13$ of $-104$). |
| **`ev-genotypes` (gnomAD v4.1 Frequencies, Homozygotes, HWE, QC)** | **100% VERIFIED TO THE DIGIT.** Genomes: $17,298 / 75,984$ (`22.77%`), $\text{AF}_{\text{ref}} = 45.52\%$, AFR `6.19%`, NFE `26.47%`, SAS `39.42%`, EAS `52.27%`; Exomes: `30.25%` of `152,292`; no compensating frameshift $>0.00018$; `rs201805957` homozygotes $= 63$. | **NO CALLING ARTIFACT, BUT STRONG EVIDENCE OF NEUTRALITY.** WGS QC is pristine (`AS_VQSLOD=21.64`, `AS_MQ=60.0`, `31.7x`) and every unadmixed ancestry group is in clean HWE (zero homozygote depletion, even at 64–82% homozygosity in JPT/Yakut/Pima). **Two red-team hits:** (1) Exome `30.25%` is distorted by capture-kit ascertainment (only `20.8%` of gnomAD exomes cover this non-MANE exon, enriching SAS 6-fold); (2) **`rs201805957` (`p.Q176*`)** lies **687 bp upstream of the bypass 5'SS** and **cannot be bypassed by splicing** — 63 healthy human *complete long-form knockouts* exist (3.39% AF in SAS), alongside `pLI = 0.0001`, `LOEUF = 0.825`, and 0 Pathogenic variants in ClinVar. |
| **`ev-splicing` (GTEx v10 eQTL, sQTL, Junctions, Cis-Pleiotropy)** | **STRONGLY CONFIRMED & STRENGTHENED.** In GTEx v10 Skeletal Muscle ($N=816$), `rs58255304` is literally the **#1 lead sQTL** for full-exon inclusion ($p = 2.43 \times 10^{-305}$, $\text{NES}=+1.399$; Open Targets SuSiE **`CS=1`, `PIP=0.9999`**) AND upstream bypass splicing ($p = 7.26 \times 10^{-171}$, $\text{NES}=-1.120$, confirming *increased* bypass on the ref allele). It is also #1 for bypass splicing in Heart LV ($p=4.23 \times 10^{-19}$) and Heart AA ($p=4.80 \times 10^{-28}$). | **NO NEIGHBORING-GENE PLEIOTROPY, BUT TOTAL EXPRESSION IS BUFFERED.** Across all 50+ GTEx tissues, `rs58255304` affects **zero neighboring genes**. However, the short 473-aa isoform accounts for **~85–90%** of *SRL* splice junctions in Heart LV and Muscle, and total *SRL* expression (eQTL) is **completely null in Muscle** ($p=0.339$, $\text{NES}=-0.020$) and tiny in Heart LV ($\text{NES}=+0.083$). In FUSION Muscle ($N=288$), bypass splicing fine-maps slightly higher to missense `rs9924822` (`PIP=0.298`) than `rs58255304` (`PIP=0.176`). |
| **`ev-traits` (QRS, Heart Rate, HCM, Proteomics, Colocalization)** | **NUMBERS REPRODUCED, BUT CAUSAL & CLINICAL INTERPRETATION SEVERELY WEAKENED.** Exact `H4 = 0.9963` (Heart LV exon QTL vs QRS `GCST90179162`) reproduced. | **FIVE MAJOR RED-TEAM ATTACKS SUCCEED:** (1) `H4=0.996` relies on **PICS (lead variant + LD only, no full QRS sumstats)** where `rs58255304` has `PIP=0.240` (`CS=18`, `CLPP=0.204`); (2) **Heart Rate (MVP, UKB) and HCM (MTAG) fine-map 5–13 kb upstream** (`rs8046884`, `rs9930802`, `rs28575249`, `rs60533028`), giving `rs58255304` only **`PIP = 1.0%–4.1%`** and **`CLPP = 0.7%–3.5%`** despite inflated `H4=0.88–0.97`; (3) **ZERO clinical replication** in pure HCM (Tadros 2025, 5,900 cases), FinnGen R12 HCM/Cardiomyopathy/Heart Failure (37,653 cases)/AF (63,532 cases), and **absent in Multi-ancestry QRS** (`GCST90179161`, where the chr16p13.3 hit jumps 184 kb to unlinked `rs4786487` at `VASN/CORO7`); (4) **Affinity proteomics paradox SOLVED:** Fenland SomaScan (`GCST90249653`, $p=5 \times 10^{-43}$) fine-maps to **`CS=1, PIP=0.9993` on missense `rs9922726` (`p.S296A`, $r^2=0.723$)** — a classic PAV aptamer-binding artifact excluding `rs58255304`; (5) **Unreported trans-pQTL for `ITGB6`** ($p=5 \times 10^{-28}$ Koprulu 2026; $p=7.7 \times 10^{-15}$ UKB-PPP Olink) colocalizes **more strongly** (`CLPP=0.285`) than QRS and favors missense `rs9924822` (`PIP=0.494`). |

**Bottom Line:** The **molecular & transcriptomic core** of Conjecture #281 — that GRCh38 carries a common human-derived +1G frameshift (`rs58255304`) in the *SRL* long-form exon causing NMD of full-exon transcripts and partial rescue via an upstream 5' splice site (`chr16:4206953`) encoding an 857-aa shortened long isoform — **survives every technical and statistical red-team attack** (no sequencing artifact, no HWE anomaly, no neighboring-gene cis-eQTL confounder, and decisive `PIP = 0.9999` fine-mapping in GTEx v10 skeletal muscle). However, the **physiological and clinical significance claims are substantially over-extended**: the variant appears **largely functionally neutral / buffered** (85–90% short isoform, 87.5% acidic charge retained in the 857-aa bypass form, 63 healthy complete long-form knockouts via `rs201805957 p.Q176*`, zero clinical disease replication in FinnGen/pure HCM), and the multi-trait cardiac colocalization (`HR`, `HCM MTAG`, `AF`) suffers from **severe `COLOC_PIP_ECAVIAR` $H_4$ inflation** over a distinct upstream intron-1 signal (`rs58255304` variant-level `CLPP = 0.7%–3.5%`).

---

## Module 1: Exact Sequence, Reading Frame, Splicing Motifs & Evolutionary Audit (`ev-frame`)

### 1.1 Independent GRCh38 DNA Reconstruction & Translation
Querying live GRCh38 sequence (`chr16:4,189,000–4,243,000`, Ensembl REST) and gene structure for *SRL* (`ENSG00000185739`, minus strand, `chr16:4,189,369–4,242,283`, 21 annotated transcripts; MANE Select / canonical = `ENST00000399609.7` / `NM_001098814`):

- **Exact genomic context of `rs58255304` (`chr16:4,206,754`, `TC>T` on plus strand):**
  - Plus strand (`4206750–4206765`): `TCCCT[CCCCC]TGATGT` (5 cytosines at `4206755–4206759`; `4206754–4206755 = TC`).
  - Minus strand (`4206765–4206750`, coding strand): `ACATCA[GGGGG]AGGGA` (**5 guanines** in GRCh38 reference; **4 guanines** in the `rs58255304` deletion allele).
- **Exact long-form exon boundaries (`ENST00000572111.1`, NMD-annotated):**
  - Exon 1: `chr16:4,242,007–4,242,075` (ATG starts at `chr16:4,242,067` on minus strand).
  - Exon 2 (long-form unique exon, full): `chr16:4,206,727–4,208,104` (**1,378 bp** — not divisible by 3: $1378 \equiv 1 \pmod 3$).
  - Exon 3 (first shared downstream exon): `chr16:4,204,533–4,204,634` (102 bp).
- **Exact upstream bypass 5' splice site (matched directly against RefSeq `NM_001435440` and Ensembl `ENST00000990818.1`):**
  - Bypass Exon 2: `chr16:4,206,953–4,208,104` (**1,152 bp** — divisible by 3: $1152 = 384 \times 3$).
  - Removes exactly **226 bp** from the 3' end of the long exon, placing `rs58255304` (`4206755`) **198 bp downstream of the bypass 5'SS** (completely excised into the intron) and **28 bp upstream of the full-exon 5'SS** (`4206727`).
  - Note: Ensembl also annotates a minor secondary upstream bypass 5'SS at `chr16:4,206,989–4,208,104` (`ENST00001030349.1`, 1,116 bp, encoding **845 aa**).

| Transcript / Allele Model | Exon 2 Coordinates (Length) | Predicted Protein Length | Stop Codon & Genomic Site | Exon of Stop | Distance to Next / Last Exon Junction | 55-nt NMD Rule? | Matches Reference? |
|---|---|---|---|---|---|---|---|
| **GRCh38 Ref (5G) + Full Exon** (`ENST00000572111.1`) | `4,206,727–4,208,104` (1,378 bp) | **486 aa** | `TGA` at `chr16:4,204,615` | Exon 3 / 7 | **83 nt** to next / **530 nt** to last (4 downstream junctions) | **YES (textbook NMD)** | Exact match to Conjecture #281 (`486` aa) & Ensembl NMD |
| **Deletion Allele (`rs58255304`, 4G) + Full Exon** | `4,206,727–4,208,104` (1,377 bp) | **932 aa** | `TAG` at `chr16:4,192,155` | Exon 7 / 7 | Terminal exon (`-809 nt`) | No | Exact match to Conjecture #281 (`932` aa) & UniProt `Q86TD4-1` (932 aa) |
| **GRCh38 Ref (5G) + Upstream Bypass 5'SS** (`NM_001435440` / `ENST00000990818.1`) | `4,206,953–4,208,104` (1,152 bp) | **857 aa** | `TAG` at `chr16:4,192,155` | Exon 7 / 7 | Terminal exon (`-809 nt`) | No | Exact match to Conjecture #281 (`857` aa) & `NP_001422369.1` |
| **Canonical Short Isoform** (`ENST00000399609.7` / `NM_001098814`) | Skips Exon 2 entirely | **473 aa** | `TAG` at `chr16:4,192,155` | Exon 6 / 6 | Terminal exon (`-809 nt`) | No | Exact match to UniProt `Q86TD4-2` (473 aa, ~53 kDa) |

- **5' Splice Donor Motif Audit (3 exonic | 6 intronic bases, minus strand):**
  - Full-exon 5'SS (`chr16:4206727`): `AGG|GTAGGA` (non-canonical `+4G`, `+6A`; canonical consensus `CAG|GTAAGT`).
  - Bypass 5'SS (`chr16:4206953`): `AAG|GTGGGG` (canonical `GT`, G-rich downstream intronic run `+3G,+4G,+5G,+6G`).
  - Mechanistic plausibility: `rs58255304` sits just 28 bp upstream of the weak `+4G` full-exon donor, extending a G-run (`GGGG -> GGGGG`), which matches the conjecture's mechanistic hypothesis (hnRNP H/F-mediated exonic splicing silencing favoring the upstream competing 5'SS).
- **UniProt `CAD89901.1` Verification:** UniProt `Q86TD4` indeed flags `CAD89901.1` with `SEQUENCE CAUTION: Frameshift` (485 aa; note it is 1 aa shorter at the N-terminus because the cDNA clone begins at Leu5 rather than Met1 and terminates in the exact same frameshifted C-terminal tail `...AVLGFLLVNQLVS`).

### 1.2 Primate Ancestral State & Red-Team Conservation Audit of the Excised 75-aa Segment
1. **Ancestral state (100% CONFIRMED):** In Ensembl Compara EPO primate whole-genome alignment across `chr16:4,206,730–4,206,775`, **10 of 10 non-human primates** (*Pan paniscus*, *Pan troglodytes*, *Gorilla gorilla*, *Pongo abelii*, *Nomascus leucogenys*, *Chlorocebus sabaeus*, *Macaca fascicularis*, *Macaca mulatta*, *Microcebus murinus*, plus all ancestral reconstructed nodes) carry **4 cytosines (`TCC-CCT` on plus strand = 4 guanines on minus strand)**. Only *Homo sapiens* GRCh38 carries the derived 5th base (`TCCCCCT`).
2. **RED-TEAM FINDING — Low Evolutionary Constraint & Minimal Charge Loss in the Excised 75-aa Segment:**
   - The bypass isoform (`857 aa`) differs from the full long form (`932 aa`) solely by excising **75 internal residues (aa 405–479)**:
     `GGDPQEAREPQEAREPQEGAELPEATGTTSHRDRGAQPGPEELNTESMGSETLDMKAEEPEEGHQGRESPIIVAQ`
   - Composition analysis reveals this is a **low-complexity, proline/glycine/serine-rich (28.0%) acidic linker (25.3% D+E, net charge $-13$)** containing a tandem `EPQEAR` repeat.
   - Across the entire 463-aa long-form-unique acidic domain (aa 18–480: 26.8% D+E, net charge **$-104$**), the excised 75-aa segment accounts for only **12.5% of the net negative $Ca^{2+}$-binding charge** ($-13 / -104$), leaving **87.5%** of the acidic $Ca^{2+}$-binding tail and **100%** of the conserved C-terminal domain (shared with the 473-aa short form) intact.
   - Direct ortholog comparison against true full-length long isoforms (**Mouse `Q7TQ48-1` = 910 aa**, **Rabbit `P13666-1` = 908 aa**, **Rhesus `XP_028697439.1` = 974 aa**, **Crab-eating macaque `XP_073884839.1` = 980 aa**):

| Ortholog (Long Isoform) | Excised 75-aa Segment Identity | Last 30-aa Tail Around `rs58255304` Identity | Conserved C-Terminal 100-aa Domain Identity |
|---|---|---|---|
| Rhesus macaque (`XP_028697439.1`, 974 aa) | 82.7% | — | **99.0%** |
| Crab-eating macaque (`XP_073884839.1`, 980 aa) | 82.7% | — | **99.0%** |
| Rabbit (`P13666-1`, 908 aa) | **38.7%** | 60.0% | **94.0%** |
| Mouse (`Q7TQ48-1`, 910 aa) | **34.7%** | 40.0% | **94.0%** |

   - **Takeaway:** While the shared C-terminal domain is under intense purifying selection (**94% identity across mammals**), the excised 75-aa segment is a rapidly diverging, repeat-rich acidic spacer (**35–39% mammalian identity**). Losing this segment in the 857-aa bypass protein is far milder than losing a structured functional domain.

---

## Module 2: Population Genetics, HWE, QC Artifacts & Human Knockouts (`ev-genotypes`)

### 2.1 Exact Re-Measurement of gnomAD v4.1 Counts & Sequencing QC Audit
Querying live gnomAD v4.1 GraphQL (`dataset: gnomad_r4`) for `16-4206754-TC-T` (`rs58255304`):

- **Exact Count Match:** Every reported number in Conjecture #281 matches gnomAD v4.1 exactly:
  - Genomes: `N = 75,984`, `AF_ref = 0.4552` (45.5%), `AF_del = 0.5448`, `HomRef = 17,298` (**`22.77%`**, reported `22.8%`).
  - Exomes: `N = 152,292`, `AF_ref = 0.5427`, `HomRef = 46,065` (**`30.25%`**, reported `30.2%`).
- **Sequencing Quality & Homopolymer Calling Artifact Audit (RED-TEAM ATTACK FAILED):**
  - `FILTER = PASS` (`[]`) and `flags = []` in both genomes and exomes.
  - **Genome QC:** `AS_VQSLOD = 21.64`, `AS_MQ = 60.00`, `AS_QD = 21.26`, `AS_FS = 0.0`, `AS_SOR = 0.703`, `AS_MQRankSum = -0.027`, `AS_ReadPosRankSum = -0.015`, mean coverage = `31.72x` (`99.87% >= 10x`, `93.35% >= 20x`).
  - **Exome QC:** `AS_VQSLOD = 7.40`, `AS_MQ = 60.00`, `AS_QD = 18.80`, `AS_FS = 0.564`, `AS_SOR = 0.751`, `AS_ReadPosRankSum = +0.087`.
  - **Conclusion:** Despite sitting in a 5-G/4-G homopolymer, short-read indel calling at `rs58255304` in WGS is technically spotless.

### 2.2 Hardy-Weinberg Equilibrium (HWE) Audit Across Ancestries & Subpopulations
Exact Wigginton et al. (2005) HWE tests and Wright's $F_{IS} = 1 - H_{\text{obs}}/H_{\text{exp}}$ for `rs58255304` in gnomAD v4.1 Genomes and Exomes:

| Dataset / Ancestry | $N$ | $\text{AF}_{\text{ref}}$ (Frameshift) | Obs HomRef | Obs HomRef % | Exp HomRef % | $F_{IS}$ | $\chi^2_{\text{HWE}}$ | Exact $P_{\text{HWE}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Genomes — Overall** | 75,984 | 0.4552 | 17,298 | **22.77%** | 20.72% | +0.0824 | 516.7 | $4.29 \times 10^{-114}$ *(Wahlund)* |
| Genomes — **AFR** | 20,727 | 0.2449 | 1,282 | **6.19%** | 6.00% | +0.0103 | 2.189 | 0.138 |
| Genomes — **NFE** | 33,957 | 0.5134 | 8,989 | **26.47%** | 26.36% | +0.0045 | 0.686 | 0.409 |
| Genomes — **SAS** | 2,410 | 0.6201 | 950 | **39.42%** | 38.46% | +0.0409 | 4.033 | 0.047 *(slight excess)* |
| Genomes — **EAS** | 2,581 | 0.7212 | 1,349 | **52.27%** | 52.02% | +0.0124 | 0.396 | 0.525 |
| Genomes — **AMR** | 7,641 | 0.5491 | 2,323 | **30.40%** | 30.15% | +0.0102 | 0.799 | 0.380 |
| Genomes — **FIN** | 5,275 | 0.5462 | 1,562 | **29.61%** | 29.83% | -0.0088 | 0.407 | 0.541 |
| Genomes — **ASJ** | 1,735 | 0.5458 | 522 | **30.09%** | 29.79% | +0.0119 | 0.245 | 0.628 |
| Genomes — **MID** | 147 | 0.3061 | 16 | 10.88% | 9.37% | +0.0712 | 0.746 | 0.437 |
| Genomes — **AMI** | 455 | 0.3714 | 69 | 15.16% | 13.80% | +0.0586 | 1.564 | 0.228 |
| **Exomes — Overall** | 152,292 | 0.5427 | 46,065 | **30.25%** | 29.46% | +0.0318 | 154.0 | $1.97 \times 10^{-35}$ *(Wahlund)* |
| Exomes — **NFE** | 79,493 | 0.5153 | 21,097 | 26.54% | 26.55% | -0.0004 | 0.012 | 0.915 |
| Exomes — **AFR** | 4,314 | 0.2580 | 295 | 6.84% | 6.66% | +0.0095 | 0.390 | 0.525 |
| Exomes — **EAS** | 4,605 | 0.7245 | 2,423 | 52.62% | 52.50% | +0.0061 | 0.170 | 0.685 |
| Exomes — **SAS** | 29,872 | 0.6071 | 11,204 | 37.51% | 36.86% | +0.0270 | 21.826 | $3.02 \times 10^{-6}$ *(endogamy)* |
| Exomes — **AMR** | 13,640 | 0.6262 | 5,461 | 40.04% | 39.22% | +0.0350 | 16.668 | $4.52 \times 10^{-5}$ *(substructure)* |

- **HWE Verdict:** **ZERO depletion of reference homozygotes anywhere.** The overall $P = 4.3 \times 10^{-114}$ ($F_{IS} = +0.082$) is pure cross-population Wahlund effect driven by massive geographic allele-frequency differentiation (from `0.0%` in HGDP Mbuti and `1.2%` HomRef in 1000G LWK to **`63.7%` HomRef in 1000G Japanese**, **`70.4%` in HGDP Japanese**, **`80.0%` in Northern Han & Yakut**, and **`81.8%` in Pima**). The slight homozygote *excess* in Exome SAS ($F_{IS}=+0.027, P=3.0\times 10^{-6}$) and Exome AMR ($F_{IS}=+0.035, P=4.5\times 10^{-5}$) is identically mirrored by the non-homopolymer SNP `rs9924822` (Exome SAS $P=2.1\times 10^{-6}$; AMR $P=3.6\times 10^{-5}$), confirming population substructure/endogamy rather than indel genotyping bias or purifying selection.

### 2.3 Red-Team Discoveries in `ev-genotypes`
1. **Exome Capture-Kit Ascertainment Bias Explains the 22.8% $\to$ 30.2% Jump:**
   - Only **`20.8%`** of gnomAD v4 exomes have $\ge 10\times$ coverage at `rs58255304` (`152,292 / ~730,947`), because the long-form exon is absent from the MANE Select short transcript (`ENST00000399609.7`/`NM_001098814`) and excluded from ~79% of exome capture designs.
   - The ~21% of exomes that happen to capture this exon have a markedly shifted ancestry composition (**SAS = 19.6%** vs 3.2% in genomes; **AFR = 2.8%** vs 27.3% in genomes), which accounts for the jump from 22.8% to 30.25% reference homozygotes (and triggers gnomAD's `discrepant_frequencies` filter on the tightly linked `rs9924822` joint call).
2. **Independent Exon-Wide Reclassification Confirms No Compensating Indels, But Exposes `rs201805957` (`p.Q176*`) as an Un-Bypassable Human Knockout:**
   - Across all **1,218** gnomAD v4 variants in `chr16:4,206,727–4,208,104`, we independently reclassified every variant in the 932-aa deletion-allele frame:
     - **Compensating frameshift check:** The highest-frequency non-`rs58255304` frameshift in the exon is `16-4206963-CT-C` (`rs780706618`) at $\text{AF} = 0.00018$ (`0` homozygotes) — exactly matching the conjecture's ceiling ($\le 0.0002$).
     - **CRITICAL RED-TEAM HIT — `rs201805957` (`16-4207640-G-A`):** Maps precisely to **`p.Q176*`** (`CAG -> TAG`, residue 176/932), located **687 bp UPSTREAM** of the bypass 5' splice site (`chr16:4,206,953`). **Crucially, unlike `rs58255304`, `rs201805957` CANNOT be bypassed by upstream splicing!** It truncates **both** the 932-aa full long form AND the 857-aa bypass long form, leaving *only* the 473-aa short form.
     - Yet `rs201805957` has **$\text{AF} = 3.39\%$ in South Asians (`SAS`)** and **63 healthy homozygotes in gnomAD v4** (`7` genomes + `56` exomes; `62` SAS + `1` remaining; `62` observed vs `35.5` expected in SAS — zero purifying depletion!).
3. **Whole-Gene Constraint & ClinVar Audit:**
   - gnomAD v4 gene constraint for *SRL* (MANE `ENST00000399609`): **`pLI = 0.000105`**, **`LOEUF = 0.825`** (`obs/exp LoF = 23 / 39.5 = 0.582`), **`mis_z = 0.273`** (`oe_mis = 0.974`).
   - Whole-gene ClinVar (`chr16:4,189,369–4,242,283`): **68 variants total — 0 Pathogenic, 0 Likely Pathogenic** (64 VUS, 2 Benign, 2 Likely benign; 0 ClinVar entries inside the long-form exon itself).

---

## Module 3: Live GTEx v10 Splicing, Expression, Junction & Pleiotropy Audit (`ev-splicing`)

### 3.1 Tissue Specificity & Isoform Stoichiometry (Median Junction Expression)
GTEx v10 `medianGeneExpression` confirms striated-muscle specificity: **Muscle_Skeletal = 241.10 TPM**, **Heart_Left_Ventricle = 169.10 TPM**, **Heart_Atrial_Appendage = 142.93 TPM** (next highest: Artery_Tibial 24.87, Artery_Coronary 14.33; all other tissues $<6$ TPM).

However, GTEx v10 `medianJunctionExpression` exposes a major **isoform-stoichiometry buffer**:

| Tissue | Short-Form Skipping Junction (`4204635–4242006`) | Long-Exon 3'SS Inclusion (`4208105–4242006`) | Long-Exon Full 5'SS (`4204635–4206726`) | Population-Median Short-Form Fraction |
|---|---:|---:|---:|---:|
| **Heart Left Ventricle** | **122.0** | 14.0 | 6.0 | **~90%** (`122 / [122+14]`) |
| **Heart Atrial Appendage** | **115.0** | 14.0 | 14.0 | **~89%** (`115 / [115+14]`) |
| **Muscle Skeletal** | **315.0** | 45.0 | 46.0 | **~87.5%** (`315 / [315+45]`) |

Even in the general population (mixture of reference and deletion alleles), **87–90% of all *SRL* mRNA transcripts skip the long exon completely** and produce the canonical 473-aa short isoform (~53 kDa).

### 3.2 Total Gene eQTL vs Splicing QTL (GTEx v10) — Decisive Confirmation of `rs58255304` on Splicing, Null Effect on Total Expression
- **Total *SRL* Gene Expression (`dyneqtl` for `rs58255304`, alt = `T` deletion allele):**
  - **Muscle_Skeletal ($N=816$):** **COMPLETELY NULL** ($P = 0.339$, $\text{NES} = -0.0199$, $t = -0.956$; independent lead eQTL is `rs11640587` at $P = 6.28 \times 10^{-9}$, $\text{NES} = -0.125$).
  - **Heart_Left_Ventricle ($N=450$):** Weak ($P = 1.28 \times 10^{-5}$, $\text{NES} = +0.0831$; lead eQTL `rs6500589`, $P = 1.45 \times 10^{-7}$).
  - **Heart_Atrial_Appendage ($N=460$):** Weak ($P = 1.21 \times 10^{-5}$, $\text{NES} = +0.0825$; lead eQTL `rs10852642`, $P = 6.81 \times 10^{-11}$).
- **Splicing QTLs (`singleTissueSqtl`, GTEx v10; alt = `T` deletion allele; note GTEx API leaves `snpId=None` for the indel `chr16_4206754_TC_T_b38`):**

| Tissue | LeafCutter Intron Junction (Biological Meaning) | `rs58255304` Rank | `rs58255304` $P$ | `rs58255304` NES (Del vs Ref) | `rs9924822` Rank ($P$) | Interpretation (Ref Frameshift Allele Effect) |
|---|---|---:|---:|---:|---|---|
| **Muscle Skeletal** | `4204634:4206727` (Full long exon 5'SS) | **1 / 178** | **$2.43 \times 10^{-305}$** | **+1.399** | 2 / 178 ($1.08 \times 10^{-300}$) | Massive **LOSS** of full-exon mRNA on Ref allele (**$5\times$ orders of magnitude stronger for frameshift!**) |
| **Muscle Skeletal** | `4204634:4206953` (Upstream **bypass** 5'SS) | **1 / 103** | **$7.26 \times 10^{-171}$** | **-1.120** | 2 / 103 ($8.40 \times 10^{-169}$) | Massive **GAIN** of bypass-spliced mRNA on Ref allele |
| **Muscle Skeletal** | `4204634:4242007` (Short-form exon skipping) | **1 / 129** | **$3.18 \times 10^{-131}$** | **-1.076** | 2 / 129 ($8.19 \times 10^{-130}$) | **INCREASED** short-form skipping fraction on Ref allele |
| **Muscle Skeletal** | `4208104:4242007` (Long exon 3'SS inclusion) | **1 / 106** | **$9.54 \times 10^{-129}$** | **+1.072** | 2 / 106 ($2.04 \times 10^{-128}$) | Net **LOSS** of total long-exon inclusion on Ref allele |
| **Heart Atrial App.** | `4204634:4206727` (Full long exon 5'SS) | **1 / 87** | **$9.60 \times 10^{-119}$** | **+1.280** | 2 / 87 ($3.01 \times 10^{-118}$) | Massive **LOSS** of full-exon mRNA on Ref allele |
| **Heart Atrial App.** | `4204634:4206953` (Upstream **bypass** 5'SS) | **1 / 70** | **$4.80 \times 10^{-28}$** | **-0.542** | 3 / 70 ($8.84 \times 10^{-28}$) | **GAIN** of bypass-spliced mRNA on Ref allele |
| **Heart Left Vent.** | `4204634:4206727` (Full long exon 5'SS) | 2 / 74 | $5.63 \times 10^{-60}$ | +1.020 | **1 / 74** ($1.99 \times 10^{-60}$) | Virtually tied between `rs9924822` & `rs58255304` |
| **Heart Left Vent.** | `4204634:4206953` (Upstream **bypass** 5'SS) | **1 / 40** | **$4.23 \times 10^{-19}$** | **-0.331** | 2 / 40 ($4.85 \times 10^{-19}$) | **GAIN** of bypass-spliced mRNA on Ref allele |
| **Heart Left Vent.** | `4204634:4242007` (Short-form exon skipping) | 10 / 62 | $1.06 \times 10^{-32}$ | -0.690 | 9 / 62 ($6.67 \times 10^{-33}$) | **RED-TEAM NOTE:** Lead is `rs889807` ($5.40 \times 10^{-34}$), 68 bp upstream of exon 2's 3'SS! |

- **Statistical Fine-Mapping (Open Targets v4 / eQTL Catalogue GTEx v10 SuSiE):**
  - `gtex-v10_majiq_muscle_...4204634-4206727`: **`CS = 1`, `rs58255304 PIP = 0.99993`** ($P = 8.93 \times 10^{-243}$).
  - `gtex-v10_leafcutter_muscle_16_4204634_4206727`: **`CS = 1`, `rs58255304 PIP = 0.99927`** ($P = 1.60 \times 10^{-254}$).
  - `gtex-v10_tx_muscle_enst00000572111`: **`CS = 1`, `rs58255304 PIP = 0.98862`** ($P = 5.15 \times 10^{-222}$).
  - `gtex-v10_exon_heart_left_ventricle`: `CS = 2`, `rs58255304 PIP = 0.6628` vs `rs9924822 PIP = 0.3371` ($P = 1.99 \times 10^{-52}$).
  - *Caveat on bypass splicing specifically:* In the smaller independent FUSION skeletal muscle cohort ($N=288$, `fusion_leafcutter_muscle_naive_16_4204634_4206953`), SuSiE fine-mapping of the bypass junction ($P = 7.54 \times 10^{-28}$, $\beta = -0.798$) yields a 5-variant credible set favoring missense `rs9924822` (`PIP = 0.298`) over `rs1862862` (`0.191`) and `rs58255304` (`0.176`), consistent with the conjecture's own cautious limitation that separating `rs58255304` from `rs9924822` specifically for the *bypass* shift requires experimental minigene validation (though GTEx v10's larger $N=816$ muscle cohort puts `rs58255304` #1 by 2 orders of magnitude on the bypass junction as well).

### 3.3 Cross-Gene Cis-Pleiotropy Red-Team Attack (FAILED TO BREAK CONJECTURE)
Querying GTEx v10 `singleTissueEqtl` and `singleTissueSqtl` for `chr16_4206754_TC_T_b38` (`rs58255304`) and `chr16_4207285_T_C_b38` (`rs9924822`) across **ALL genes and ALL 50+ GTEx tissues**:
- **Significant eQTL genes:** **ONLY `SRL`** (4 tissues; best Testis $P = 5.73 \times 10^{-6}$). **ZERO** eQTLs for any neighboring chr16p13.3 gene (`ADCY9` 90 kb away, `TFAP4` 50 kb, `GLIS2` 108 kb, `PAM16` 124 kb, `CORO7` 148 kb, `VASN` 165 kb).
- **Significant sQTL genes:** **ONLY `SRL`** (21 tissue-intron pairs; best Muscle Skeletal $P = 2.43 \times 10^{-305}$). **ZERO** neighboring genes affected.
- **Verdict:** Neighboring-gene cis-regulatory confounding is decisively **ruled out**.

---

## Module 4: Red-Team Attack on LD, Fine-Mapping, Colocalization, Proteomics & Clinical Phenotypes (`ev-traits`)

### 4.1 Cross-Ancestry LD Architecture Around `rs58255304` (1000 Genomes Phase 3, Ensembl LD)
All **20 EUR proxies with $r^2 \ge 0.80$** lie exclusively inside *SRL* (`chr16:4,205,353–4,219,557`, spanning 14.2 kb), splitting into **two clear sub-clusters**:

1. **Core Frameshift / Missense Quartet ($r^2 = 0.965–0.992$ in EUR):**
   - `rs58255304` (`chr16:4206754`, frameshift `TC>T`)
   - `rs5815197` (`chr16:4205569`, $-1,185$ bp, intronic `GGGGGG>GGGGG`, EUR $r^2=0.9921, D'=1.000$; AFR $r^2=0.622$)
   - `rs9924822` (`chr16:4207285`, $+531$ bp, **missense `p.N294S`** in long exon, EUR $r^2=0.9881$, **AFR $r^2=0.9956$, EAS $r^2=0.9955$, SAS $r^2=1.0000$**!)
   - `rs1862862` (`chr16:4205353`, $-1,401$ bp, intronic `C>G`, EUR $r^2=0.9648, D'=1.000$; AFR $r^2=0.622$)
   - *(Notice that even in African ancestry, `rs9924822` [`p.N294S`] and `rs9922726` [`p.S296A`, AFR $r^2=0.9912$, EUR $r^2=0.7230$] remain locked in $>0.99$ LD with `rs58255304`!)*
2. **Upstream Intron-1 Cluster ($r^2 = 0.818–0.865$ in EUR, $r^2 = 0.54–0.71$ in AFR):**
   - 16 intronic variants spanning `chr16:4,208,172–4,219,557`, including `rs889807` (`4208172`, $r^2=0.8520$, 68 bp upstream of exon 2 3'SS), `rs60533028` (`4211781`, $r^2=0.8616$), `rs58192144` (`4212337`, $r^2=0.8539$), `rs28575249` (`4216061`, $r^2=0.8217$), `rs9930802` (`4216787`, $r^2=0.8252$), and `rs8046884` (`4219557`, $r^2=0.8176$).

### 4.2 Attack #1 — `H4 = 0.996` Inflation & Separation of Upstream Intron-1 Cardiac Signals
Auditing every GWAS credible set containing `rs58255304` in Open Targets Platform v4 exposes **critical statistical weaknesses** hidden behind the conjecture's headline $H_4 = 0.996$:

| GWAS Study & Trait | Sample Size | Lead Variant (Position) | $P$-value ($\beta$) | Fine-Mapping Method & CS Size | `rs58255304` PIP | Top Variant PIP | Heart LV Exon QTL `H4` | Heart LV Exon QTL `CLPP` |
|---|---|---|---|---|---:|---:|---:|---:|
| **`GCST90179162`** QRS duration (Young 2022, **EUR only**) | 212,199 | **`rs58255304`** (`4,206,754`) | $2.0 \times 10^{-12}$ (+0.0267 SD) | **PICS (lead+LD only!)**, CS = 18 | **0.2401** | `rs58255304` (0.240) | **0.9963** | **0.2038** |
| **`GCST90860250`** Circulating **ITGB6** (Koprulu 2026) | 49,730 | **`rs9924822`** (`4,207,285`) | **$5.0 \times 10^{-28}$** (-0.0636) | PICS, CS = 9 | 0.1794 | `rs9924822` (**0.494**) | **0.9977** | **0.2854** |
| **`GCST90476338`** Mean Heart Rate (MVP, Verma 2024) | 425,748 | **`rs9930802`** (`4,216,787`, +10 kb) | $8.6 \times 10^{-22}$ (-0.0122) | **SuSiE-inf**, CS = 19 | **0.0410** | `rs9930802` (0.081) | 0.9739 | **0.0349** |
| **`GCST90691730`** Pulse Rate (Pan-UKB, Karczewski 2025) | 396,667 | **`rs60533028`** (`4,211,781`, +5 kb) | $1.9 \times 10^{-11}$ (-0.0097) | **SuSiE-inf**, CS = 16 | **0.0141** | `rs60533028` (0.113) | 0.9555 | **0.0202** |
| **`GCST90435257`** **HCM (MTAG only)** (Tadros 2025) | $N_{\text{eff}}=28,106$ | **`rs28575249`** (`4,216,061`, +9.3 kb) | $8.0 \times 10^{-10}$ (-0.1217) | PICS, CS = 21 | **0.0116** | `rs28575249` (0.166) | 0.8899 | **0.0077** |
| **`GCST90476334`** Max Heart Rate (MVP, Verma 2024) | 425,748 | **`rs8046884`** (`4,219,557`, +12.8 kb) | $1.0 \times 10^{-13}$ (-0.0096) | **SuSiE-inf**, CS = 19 | **0.0102** | `rs8046884` (0.195) | 0.8765 | **0.0067** |
| **`GCST90624412`** Atrial Fibrillation (Yuan 2025) | 1,840,341 (228,926 cases) | **`rs11640587`** (`4,214,222`, $r^2=0.537$) | $1.2 \times 10^{-7}$ *(not GWS!)* | SuSiE-inf, CS = 21 | — | `rs11640587` | 0.9495 | **0.0176** *(vs **0.341** with total-SRL eQTL!)* |

**Key Red-Team Findings from Table Above:**
1. **QRS `H4 = 0.9963` is PICS-derived (no full summary statistics):** Open Targets computed the QRS credible set (`CS = 18`) via **PICS** from the single lead SNP `rs58255304` and 1000G LD alone (all other 17 variants have `p = None`). Even with `rs58255304` fixed as the lead, `rs58255304` holds only **`PIP = 0.240`** (76% of the posterior lies on 17 linked variants: `rs9924822` `0.132`, `rs5815197` `0.119`, `rs1862862` `0.108`, etc.), yielding a modest variant-level `CLPP = 0.204` (`0.240` in muscle).
2. **Severe `COLOC_PIP_ECAVIAR` $H_4$ Inflation Masks a Distinct Upstream Intron-1 Signal:** For **all four** large full-summary-statistics heart-rate / HCM-MTAG studies (MVP $N=425,748$, Pan-UKB $N=396,667$, Tadros MTAG), fine-mapping shifts **5–13 kb upstream** into intron 1 (`rs60533028`, `rs28575249`, `rs9930802`, `rs8046884`), leaving `rs58255304` with only **`1.0%–4.1%` PIP** and **`0.7%–3.5%` CLPP** — yet Open Targets' `COLOC_PIP_ECAVIAR` still reports **`H4 = 0.88–0.97`** because even a 1% CLPP overwhelms the default prior ratio! Treating `H4 >= 0.5` as evidence that `rs58255304` drives heart rate and HCM is statistically misleading.
3. **Atrial Fibrillation is Driven by Total-SRL eQTL (`rs11640587`), Not the Frameshift:** In the massive 1.84M-person AF GWAS (`GCST90624412`, 228,926 cases), the locus does not even reach genome-wide significance ($P = 1.23 \times 10^{-7}$), and its lead (`rs11640587`, EUR $r^2 = 0.537$ with `rs58255304`) is the **CS=1 lead total-*SRL* muscle eQTL** (`CLPP = 0.341`, **19× higher** than `rs58255304`'s `CLPP = 0.018`).

### 4.3 Attack #2 — Zero Clinical Replication Across Pure HCM, FinnGen R12 & Multi-Ancestry QRS
Testing independent large biobanks and pure clinical disease GWAS in Open Targets v4:

| Study | Cohort / Cases | Trait | Hit at *SRL* (`chr16:4.20 Mb`)? |
|---|---|---|---|
| `GCST90435254` (Tadros 2025) | 5,900 cases / 74,259 | **Pure HCM** (65 loci) | **NONE (NULL)** |
| `GCST90435255` (Tadros 2025) | $N=31,190$ | **Sarcomere-positive HCM** (22 loci) | **NONE (NULL)** |
| `GCST90435256` (Tadros 2025) | $N=42,802$ | **Sarcomere-negative HCM** (21 loci) | **NONE (NULL)** |
| `FINNGEN_R12_I9_HYPERTROCARDMYOP` | 1,376 cases / 500,348 | **FinnGen HCM** | **NONE (NULL)** |
| `FINNGEN_R12_I9_CARDMYO` | 7,649 cases / 382,992 | **FinnGen Cardiomyopathy (all)** | **NONE (NULL)** |
| `FINNGEN_R12_I9_CARDMYOHYP` | 653 cases / 375,996 | **FinnGen HOCM** | **NONE (NULL)** |
| `FINNGEN_R12_I9_HEARTFAIL` | **37,653 cases** / 500,348 | **FinnGen Heart Failure (strict)** | **NONE (NULL)** |
| `FINNGEN_R12_I9_AF` | **63,532 cases** / 316,342 | **FinnGen Atrial Fibrillation** | **NONE at *SRL*** *(chr16 hit `rs186918006` is 110 kb away in `GLIS2`)* |
| **`GCST90179161`** (Young 2022) | **252,730 (Multi-ancestry)** | **Multi-ancestry QRS duration** | **ABSENT at *SRL*!** *(chr16p13.3 hit jumps 184 kb to `rs4786487`, `chr16:4,390,396`, $P=3\times 10^{-12}$, `VASN`/`CORO7`, **EUR $r^2 < 0.05$ with `rs58255304`**)* |

- **Clinical Effect Size Context:** Even accepting the EUR-only QRS signal (`GCST90179162`), $-0.21\text{ ms}$ per reference allele represents **$0.23\%$ of a normal ~90 ms QRS complex**, in the **shortening** (faster ventricular depolarization) direction — not clinically pathological conduction slowing (QRS $>120\text{ ms}$). Meanwhile, **zero** hard clinical cardiac endpoints (HCM, cardiomyopathy, heart failure, AF) reach genome-wide significance at *SRL* across FinnGen R12 ($N \le 500,348$) or Tadros et al.'s pure HCM GWAS.

### 4.4 Attack #3 — Resolution of the Discordant Affinity-Assay Proteomics Paradox (`GCST90249653`)
Conjecture #281 noted a troubling contradiction in its Limitations: *"Larger studies using affinity assays found more plasma sarcalumenin, not less, with alleles partly linked to the reference allele."* Our live Open Targets query **completely resolves this paradox**:
- In **Fenland SomaScan (`GCST90249653`, Pietzner et al. 2021, $N=10,708$)**, the cis-pQTL for plasma Sarcalumenin ($P = 5 \times 10^{-43}$, $\beta = -0.186 \pm 0.0135\text{ SD}$ for alt `C`, i.e., **$+0.186\text{ SD}$ higher** for ref `A`) fine-maps to a **1-variant credible set (`CS = 1`, `PIP = 0.9993`) exclusively on `rs9922726` (`16_4207280_A_C`, `p.S296A`)** — completely **excluding `rs58255304` from the credible set**!
- `rs9922726` (`p.S296A`) sits just 5 bp from `rs9924822` (`p.N294S`) inside the long-form exon and is in partial LD with `rs58255304` in EUR ($r^2 = 0.723, D' = 0.990$; AFR/EAS $r^2 = 0.991$).
- **Mechanistic Explanation:** This is a textbook **protein-altering variant (PAV) aptamer-binding epitope artifact**: the SomaScan aptamer binds the `Ser296` (ref `A`) allele more tightly than `Ala296` (alt `C`), producing an apparent $+0.186\text{ SD}$ increase in fluorescence on the haplotype carrying `rs58255304` Ref — directly explaining why SomaScan contradicts MS peptide quantification! (Note: This actually **rescues** the conjecture from the affinity-assay contradiction, while simultaneously proving that missense variants inside this exon create strong proteomic confounding!)

### 4.5 Attack #4 — Unreported Replicated Trans-pQTL for `ITGB6` (Confirms `rs9924822` Confounding)
Our unbiased Open Targets PheWAS uncovered a **striking, completely omitted trans-pQTL** at the exact `rs58255304`/`rs9924822` haplotype:
- **`GCST90860250` (Koprulu et al. 2026, $N=49,730$, "Circulating ITGB6 levels"):** $P = 5 \times 10^{-28}$, $\beta = -0.0636$, `L2G = SRL (0.805)`, `CS = 9`, top variant = **missense `rs9924822` (`p.N294S`, `PIP = 0.4938`)** vs `rs58255304` (`PIP = 0.1794`).
- **Replicated in `UKB_PPP_EUR_ITGB6_P18564_OID20493_v1` ($N=33,084$, Olink):** $P = 7.68 \times 10^{-15}$, `CS = 21`.
- **Higher colocalization than QRS:** `GCST90860250` colocalizes with GTEx v10 Heart LV & Heart AA exon QTLs at **`H4 = 0.9977`, `CLPP = 0.285–0.289`** — substantially stronger than QRS (`CLPP = 0.204`).
- Whether this reflects Olink cross-reactivity with the `p.N294S` missense variant or a genuine *SRL*-to-*ITGB6* trans-effect, it highlights that **missense `rs9924822` (`p.N294S`) remains an active, unseparated biological confounder** of `rs58255304` across all human populations ($r^2 = 0.988–1.000$).

### 4.6 Attack #5 — Missing Allelic-Series Test (`rs201805957 p.Q176*`)
If reduction of long-form sarcalumenin truly drives shorter QRS duration ($-0.21\text{ ms}$), altered heart rate, or HCM protection, then the **independent, un-bypassable complete long-form knockout `rs201805957` (`p.Q176*`)** should produce an **equal or larger** effect in the same direction. Querying Open Targets and GWAS Catalog confirms `rs201805957` has **zero recorded GWAS/ECG/pQTL associations** (`NOT FOUND` in Open Targets), because it is South Asian-specific (`AF = 3.39%` in SAS; virtually absent in EUR). Testing `rs201805957` in South Asian cohorts with ECGs (e.g., Genes & Health, UKB SAS) is the cleanest possible causal falsification test of `ev-traits`.

---

## Summary of Attacks: What Broke vs What Survived

| Red-Team Attack | Result | Exact Evidence |
|---|---|---|
| 1. Reading frame / NMD / bypass calculation error | **FAILED (Conjecture Verified)** | Independent GRCh38 translation reproduces 486 aa (530 nt to last junction), 932 aa (`Q86TD4-1`), 857 aa (`chr16:4206953`), 10/10 non-human primates carry 4-G ancestral allele. |
| 2. Homopolymer indel calling artifact / HWE depletion in gnomAD | **FAILED (Conjecture Verified)** | `FILTER=PASS`, `AS_VQSLOD=21.64`, `AS_MQ=60.0`, `31.7x` WGS; clean HWE in NFE ($P=0.41$), AFR ($P=0.14$), EAS ($P=0.52$), FIN ($P=0.54$), ASJ ($P=0.63$), AMR ($P=0.38$). |
| 3. Neighboring-gene cis-eQTL/sQTL confounding (`TFAP4`, `GLIS2`, `PAM16`, `CORO7`, `VASN`) | **FAILED (Conjecture Verified)** | Across all 50+ GTEx v10 tissues, `rs58255304` affects **only `SRL`**; all 20 EUR proxies ($r^2 \ge 0.80$) lie inside *SRL*. |
| 4. Exome homozygosity (`30.2%`) capture-kit bias | **SUCCEEDED (Minor Artifact Caught)** | Only `20.8%` of gnomAD exomes have $\ge 10\times$ coverage (exon absent from MANE Select), enriching SAS 6-fold (19.6% vs 3.2%). |
| 5. Functional redundancy / clinical benignity | **SUCCEEDED (Major Weakening)** | 87–90% short isoform in heart/muscle; null total-SRL muscle eQTL ($P=0.339$); excised 75 aa is disordered/weakly conserved (35% mouse id, 12.5% of acidic charge); **63 healthy un-bypassable knockouts** (`rs201805957 p.Q176*`, 3.39% SAS AF); `pLI=0.0001`, `LOEUF=0.825`, 0 ClinVar Pathogenic; 64–82% frameshift homozygosity in healthy East Asian/Indigenous populations. |
| 6. `H4=0.996` / multi-trait cardiac colocalization & clinical replication | **SUCCEEDED (Major Refutation of Clinical/Multi-Trait Link)** | QRS `H4=0.996` is PICS-only (`PIP=0.240`, `CLPP=0.204`); **HR & HCM-MTAG fine-map 5–13 kb upstream** (`rs58255304` `PIP=1.0%–4.1%`, `CLPP=0.7%–3.5%`); **0 replication** in pure HCM (5,900 cases), FinnGen R12 HCM/HF (37,653 cases)/AF (63,532 cases), and **absent in Multi-ancestry QRS** (`GCST90179161`, jumps 184 kb to unlinked `rs4786487`). |
| 7. Affinity-assay proteomics contradiction & `ITGB6` trans-pQTL | **SUCCEEDED (Paradox Solved + Omitted Signal Found)** | Fenland SomaScan opposite direction (`GCST90249653`, $P=5\times 10^{-43}$) fine-maps to **`CS=1, PIP=0.9993` on missense `rs9922726` (`p.S296A`)** — PAV aptamer artifact; omitted replicated trans-pQTL for **`ITGB6`** ($P=5\times 10^{-28}$, `CLPP=0.285`) favors missense **`rs9924822` (`p.N294S`, `PIP=0.494`)**. |
