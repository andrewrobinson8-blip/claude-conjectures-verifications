# Literature & Prior-Art Audit: Conjecture #5 (*Emiliania huxleyi* Sense-Strand-Biased Modified DNA Base)

**Audit Date:** December 18, 2026  
**Role:** Specialist Librarian (Supplementary Fig. 7j Verification Team)  
**Target:** Conjecture #5 — *"Genes of the alga Emiliania huxleyi may carry a modified base mainly on their sense strand"* (*Emiliania huxleyi* / *Gephyrocapsa huxleyi*; ~24× sense-strand excess of ≥20-nt A-rich PacBio CLR insertions at exonic `CT` sites vanishing in cDNA; sense-strand bisulfite resistance at `CTT`/`CTC` concentrated ~35 nt past inferred nucleosome centers and tracking PacBio stalls; Nanopore basecalling error asymmetry; parallel `CTT`/`TCT` signals in *Euglena gracilis* and dinoflagellates with loss in glycosyltransferase-disrupted symbionts)

---

## Executive Verdict on Novelty

**Verdict: GENUINELY NOVEL empirical observation and biological hypothesis (zero prior reports in peer-reviewed literature, preprints, theses, or public databases through December 2026).**

A comprehensive audit across PubMed/NCBI E-utilities, Europe PMC (including open-access full text and bioRxiv/medRxiv/Research Square preprints through December 2026), Crossref, ENA/SRA BioProject provenance, and web search establishes:

* **Zero prior publications, preprints, theses, or curation notes** have reported (i) a strong (~24-fold) sense-strand excess of long A-rich PacBio insertion errors at exonic `CT` dinucleotides in *Emiliania huxleyi* (*Gephyrocapsa huxleyi*), (ii) sense-strand-biased bisulfite resistance specifically at `CTT`/`CTC` (concentrated ~35 nt past nucleosome centers rather than Dnmt5-methylated linkers) coupled to high PacBio stall rates (293/1,000 passes vs. 2/1,000 at methylated `CG`), or (iii) parallel sense-strand `CTT`/`TCT` PacBio/bisulfite signatures in *Euglena gracilis* and dinoflagellates (*Prorocentrum*, *Polarella*, *Cladocopium*, *Breviolum*, *Durusdinium*) lost in lines with a disrupted candidate glycosyltransferase.
* **Direct audit of the source studies confirms complete prior non-recognition:** Every dataset re-analyzed in Conjecture #5 originates from public studies that did not detect or test strand-biased non-CG cytosine/thymine modifications—including **Skeffington et al. (2023, *Nat Commun*, PMID: 37353496)** (`PRJNA789191`/`SRP350908` AWI1516 PacBio CLR + Iso-Seq), **Huff & Zilberman (2014, *Cell*, PMID: 24630728)** (`SRR847299` WGBS), **Zhang & Read (2026, *G3*, PMID: 42160072, PMC13334186)** (`PRJNA894788` WGBS; full-text XML confirms **0 mentions** of `"strand"`, `"sense"`, `"CTT"`, or `"CTC"`, dismissing 0.4–0.6% global CHH as negligible), **Kao et al. (2024, bioRxiv `10.1101/2024.05.26.595999`)** (haplotype-aware PacBio HiFi + WGBS of *G. huxleyi*, reporting ~18% CG, ~9% CHG, ~1% CHH without strand-asymmetric CHH analysis), **Pérez Gallego et al. (2026, *BMC Genomics*, PMID: 42218393)** (`PRJEB70595` MinION WGS), and **de Mendoza et al. (2018, *Nat Commun*, PMID: 29632298)** (`SRR6123443` *Breviolum minutum* WGBS).
* **Closest prior art:**
  1. **Strand-asymmetric eukaryotic DNA modifications:** **Wen et al. (2014, *Genome Biol*, PMID: 24594098; cited)** reported subtle (~1.05–1.1×) sense-strand enrichment of 5hmC in mammalian brain, and **Krasilnikova (2025, Univ. of Glasgow PhD thesis; cited)** reported sense-strand-biased Nanopore modification signals flanking *Trypanosoma brucei* genes—nowhere near a 24× exonic `CT` PacBio stalling bias in a haptophyte alga.
  2. **Algal/protist non-5mC hypermodified bases:** **Xue et al. (2019, *Nature*, PMID: 31043749; cited)** and **Wang et al. (2025, *NAR*, PMID: 40990246; MISSED)** characterized bisulfite-resistant 5-glyceryl-methylcytosine (**5gmC**) in *Chlamydomonas reinhardtii*, with Wang et al. (2025) showing that **5gmC is preferentially enriched in CHH contexts** (unlike CG 5mC)—though enriched at `CAC`/`CCA` and not reported as sense-strand-biased `CTT`. In dinoflagellates, **Rae (1973, *PNAS*, PMID: 4515611)**, **Marinov et al. (2024, *Genome Biol*, PMID: 38711126; cited)**, and **Li et al. (Nov 2024, *PNAS*, PMID: 39508766; MISSED)** mapped 5hmU and identified its TET/JBP hydroxylase (`CryTJ1`), crucially demonstrating **preferential catalysis on single-stranded DNA (ssDNA)**. In viruses, **Lee et al. (2026, *NAR*, PMID: 42391045; MISSED)** characterized **glycosylated 5-hydroxycytosine** biosynthesis—direct biochemical precedent for glycosyltransferase-installed bulky cytosine marks.
  3. **Critical adversarial precedent (DNA damage / TC-NER / PacBio stalling):** **Clark et al. (2011, *Genome Integr*, PMID: 22185597; MISSED)** proved that UV-induced **cyclobutane pyrimidine dimers (CPDs)** cause **multi-minute PacBio polymerase stalls** and mapping drops; **Mellon, Spivak & Hanawalt (1987, *Cell*, PMID: 3664636)**, **Hu et al. (2015, *Genes Dev*, PMID: 25934506; 2017, *PNAS*, PMID: 28607063)**, **Mao et al. (2016, *PNAS*, PMID: 27457959)**, and **Laughery et al. (2026, *Genome Res*, PMID: 41365654)** (all **MISSED**) proved that **transcription-coupled nucleotide excision repair (TC-NER)** clears bulky dipyrimidine lesions from the template strand, leaving persistent lesions enriched on the **sense (nontranscribed) strand** and trapped inside **nucleosome cores** rather than linkers.

---

## Novelty Classification Matrix

| Component of Conjecture #5 | Status | Concrete Evidence / Prior Art |
| :--- | :--- | :--- |
| *Emiliania/Gephyrocapsa huxleyi* canonical CG/CHG methylation (~15–18% CG, ~5–9% CHG, 0.4–1% CHH) and Dnmt5 linker positioning | **(a) Already directly reported** | Huff & Zilberman 2014 (*Cell*, PMID: 24630728, `SRR847299`); Kao et al. 2024 (bioRxiv `10.1101/2024.05.26.595999`); Zhang & Read 2026 (*G3*, PMID: 42160072, `PRJNA894788`). |
| Eukaryotic/protist non-5mC DNA modifications: base J (*Trypanosoma*/*Euglena*), 5hmU (dinoflagellates), 5gmC (*Chlamydomonas*), 6mA (algae/ciliates/fungi), viral glycosylated 5hmC/5hC | **(a) Already directly reported** | Rae 1973 (PMID: 4515611); Gommers-Ampt et al. 1993 (PMID: 8261512); Dooijes et al. 2000 (PMID: 10931915); Iyer et al. 2013 (PMID: 23814188); Fu et al. 2015 (PMID: 25936837); Xue et al. 2019 (PMID: 31043749); Marinov et al. 2024 (PMID: 38711126); Li et al. 2024 (PMID: 39508766); Wang et al. 2025 (PMID: 40990246); Romero Charria et al. 2025 (PMID: 41254163); Lee et al. 2026 (PMID: 42391045). |
| Weak sense-strand bias of 5hmC in mammalian brain and Nanopore signals around *T. brucei* genes | **(b) Closely related prior art** | Wen et al. 2014 (*Genome Biol*, PMID: 24594098); Szulwach et al. 2011 (PMID: 22037496); Krasilnikova 2025 (Univ. of Glasgow PhD thesis). |
| PacBio polymerase kinetic stalling at modified/damaged bases (5mC, 5hmC, 6mA, 5hmU, CPDs) and non-B DNA; bisulfite resistance of bulky C5-modified cytosines; TC-NER sense-strand lesion asymmetry | **(a) Already directly reported (partially missed by Conjecture #5)** | Flusberg et al. 2010 (PMID: 20453866); Huang et al. 2010 (PMID: 20126651); Jin et al. 2010 (PMID: 20371518); Clark et al. 2011 (PMID: 22185597); Guiblet et al. 2018 (PMID: 30401733); Mellon et al. 1987 (PMID: 3664636); Hu et al. 2015 (PMID: 25934506); Mao et al. 2016 (PMID: 27457959); Taylor 2026 (PMID: 41230660). |
| ~24× sense-strand excess of ≥20-nt A-rich PacBio CLR insertions at exonic `CT` sites in native *E. huxleyi* DNA (vanishing in cDNA) | **(c) Genuinely novel** | Zero prior reports in Skeffington et al. 2023 (`PRJNA789191`), Kao et al. 2024, or any PacBio/algal genomics paper through Dec 2026. |
| Sense-strand-biased bisulfite resistance at `CTT`/`CTC` in *E. huxleyi* concentrated ~35 nt past nucleosome centers and strongly predicting PacBio stalls (293 vs. 2/1,000 at methylated CG) | **(c) Genuinely novel** | Completely missed by Huff & Zilberman 2014 (`SRR847299`) and Zhang & Read 2026 (`PMC13334186`), neither of which stratified CHH by strand or trinucleotide context. |
| Parallel sense-strand `CTT`/`TCT` PacBio/bisulfite signals in *Euglena* and dinoflagellates, and loss of `TCT` sense-strand bisulfite bias in glycosyltransferase-disrupted *Durusdinium* lines | **(c) Genuinely novel** | Zero prior reports across de Mendoza et al. 2018, Stephens et al. 2020, Nand et al. 2021, Chen et al. 2022, Dougan et al. 2023, Marinov et al. 2024, Li et al. 2024, Jiang et al. 2024, or Guerrero et al. 2024. |

---

## Audit of Conjecture #5's 15 Citations and Framing Claims

All **15 references** cited in Conjecture #5 were independently verified via Europe PMC, Crossref, and institutional repository lookup. Every citation exists and is real, but several framing choices are incomplete or miscalibrated relative to the wider literature:

| Ref # | Citation (Verified Identifier) | Accuracy & Framing Assessment |
| :---: | :--- | :--- |
| [1] | Wen et al. 2014, *Genome Biol* (PMID: 24594098; PMC4053808; `10.1186/gb-2014-15-3-r49`) | **Accurate.** Showed slight sense-strand 5hmC enrichment and antisense-strand 5mC enrichment in human/mouse brain gene bodies. |
| [2] | Krasilnikova 2025, PhD thesis, Univ. of Glasgow (`theses.gla.ac.uk/85047`) | **Verified doctoral thesis (not peer-reviewed).** Her peer-reviewed 2026 paper (PMID: 42640060) and 2024 bioRxiv preprint (`10.1101/2024.05.07.592375`) focus on replication compartmentalization and *T. congolense* genome architecture rather than gene-body sense-strand modifications. |
| [3] | Ponts et al. 2013, *Cell Host Microbe* (PMID: 24331467; PMC3931529; `10.1016/j.chom.2013.11.007`) | **Accurate.** Reported asymmetric CHH cytosine methylation in *Plasmodium falciparum* (later disputed/reframed by [4]). |
| [4] | Hammam et al. **2020** [epub Nov 2019], *Nucleic Acids Res* (PMID: 31777939; PMC6943133; `10.1093/nar/gkz1093`) | **Accurate content; minor year note** (cited as 2019 epub; formal print/PubMed issue year is 2020). Found 0.2–0.4% 5hmC-like cytosine mark vs. 0.01–0.05% 5mC in *P. falciparum*. |
| [5] | Flusberg et al. 2010, *Nat Methods* (PMID: 20453866; PMC2879396; `10.1038/nmeth.1459`) | **Framing stretch.** Flusberg et al. demonstrated *interpulse duration (IPD) kinetic delays* at 6mA/5mC/5hmC—**not ≥20-nt A-rich subread insertions**. Conjecture #5 omits **Clark et al. (2011, PMID: 22185597)** (multi-minute SMRT stalls at DNA damage/CPDs) and **Guiblet et al. (2018, PMID: 30401733)** (non-B DNA PacBio polymerization stalls and error spikes). |
| [6] | Francino & Ochman 2001, *Mol Biol Evol* (PMID: 11371605; `10.1093/oxfordjournals.molbev.a003888`) | **Inadequate damage reference.** Cites bacterial transcription-associated C→T *deamination* (which converts C to U/T, the *opposite* of bisulfite resistance!) while **omitting the entire eukaryotic TC-NER / bulky-lesion / CPD sense-strand persistence literature** (Mellon et al. 1987; Hu et al. 2015, 2017; Haradhvala et al. 2016; Mao et al. 2016). |
| [7] | Zhang & Read 2026, *G3* (PMID: 42160072; PMC13334186; `10.1093/g3journal/jkag076`) | **Accurate.** Direct XML check confirms CHH = 0.4–0.6% (`CCMP1516A–C`: 0.5%, 0.5%, 0.4%; `M217A–C`: 0.6%, 0.6%, 0.5%), bisulfite conversion = **97.6–98.1%**, and 0 mentions of strand asymmetry. |
| [8] | Huff & Zilberman 2014, *Cell* (PMID: 24630728; PMC3969382; `10.1016/j.cell.2014.01.029`) | **Accurate.** Also the source of `SRR847299` (*E. huxleyi* WGBS), showing Dnmt5 CG methylation in nucleosome linkers. |
| [9] | Xue et al. 2019, *Nature* (PMID: 31043749; PMC6628258; `10.1038/s41586-019-1160-0`) | **Accurate, but misses 2021–2025 follow-ups:** **Li et al. (2021, PMID: 33531488)** and **Wang et al. (2025, *NAR*, PMID: 40990246)** (base-resolution 5gmC map proving CHH enrichment and bulky-group deaminase/bisulfite resistance). |
| [10] | Marinov et al. 2024, *Genome Biol* (PMID: 38711126; PMC11071213; `10.1186/s13059-024-03261-3`) | **Accurate, but misses the Nov 2024 *PNAS* milestone:** **Li et al. (2024, PMID: 39508766)**, which biochemically identified the dinoflagellate 5hmU-synthesizing TET/JBP enzyme (`CryTJ1`) and proved its **preference for ssDNA**. |
| [11] | Dooijes et al. 2000, *Nucleic Acids Res* (PMID: 10931915; PMC108458; `10.1093/nar/28.16.3017`) | **Accurate.** Established ~0.2 mol% largely non-telomeric nuclear base J in *Euglena gracilis*. |
| [12] | Donahue et al. 1994, *PNAS* (PMID: 8078911; PMC44634; `10.1073/pnas.91.18.8502`) | **Accurate.** Classic demonstration that a template-strand CPD arrests Pol II whereas a nontranscribed-strand CPD does not. |
| [13] | van Luenen et al. 2012, *Cell* (PMID: 22939620; PMC3684241; `10.1016/j.cell.2012.07.030`) | **Accurate.** Note surname formatting: *"van Luenen"* rather than *"Luenen"*. |
| [14] | Ramiro et al. 2003, *Nat Immunol* (PMID: 12692548; `10.1038/ni920`) | **Accurate.** Classic R-loop / nontemplate ssDNA deamination precedent (omits broader R-loop review **Aguilera & García-Muse 2012**, PMID: 22541554). |
| [15] | Sarmini et al. 2025, *J Biol Chem* (PMID: 40157541; PMC12051148; `10.1016/j.jbc.2025.108459`) | **Accurate, but overly narrow** (synthetic guanine adducts in human cells rather than canonical TC-NER on pyrimidine lesions, **Mellon et al. 1987**, **Hu et al. 2015/2017**). |

---

## Detailed Findings by Audit Question

### 1. Provenance Audit of Source Datasets Used in Conjecture #5

Live ENA/NCBI metadata queries map nearly all accessions cited in Conjecture #5 to their originating studies—confirming that **none of the original data generators reported sense-strand-biased DNA modifications or PacBio `CT` insertion spikes**:

| Accession(s) | Organism / Strain | Platform & Library | Originating Study / BioProject | Reported DNA Mod / Strand Findings? |
| :--- | :--- | :--- | :--- | :--- |
| `SRR19374714`, `SRR19374713`, `SRP350908` (`SRR17239044–81`) | *E. huxleyi* AWI1516 (= CCMP1516 calcifying) | PacBio Sequel CLR WGS & RS II/Sequel Iso-Seq | **Skeffington et al. 2023** (*Nat Commun*, PMID: 37353496; `PRJNA789191`). Grown at 18 °C, **50 µE light (12/12 h)**. | **No.** Genome/proteome calcification study; 0 mentions of DNA methylation, bisulfite, or PacBio stalling. |
| `SRR847299` (`GSM1134616`) | *E. huxleyi* | Illumina HiSeq 2000 WGBS | **Huff & Zilberman 2014** (*Cell*, PMID: 24630728; `PRJNA201680`). | **No** sense-strand CHH analysis; focused on Dnmt5 linker CG methylation. |
| `SRR22069859`, `SRR22069864` | *E. huxleyi* CCMP1516 / M217 | BGISEQ-500 WGBS | **Zhang & Read 2026** (*G3*, PMID: 42160072; `PRJNA894788`). | **No.** Dismissed 0.4–0.6% CHH as negligible; 97.6–98.1% bisulfite conversion; 0 mentions of strand bias. |
| `SRR28760032`, `SRR28759904`, `SRR28741882` | *E. huxleyi* RCC1216 (second isolate) | PacBio / WGBS | *Not indexed in ENA/NCBI SRA as of query* (likely associated with recent RCC1216 multiomics, cf. **Kao et al. 2024**, bioRxiv `10.1101/2024.05.26.595999`). | **Kao et al. 2024** reported ~18% CG, ~9% CHG, ~1% CHH; **no** sense-strand CHH or `CTT` mark reported. |
| `ERR17172024–25`, `ERR15563502–03` | *E. huxleyi* CCMP1742 & CCMP2758 | ONT MinION WGS | **Pérez Gallego et al. 2026** (*BMC Genomics*, PMID: 42218393; `PRJEB70595`). | **No.** Long-chain alkenone biosynthesis genomics; no modified-base analysis. |
| `DRR1071488`, `DRR670775`, `SRR14361550`, `SRP192127` | *Chrysotila haptonemofera*, *Ochrosphaera neapolitana*, *Diacronema lutheri*, *G. oceanica*/*E. huxleyi* | PacBio Sequel WGS & Illumina HiSeq 2500 (`SRP192127`, **Filatov 2019**, PMID: 30351418) | Haptophyte reference genomes (`PRJDB42700`, `PRJDB19277`, `PRJNA725470`, `PRJNA532411`). | **No** DNA modification or strand-bias reports. |
| `ERR9991647`, `ERR3569104`, `ERR10032843`, `SRR12273196` | *Prorocentrum cordatum*, *Polarella glacialis*, *Cladocopium goreaui*, *Symbiodinium microadriaticum* | PacBio Sequel / Sequel II WGS | **Dougan et al. 2023** (PMID: 37996937); **Stephens et al. 2020** (PMID: 32448240); **Chen et al. 2022** (PMID: 36014080); **Nand et al. 2021** (PMID: 33927399). | **No** PacBio stall or sense-strand modification reports. |
| `SRR6123443`, `PRJNA644604`, `SRP420661`, `SRP376827`, `SRP404913` | *Breviolum minutum*, *Pocillopora damicornis* holobionts (*Durusdinium*/*Cladocopium*) | Illumina WGBS & Hi-C | **de Mendoza et al. 2018** (PMID: 29632298); **Marinov et al. 2021** (PMID: 33927397); **Jiang et al. 2024** (PMID: 38387572, `PRJNA930725`); `PRJNA841961` / `PRJNA895028`. | **No** sense-strand `TCT` bisulfite resistance or glycosyltransferase disruption analysis. |
| `DRR669947`, `ERR2661860`, `SRR22800948` | *Euglena gracilis* | PacBio Sequel / RS WGS & RNA-seq | `PRJDB19235`, **Ebenezer et al. 2019** (PMID: 30732613; `PRJEB27422`), `PRJNA913467`. | **No** sense-strand `CTT` PacBio stalling analysis. |

---

### 2. Missed Prior Art on Eukaryotic/Algal/Viral DNA Modifications & Epigenetic Machinery

#### A. *Emiliania/Gephyrocapsa huxleyi* Epigenomics, DNMT5, and Giant Virus Methylomes
* **Taxonomy & Pan-Genome Context:** *Emiliania huxleyi* (**Read et al. 2013**, *Nature*, PMID: 23760476; **von Dassow et al. 2015**, *Protist*, PMID: 26037697; **Filatov 2019**, *Mol Biol Evol*, PMID: 30351418) was phylogenomically placed within *Gephyrocapsa* as *G. huxleyi* (**Bendif et al. 2023**, *ISME J*, PMID: 36747097, PMC10030636).
* **DNMT5 Mechanism & Linker Methylation:** Conjecture #5 cites Huff & Zilberman (2014) for linker CG methylation but omits the mechanistic dissection of **DNMT5**—an ATP-dependent SNF2-helicase-coupled maintenance methyltransferase with extreme specificity for hemimethylated CG that is **blocked by nucleosome-wrapped DNA** unless remodeled (**Catania et al. 2020**, *Cell*, PMID: 32084344; **Dumesic et al. 2020**, *Mol Cell*, PMID: 32437639; **Wang et al. 2022**, *Mol Cell*, PMID: 35202575; **Lyons & Zilberman 2017**, *eLife*, PMID: 29140247). By contrast, in *Arabidopsis* and mammals, *de novo* non-CG/CG methylation can prefer nucleosome cores (**Chodavarapu et al. 2010**, *Nature*, PMID: 20512117), and microeukaryotic DNMT diversity across haptophytes, diatoms, and dinoflagellates has been cataloged by **Hoguin et al. (2023, *Commun Biol*, PMID: 36894681)**, **Sarkies (2022, *Biochem Soc Trans*, PMID: 35521905)**, **de Mendoza et al. (2018, *Nat Commun*, PMID: 29632298; 2020, *J Mol Biol*, PMID: 31726061)**, **Veluchamy et al. (2013, *Nat Commun*, PMID: 23820484)**, and **Lopez et al. (2015, *Plant Physiol*, PMID: 26450704)**.
* **Algal Giant Virus Epigenomes:** **Truchon et al. (2025, *PLoS ONE*, PMID: 41385564, PMC12700378)** profiled an algae-infecting *Nucleocytoviricota* giant virus by PacBio/Nanopore sequencing (discussing *EhV* alongside chloroviruses/prasinoviruses) and revealed virus-encoded 4mC/5mC/6mA methylation motifs—relevant because *E. huxleyi* genomes harbor giant endogenous viral elements (and *Euglena gracilis* also carries giant EVEs, **Jivaji et al. 2025**, *J Virol*, PMID: 40856505), making viral horizontal gene transfer a plausible evolutionary source of noncanonical DNA-modifying enzymes!

#### B. DNA-Modifying Glycosyltransferases, TET/JBP Dioxygenases, 5gmC, 5hmU, and Base J
Conjecture #5's most striking mechanistic lead—that coral-symbiont dinoflagellate lines with a disrupted **glycosyltransferase** lose the sense-strand `TCT` bisulfite resistance—sits directly inside a rich biochemical literature that Conjecture #5 largely missed:
1. **Comparative genomics of DNA-modifying glycosyltransferases & TET/JBP systems:** **Iyer, Zhang, Burroughs & Aravind (2013, *Nucleic Acids Res*, PMID: 23814188, PMC3763556)**, **Iyer et al. (2014, *PNAS*, PMID: 24398522)**, and **Aravind et al. (2014, *CSH Perspect Biol*, PMID: 24984775)** computationally predicted widespread eukaryotic and viral **TET/JBP dioxygenase + glycosyltransferase (GT)** DNA hypermodification systems—including discovering the kinetoplastid base J glucosyltransferase (`JGT`/`TAGT`), subsequently validated experimentally by **Sekar et al. (2014, *Mol Biochem Parasitol*, PMID: 25064607)** and **Bullard et al. (2015, *Mol Biochem Parasitol*, PMID: 26815240)** (building on **Gommers-Ampt et al. 1993**, *Cell*, PMID: 8261512; **Borst & Sabatini 2008**, *Annu Rev Microbiol*, PMID: 18729733; **Reynolds et al. 2016**, *Mol Microbiol*, PMID: 27125778).
2. **Direct precedent for glycosylated cytosine hypermodifications:** **Weigele & Raleigh (2016, *Chem Rev*, PMID: 27319741)**, **Lee et al. (2018, *PNAS*, PMID: 29555775)**, and **Lee et al. (2026, *Nucleic Acids Res*, PMID: 42391045, PMC13326640)** (*"Biosynthesis of glycosylated 5-hydroxycytosine in the DNA of diverse viruses"*) proved that diverse viruses synthesize **glycosylated 5-hydroxymethylcytosine (5ghmC)** and **glycosylated 5-hydroxycytosine** via DNA-modifying glycosyltransferases. Critically:
   * Bulky glucosylated cytosines **strongly resist bisulfite conversion** (**Huang et al. 2010**, PMID: 20126651; **Jin et al. 2010**, PMID: 20371518; **Wang et al. 2025**, PMID: 40990246), AND
   * Bulky sugar-conjugated bases **dramatically amplify PacBio SMRT polymerase kinetic stalls** relative to ordinary 5mC (**Song et al. 2011**, *Nat Methods*, PMID: 22101853, which specifically used T4 β-glucosyltransferase to glycosylate 5hmC so PacBio could detect it via massive polymerase pausing!; **Bryson et al. 2015**, *mBio*, PMID: 26081634). This directly rationalizes Conjecture #5's central paradox: **why bisulfite-resistant `CTT` gives 293 stalls/1,000 passes whereas bisulfite-resistant `CG` (ordinary 5mC) gives only 2 stalls/1,000 passes!**
3. **Dinoflagellate 5hmU synthase prefers ssDNA:** **Rae (1973, *PNAS*, PMID: 4515611)** and **Steele & Rae (1980, *NAR*, PMID: 6255430)** discovered massive non-random 5hmU replacement of thymine in dinoflagellates (reviewed in **Gornik et al. 2019**, PMID: 31398798). **Li et al. (Nov 2024, *PNAS*, PMID: 39508766, PMC11572971)**—**missed by Conjecture #5**—biochemically characterized the dinoflagellate TET/JBP enzyme (`CryTJ1`) catalyzing 5hmU formation and demonstrated **significantly higher catalytic activity on single-stranded DNA (ssDNA) than on dsDNA**. That finding directly bolsters Conjecture #5's Follow-up #2: an ssDNA-preferring modifying enzyme acting on the **unpaired sense (nontemplate) strand** behind elongating RNA Pol II (and/or inside Pol II-peeled nucleosomes at ~SHL +3.5; **Kujirai et al. 2018**, *Science*, PMID: 30287617; **Farnung et al. 2018**, *Nat Commun*, PMID: 30575770) could directly write a sense-strand-specific mark!
4. **Algal 5gmC (CMD1) is CHH-enriched and bisulfite-resistant:** Following **Xue et al. (2019, *Nature*, PMID: 31043749)** and **Li et al. (2021, *Nat Commun*, PMID: 33531488)**, **Wang et al. (2025, *NAR*, PMID: 40990246, PMC12458080)**—**missed by Conjecture #5**—mapped 5gmC at base resolution in *Chlamydomonas reinhardtii* via deaminase-assisted sequencing (DEA-seq), proving that **unlike CG-restricted 5mC, 5gmC is preferentially located in CHH contexts**, resists APOBEC/bisulfite conversion via its bulky C5 glyceryl moiety, and is inversely correlated with 5mC. However, *Chlamydomonas* 5gmC showed weak enrichment at `CAC`/`CCA` (not `CTT`/`CTC`) and predominantly localized to introns rather than sense-strand exons.
5. **Eukaryotic 6mA & the Methodological Artifact Cautionary Precedent:** Genuine 6mA marks active TSS/linker nucleosomes in *Chlamydomonas* (**Fu et al. 2015**, *Cell*, PMID: 25936837), early-diverging fungi (**Mondo et al. 2017**, *Nat Genet*, PMID: 28481340), ciliates (**Wang et al. 2017**, *NAR*, PMID: 29036602; **Beh et al. 2019**, *Cell*, PMID: 31104845), and widespread unicellular eukaryotes (**Romero Charria et al. Dec 2025**, *Nat Genet*, PMID: 41254163, PMC12695648—**missed by Conjecture #5**). Conversely, a landmark trio of artifact audits (**O'Brown et al. 2019**, *BMC Genomics*, PMID: 31159718; **Douvlataniotis et al. 2020**, *Sci Adv*, PMID: 32206710; **Kong et al. 2022**, *Science*, PMID: 35113693) demonstrated that high-profile eukaryotic 6mA claims derived from PacBio SMRT IPD ratios and antibody pull-downs were severely confounded by bacterial DNA contamination, RNA ribonucleotide misincorporation, and sequencing-kinetics false positives—underscoring why Conjecture #5's candidate base requires direct LC-MS/MS chemical identification before claiming a novel eukaryotic base.
6. **Mammalian/Plant Strand-Asymmetry & Cytosine Modification Precedents:** Beyond Wen et al. (2014), strand-asymmetric 5hmC/5mC was previously noted in **Szulwach et al. (2011, *Nat Neurosci*, PMID: 22037496)**, **Yu et al. (2012, *Cell*, PMID: 22608086)**, and **Lister et al. (2013, *Science*, PMID: 23828890)**; comparative plant/eukaryote CHH/gene-body methylation frameworks are anchored in **Feng et al. (2010, *PNAS*, PMID: 20395551)** and **Zemach et al. (2010, *Science*, PMID: 20395474)**.

---

### 3. Critical Adversarial & Alternative Mechanisms from the Literature

Conjecture #5's inference rests on indirect sequencing signatures (PacBio CLR A-rich insertions, bisulfite non-conversion, and Nanopore basecalling errors) rather than direct mass spectrometry. Four substantial bodies of omitted literature provide alternative—or partially competing—mechanisms that the Verification Team must test:

#### Alternative 1: Transcription-Coupled Nucleotide Excision Repair (TC-NER) + Persistent Dipyrimidine Photoproducts (CPDs / 6-4PPs) or Bulky Lesions on the Sense Strand
* **Exact strand-asymmetry match:** **Mellon, Spivak & Hanawalt (1987, *Cell*, PMID: 3664636)** discovered—and genome-wide XR-seq / Damage-seq maps confirmed (**Hu et al. 2015**, *Genes Dev*, PMID: 25934506; **Adar et al. 2016**, *PNAS*, PMID: 27688757; **Hu et al. 2017**, *PNAS*, PMID: 28607063; **Haradhvala et al. 2016**, *Cell*, PMID: 26806129)—that TC-NER selectively removes transcription-blocking lesions (especially **dipyrimidine CPDs at `TT`, `CT`, `TC`, `CC`**) from the **transcribed (template) strand**, leaving persistent lesions strongly enriched on the **sense (nontranscribed) strand** across gene bodies!
* **Exact nucleosome-interior match:** Unlike Dnmt5 CG methylation in linkers, CPDs form with 10.3-bp rotational periodicity inside **nucleosome cores** (**Gale, Griggs & Smerdon 1987**, *PNAS*, PMID: 3477794) and are **strongly refractory to global-genome NER (GG-NER) inside nucleosomes** compared to linkers (**Mao et al. 2016**, *PNAS*, PMID: 27457959; **Brown et al. 2018**, *PLoS Genet*, PMID: 30485262; **Pich et al. 2018**, *Cell*, PMID: 30388444; **Matsumoto et al. 2025**, *Nat Commun*, PMID: 41219227; **Kose et al. 2025**, *NAR*, PMID: 41189058; **Laughery et al. 2026**, *Genome Res*, PMID: 41365654). Thus, TC-NER + nucleosome-blocked GG-NER naturally concentrates persistent dipyrimidine lesions on the **sense strand inside nucleosome cores**!
* **Exact PacBio & Nanopore lesion match:** **Clark et al. (2011, *Genome Integr*, PMID: 22185597, PMC3264494)** proved directly that a **cyclobutane pyrimidine dimer** in a PacBio template causes **multi-minute Phi29 polymerase pauses** and severe local mapping/coverage anomalies (and passes normally after bypass). **Taylor (2026, *Photochem Photobiol*, PMID: 41230660)** likewise documents Nanopore basecalling errors at CPDs and 6-4PPs, and highlights that CPDs also form **without direct UV-B via photosensitization and chemiexcitation ("dark CPDs")** (**Premi et al. 2015**, *Science*, PMID: 25700512; **Lu, Cannistraro & Taylor 2021**, *NAR*, PMID: 33849058). *Emiliania huxleyi* is specifically known for high UV-B sensitivity and CPD accumulation (**Buma et al. 2000**, *J Phycol*, `10.1046/j.1529-8817.2000.99155.x`; **Garde & Cailliau 2000**, PMID: 10727690; **Guan & Gao 2010**, `10.1007/s11434-010-0042-5`; **Ruan et al. 2023**, PMID: 38647570).
* **Critical counter-arguments against a simple UV-CPD explanation (must be weighed fairly!):**
  1. *Culture lighting:* Skeffington et al. (2023, PMID: 37353496) cultured AWI1516 under mild incubator light (**50 µE, 12/12 h**), not solar UV-B (though UV gel transillumination during library prep or pigment-photosensitized dark CPDs could still occur).
  2. *Chemical behavior in bisulfite sequencing:* Cytosines inside CPDs undergo **accelerated hydrolytic deamination to uracil** (**Cannistraro & Taylor 2015**, *J Biol Chem*, PMID: 26354431; **Laughery et al. 2026**, *Genome Res*, PMID: 41365654), which reads as **T** (mimicking *converted* C, **not** bisulfite-resistant C!). By contrast, a non-deaminating bulky C adduct (e.g., 6-4PP, intrastrand crosslink, or enzymatically glycosylated C) would resist conversion.
  3. *Sequence & genetic specificity:* UV CPDs form predominantly at `TT` > `TC` > `CT` > `CC`, whereas *E. huxleyi* and *P. cordatum* reportedly **avoid `TCT`** and peak at `CTT`/`CTC` (and Conjecture #5 reports **site-level reproducibility across subclones** and **loss in glycosyltransferase-disrupted *Durusdinium* lines**—both strongly disfavoring stochastic UV damage if computationally verified).

#### Alternative 2: Transcription-Coupled R-Loops & Single-Strand Exposure of the Sense Strand
* **Aguilera & García-Muse (2012, *Mol Cell*, PMID: 22541554)** established that co-transcriptional **R-loops** displace the **sense (nontemplate) strand** as long-lived ssDNA, sensitizing it to strand-specific chemical damage (oxidative adducts, abasic sites, single-strand breaks, aldehyde/lipid peroxidation crosslinks) as well as ssDNA-specific enzymes (e.g., AID in Ramiro et al. 2003; `CryTJ1` in Li et al. 2024). Moreover, RNA Pol II undergoes strong structural stalling inside nucleosomes at SHL −5, −1, and +3/+3.5 (**Kujirai et al. 2018**, PMID: 30287617; **Farnung et al. 2018**, PMID: 30575770), which could localize either R-loop damage *or* co-transcriptional enzymatic marking specifically ~35 nt past the nucleosome dyad.

#### Alternative 3: PacBio CLR Polymerase Stalling → Long A-Rich Insertions (Reiterative Slippage / "A-Rule" / Optical Basecaller Artifacts)
* **Strand-polarity mechanics of the A-rich insertion:** When PacBio Sequel CLR Phi29 polymerase reads the **sense strand** (`5'-...C-T-...-3'`) in the `3'→5'` template direction (`3'-...T-C-...-5'`), it incorporates **`A`** opposite `T` immediately *before* encountering the modified/damaged `C` (opposite `G`). A ≥20-nt **A-rich insertion just before G** therefore reflects either:
  1. **Polymerase stuttering/slippage** reiteratively copying the adjacent template `T` (or `TT` in `CTT`) while arrested before `C`,
  2. **Non-templated dAMP incorporation ("A-rule")** opposite a non-instructional lesion such as an abasic site or damaged pyrimidine (**Strauss 1991**, *Bioessays*, PMID: 2029269; **Strauss 2002**, *DNA Repair*, PMID: 12509259), or
  3. **PacBio CLR basecaller/fluorescence artifact during prolonged stalls** (**Eid et al. 2009**, *Science*, PMID: 19023044; **Rhoads & Au 2015**, *Genomics Proteomics Bioinformatics*, PMID: 26542840; **Guiblet et al. 2018**, *Genome Res*, PMID: 30401733; **Wenger et al. 2019**, *Nat Biotechnol*, PMID: 31406327).
* **Critical methodological red flags:** Conjecture #5 admits the **≥50% A filter was post hoc**, relies entirely on legacy **single-pass PacBio Sequel CLR subreads** (not HiFi CCS subread IPD/PW kinetic distributions), and notes that in *Euglena* the sense-strand bias **persisted in a run labeled as PCR-amplified (`ERR2661860`)** and **vanished when all insertions were counted**—pointing to substantial pipeline sensitivity that the Remeasurer and Red-Teamer must audit closely.

#### Alternative 4: Bisulfite Incomplete-Conversion & Nanopore K-Mer/5mC Confounders
* **Bisulfite non-conversion baseline:** **Warnecke et al. (2002, *Methods*, PMID: 12095266)** and **Olova et al. (2018, *Genome Biol*, PMID: 29544553)** demonstrated that local sequence context, secondary structure, and library prep introduce 0.5–2% reproducible non-conversion artifacts—and Zhang & Read (2026, `PMC13334186`) explicitly measured a **97.6–98.1% bisulfite conversion rate** (~2% unconverted baseline, comparable in magnitude to the 0.8–1.6% sense-strand `CTT` resistance!). However, random non-conversion cannot explain why bisulfite-resistant `CTT` sites predict **293 PacBio stalls/1,000 passes vs. 8 at non-resistant `CTT`**, pointing to a genuine physical feature of native DNA at those exact coordinates.
* **Nanopore error non-specificity:** **Liu et al. (2019, *BMC Genomics*, PMID: 30712508; *Nat Commun*, PMID: 31501426)**, **Tourancheau et al. (2021, *Nat Methods*, PMID: 33820988)**, and **Kulkarni et al. (2026, *Nat Commun*, PMID: 42457719)** show that raw Nanopore basecalling errors are triggered by *any* base modification (5mC, 5hmC, 4mC, 6mA) or DNA photoproduct (**Taylor 2026**, PMID: 41230660) with strong strand-specific pore asymmetry—consistent with Conjecture #5's weaker Nanopore replication (Analysis 3 excess = 22/1,000, below its preset 30/1,000 threshold).

---

## Verified Reference List (All Live-Verified via Europe PMC / PubMed / Crossref)

### A. Conjecture #5 References Verified
1. **Wen L et al. (2014).** *Genome Biol* 15:R49. PMID: 24594098; PMC4053808; DOI: `10.1186/gb-2014-15-3-r49`.
2. **Krasilnikova M (2025).** PhD thesis, University of Glasgow (Enlighten Theses `85047`). Related preprint: `10.1101/2024.05.07.592375`; peer-reviewed *T. congolense* study: PMID: 42640060 (`10.1093/gbe/evag213`).
3. **Ponts N et al. (2013).** *Cell Host Microbe* 14:696–706. PMID: 24331467; PMC3931529; DOI: `10.1016/j.chom.2013.11.007`.
4. **Hammam E et al. (2020 [epub 2019]).** *Nucleic Acids Res* 48:184–199. PMID: 31777939; PMC6943133; DOI: `10.1093/nar/gkz1093`.
5. **Flusberg BA et al. (2010).** *Nat Methods* 7:461–465. PMID: 20453866; PMC2879396; DOI: `10.1038/nmeth.1459`.
6. **Francino MP & Ochman H (2001).** *Mol Biol Evol* 18:1147–1150. PMID: 11371605; DOI: `10.1093/oxfordjournals.molbev.a003888`.
7. **Zhang X & Read BA (2026).** *G3 (Bethesda)*. PMID: 42160072; PMC13334186; DOI: `10.1093/g3journal/jkag076`.
8. **Huff JT & Zilberman D (2014).** *Cell* 156:1286–1297. PMID: 24630728; PMC3969382; DOI: `10.1016/j.cell.2014.01.029`.
9. **Xue JH et al. (2019).** *Nature* 569:581–585. PMID: 31043749; PMC6628258; DOI: `10.1038/s41586-019-1160-0`.
10. **Marinov GK et al. (2024).** *Genome Biol* 25:118. PMID: 38711126; PMC11071213; DOI: `10.1186/s13059-024-03261-3`.
11. **Dooijes D et al. (2000).** *Nucleic Acids Res* 28:3017–3021. PMID: 10931915; PMC108458; DOI: `10.1093/nar/28.16.3017`.
12. **Donahue BA et al. (1994).** *Proc Natl Acad Sci USA* 91:8502–8506. PMID: 8078911; PMC44634; DOI: `10.1073/pnas.91.18.8502`.
13. **van Luenen HGAM et al. (2012).** *Cell* 150:909–921. PMID: 22939620; PMC3684241; DOI: `10.1016/j.cell.2012.07.030`.
14. **Ramiro AR et al. (2003).** *Nat Immunol* 4:452–456. PMID: 12692548; DOI: `10.1038/ni920`.
15. **Sarmini L et al. (2025).** *J Biol Chem*. PMID: 40157541; PMC12051148; DOI: `10.1016/j.jbc.2025.108459`.

### B. Source-Dataset & *Emiliania* / Dinoflagellate / *Euglena* Genomics Papers
16. **Read BA et al. (2013).** Pan genome of *Emiliania huxleyi*. *Nature* 499:209–213. PMID: 23760476; DOI: `10.1038/nature12221`.
17. **von Dassow P et al. (2015).** *Protist* 166:235–254. PMID: 26037697; DOI: `10.1016/j.protis.2015.05.003`.
18. **Filatov DA (2019).** *Mol Biol Evol* 36:4–14. PMID: 30351418; DOI: `10.1093/molbev/msy195`.
19. **Bendif EM et al. (2023).** *ISME J* 17:630–640. PMID: 36747097; PMC10030636; DOI: `10.1038/s41396-023-01365-5`.
20. **Skeffington A et al. (2023).** *Nat Commun* 14:3749. PMID: 37353496; PMC10290126; DOI: `10.1038/s41467-023-39336-1` (`PRJNA789191`).
21. **Kao T et al. (2024).** Haplotype-aware multiomics in *Gephyrocapsa huxleyi*. *bioRxiv*. DOI: `10.1101/2024.05.26.595999`.
22. **Pérez Gallego R et al. (2026).** *BMC Genomics*. PMID: 42218393; PMC13508280; DOI: `10.1186/s12864-026-12930-5` (`PRJEB70595`).
23. **Truchon AR et al. (2025).** Epigenome of algae-infecting giant virus. *PLoS ONE*. PMID: 41385564; PMC12700378; DOI: `10.1371/journal.pone.0330887`.
24. **de Mendoza A et al. (2018).** *Nat Commun* 9:1341. PMID: 29632298; PMC5890265; DOI: `10.1038/s41467-018-03724-9` (`SRR6123443`).
25. **Ebenezer TE et al. (2019).** *BMC Biol* 17:11. PMID: 30732613; PMC6366073; DOI: `10.1186/s12915-019-0626-8` (`PRJEB27422`).
26. **Stephens TG et al. (2020).** *BMC Biol* 18:56. PMID: 32448240; PMC7245778; DOI: `10.1186/s12915-020-00782-8` (`PRJEB33539`).
27. **Nand A et al. (2021).** *Nat Genet* 53:721–729. PMID: 33927399; PMC8110479; DOI: `10.1038/s41588-021-00841-y` (`PRJNA638417`).
28. **Marinov GK et al. (2021).** *Nat Genet* 53:713–720. PMID: 33927397; PMC8110477; DOI: `10.1038/s41588-021-00848-5` (`PRJNA644604`).
29. **Chen Y et al. (2022).** *Microorganisms* 10:1662. PMID: 36014080; PMC9412976; DOI: `10.3390/microorganisms10081662` (`PRJEB55036`).
30. **Dougan KE et al. (2023).** *Genome Biol* 24:265. PMID: 37996937; PMC10666404; DOI: `10.1186/s13059-023-03107-4` (`PRJEB54915`).
31. **Jiang L et al. (2024).** *Sci Total Environ* 920:171098. PMID: 38387572; DOI: `10.1016/j.scitotenv.2024.171098` (`PRJNA930725`).
32. **Guerrero L et al. (2024).** *Evol Appl* 17:e13757. PMID: 39027686; PMC11254580; DOI: `10.1111/eva.13757`.

### C. Missed Eukaryotic/Protist/Viral DNA Modification & Enzyme Literature
33. **Rae PMM (1973).** 5-Hydroxymethyluracil in dinoflagellate DNA. *Proc Natl Acad Sci USA* 70:1141–1145. PMID: 4515611; PMC433443; DOI: `10.1073/pnas.70.4.1141`.
34. **Steele RE & Rae PMM (1980).** *Nucleic Acids Res* 8:4709–4725. PMID: 6255430; PMC324381; DOI: `10.1093/nar/8.20.4709`.
35. **Gommers-Ampt JH et al. (1993).** *Cell* 75:1129–1136. PMID: 8261512; DOI: `10.1016/0092-8674(93)90322-h`.
36. **Borst P & Sabatini R (2008).** *Annu Rev Microbiol* 62:235–251. PMID: 18729733; DOI: `10.1146/annurev.micro.62.081307.162750`.
37. **Iyer LM, Zhang D, Burroughs AM & Aravind L (2013).** *Nucleic Acids Res* 41:7635–7655. PMID: 23814188; PMC3763556; DOI: `10.1093/nar/gkt573`.
38. **Iyer LM et al. (2014).** *Proc Natl Acad Sci USA* 111:1676–1683. PMID: 24398522; PMC3918813; DOI: `10.1073/pnas.1321818111`.
39. **Aravind L et al. (2014).** *Cold Spring Harb Perspect Biol* 6:a016063. PMID: 24984775; PMC4067991; DOI: `10.1101/cshperspect.a016063`.
40. **Sekar A et al. (2014).** Base J glucosyltransferase (`JGT`). *Mol Biochem Parasitol* 196:9–11. PMID: 25064607; PMC4206709; DOI: `10.1016/j.molbiopara.2014.07.005`.
41. **Bullard W et al. (2015).** *Mol Biochem Parasitol* 204:77–80. PMID: 26815240; PMC4889113; DOI: `10.1016/j.molbiopara.2016.01.005`.
42. **Reynolds DL et al. (2016).** *Mol Microbiol* 101:559–574. PMID: 27125778; PMC5038137; DOI: `10.1111/mmi.13408`.
43. **Li C et al. (2024).** Dinoflagellate 5hmU TET/JBP enzyme (`CryTJ1`, ssDNA-preferring). *Proc Natl Acad Sci USA* 121:e2400906121. PMID: 39508766; PMC11572971; DOI: `10.1073/pnas.2400906121`.
44. **Li W et al. (2021).** CMD1 5gmC mechanism. *Nat Commun* 12:744. PMID: 33531488; PMC7854593; DOI: `10.1038/s41467-021-21061-2`.
45. **Wang FC et al. (2025).** Base-resolution CHH-enriched 5gmC map in *Chlamydomonas*. *Nucleic Acids Res*. PMID: 40990246; PMC12458080; DOI: `10.1093/nar/gkaf955`.
46. **Weigele P & Raleigh EA (2016).** *Chem Rev* 116:12655–12687. PMID: 27319741; DOI: `10.1021/acs.chemrev.6b00114`.
47. **Lee YJ et al. (2018).** *Proc Natl Acad Sci USA* 115:E3116–E3125. PMID: 29555775; PMC5889632; DOI: `10.1073/pnas.1714812115`.
48. **Lee YJ et al. (2026).** Glycosylated 5-hydroxycytosine biosynthesis in viruses. *Nucleic Acids Res*. PMID: 42391045; PMC13326640; DOI: `10.1093/nar/gkag646`.
49. **Song CX et al. (2011).** Glucosyl-5hmC amplification of SMRT polymerase pausing. *Nat Methods* 9:75–77. PMID: 22101853; PMC3646335; DOI: `10.1038/nmeth.1779`.
50. **Bryson AL et al. (2015).** *mBio* 6:e00648-15. PMID: 26081634; PMC4471564; DOI: `10.1128/mbio.00648-15`.
51. **Fu Y et al. (2015).** *Cell* 161:879–892. PMID: 25936837; PMC4427561; DOI: `10.1016/j.cell.2015.04.010`.
52. **Mondo SJ et al. (2017).** *Nat Genet* 49:964–968. PMID: 28481340; DOI: `10.1038/ng.3859`.
53. **Wang Y et al. (2017).** *Nucleic Acids Res* 45:11594–11606. PMID: 29036602; PMC5714169; DOI: `10.1093/nar/gkx883`.
54. **Beh LY et al. (2019).** *Cell* 177:1781–1796. PMID: 31104845; PMC6570567; DOI: `10.1016/j.cell.2019.04.028`.
55. **Romero Charria P et al. (2025).** Widespread eukaryotic 6mA. *Nat Genet*. PMID: 41254163; PMC12695648; DOI: `10.1038/s41588-025-02409-6`.
56. **O'Brown ZK et al. (2019).** 6mA measurement artifacts. *BMC Genomics* 20:445. PMID: 31159718; PMC6547475; DOI: `10.1186/s12864-019-5754-6`.
57. **Douvlataniotis K et al. (2020).** *Sci Adv* 6:eaay3335. PMID: 32206710; PMC7080441; DOI: `10.1126/sciadv.aay3335`.
58. **Kong Y et al. (2022).** *Science* 375:515–522. PMID: 35113693; PMC9382770; DOI: `10.1126/science.abe7489`.
59. **Catania S et al. (2020).** *Cell* 180:893–906. PMID: 32084344; PMC7201975; DOI: `10.1016/j.cell.2020.02.006`.
60. **Dumesic PA et al. (2020).** *Mol Cell* 79:127–139. PMID: 32437639; PMC7335330; DOI: `10.1016/j.molcel.2020.04.029`.
61. **Wang J et al. (2022).** *Mol Cell* 82:1186–1198. PMID: 35202575; PMC8956514; DOI: `10.1016/j.molcel.2022.01.028`.
62. **Hoguin A et al. (2023).** *Commun Biol* 6:248. PMID: 36894681; PMC9998398; DOI: `10.1038/s42003-023-04629-0`.
63. **Sarkies P (2022).** *Biochem Soc Trans* 50:1179–1190. PMID: 35521905; PMC9246332; DOI: `10.1042/bst20210725`.
64. **de Mendoza A, Lister R & Bogdanovic O (2020).** *J Mol Biol* 432:1687–1705. PMID: 31726061; DOI: `10.1016/j.jmb.2019.11.003`.
65. **Veluchamy A et al. (2013).** *Nat Commun* 4:2091. PMID: 23820484; DOI: `10.1038/ncomms3091`.
66. **Lopez D et al. (2015).** *Plant Physiol* 169:2730–2743. PMID: 26450704; DOI: `10.1104/pp.15.00861`.
67. **Gornik SG et al. (2019).** *Microorganisms* 7:245. PMID: 31398798; PMC6723414; DOI: `10.3390/microorganisms7080245`.
68. **Jivaji AM et al. (2025).** *J Virol*. PMID: 40856505; PMC12455990; DOI: `10.1128/jvi.00713-25`.
69. **Szulwach KE et al. (2011).** *Nat Neurosci* 14:1607–1616. PMID: 22037496; PMC3292193; DOI: `10.1038/nn.2959`.
70. **Yu M et al. (2012).** *Cell* 149:1368–1380. PMID: 22608086; PMC3589129; DOI: `10.1016/j.cell.2012.04.027`.
71. **Lister R et al. (2013).** *Science* 341:1237905. PMID: 23828890; PMC3785061; DOI: `10.1126/science.1237905`.
72. **Feng S et al. (2010).** *Proc Natl Acad Sci USA* 107:8689–8694. PMID: 20395551; PMC2889301; DOI: `10.1073/pnas.1002720107`.
73. **Zemach A et al. (2010).** *Science* 328:916–919. PMID: 20395474; DOI: `10.1126/science.1186366`.
74. **Chodavarapu RK et al. (2010).** *Nature* 466:388–392. PMID: 20512117; PMC2964354; DOI: `10.1038/nature09147`.
75. **Lyons DB & Zilberman D (2017).** *eLife* 6:e30674. PMID: 29140247; PMC5728721; DOI: `10.7554/elife.30674`.

### D. DNA Damage, TC-NER, Photobiology, Nucleosomes & Sequencing-Artifact Literature
76. **Mellon I, Spivak G & Hanawalt PC (1987).** *Cell* 51:241–249. PMID: 3664636; DOI: `10.1016/0092-8674(87)90151-6`.
77. **Hu J, Adar S, Selby CP, Lieb JD & Sancar A (2015).** *Genes Dev* 29:948–960. PMID: 25934506; PMC4421983; DOI: `10.1101/gad.261271.115`.
78. **Adar S, Hu J, Lieb JD & Sancar A (2016).** *Proc Natl Acad Sci USA* 113:E2124–E2133 / cisplatin repair PMID: 27688757; PMC5068337; DOI: `10.1073/pnas.1614430113`.
79. **Hu J et al. (2017).** *Proc Natl Acad Sci USA* 114:6758–6763. PMID: 28607063; PMC5495279; DOI: `10.1073/pnas.1706522114`.
80. **Haradhvala NJ et al. (2016).** *Cell* 164:538–549. PMID: 26806129; PMC4753048; DOI: `10.1016/j.cell.2015.12.050`.
81. **Gale JM, Nissen KA & Smerdon MJ (1987).** *Proc Natl Acad Sci USA* 84:6644–6648. PMID: 3477794; PMC299139; DOI: `10.1073/pnas.84.19.6644`.
82. **Mao P, Smerdon MJ, Roberts SA & Wyrick JJ (2016).** *Proc Natl Acad Sci USA* 113:9057–9062. PMID: 27457959; PMC4987812; DOI: `10.1073/pnas.1606667113`.
83. **Brown AJ et al. (2018).** *PLoS Genet* 14:e1007823. PMID: 30485262; PMC6287878; DOI: `10.1371/journal.pgen.1007823`.
84. **Pich O et al. (2018).** *Cell* 175:1074–1087. PMID: 30388444; DOI: `10.1016/j.cell.2018.10.004`.
85. **Matsumoto S et al. (2025).** *Nat Commun*. PMID: 41219227; PMC12606344; DOI: `10.1038/s41467-025-65486-5`.
86. **Kose C et al. (2025).** *Nucleic Acids Res*. PMID: 41189058; PMC12585911; DOI: `10.1093/nar/gkaf1080`.
87. **Cannistraro VJ & Taylor JS (2015).** *J Biol Chem* 290:26597–26609. PMID: 26354431; PMC4646317; DOI: `10.1074/jbc.m115.673301`.
88. **Laughery MF et al. (2026).** *Genome Res*. PMID: 41365654; PMC12887450; DOI: `10.1101/gr.280384.124`.
89. **Premi S et al. (2015).** Dark CPDs via chemiexcitation. *Science* 347:842–847. PMID: 25700512; PMC4432913; DOI: `10.1126/science.1256022`.
90. **Lu C, Cannistraro VJ & Taylor JS (2021).** *Nucleic Acids Res* 49:5044–5056. PMID: 33849058; PMC8096240; DOI: `10.1093/nar/gkab214`.
91. **Buma AGJ et al. (2000).** UV-B sensitivity of *Emiliania huxleyi*. *J Phycol* 36:296–303. DOI: `10.1046/j.1529-8817.2000.99155.x`.
92. **Garde K & Cailliau C (2000).** *J Exp Mar Biol Ecol* 247:99–112. PMID: 10727690; DOI: `10.1016/s0022-0981(00)00145-3`.
93. **Guan W & Gao K (2010).** *Chin Sci Bull* 55:588–593. DOI: `10.1007/s11434-010-0042-5`.
94. **Ruan Z et al. (2023).** *Bioresour Bioprocess* 10:67. PMID: 38647570; PMC10991182; DOI: `10.1186/s40643-023-00660-5`.
95. **Aguilera A & García-Muse T (2012).** *Mol Cell* 46:115–124. PMID: 22541554; DOI: `10.1016/j.molcel.2012.04.009`.
96. **Kujirai T et al. (2018).** *Science* 362:595–598. PMID: 30287617; DOI: `10.1126/science.aau9904`.
97. **Farnung L et al. (2018).** *Nat Commun* 9:5432. PMID: 30575770; PMC6303367; DOI: `10.1038/s41467-018-07870-y`.
98. **Clark TA et al. (2011).** SMRT sequencing of damaged DNA bases including thymine dimers. *Genome Integr* 2:10. PMID: 22185597; PMC3264494; DOI: `10.1186/2041-9414-2-10`.
99. **Clark TA et al. (2012).** *Nucleic Acids Res* 40:e29. PMID: 22156058; PMC3287169; DOI: `10.1093/nar/gkr1146`.
100. **Eid J et al. (2009).** *Science* 323:133–138. PMID: 19023044; DOI: `10.1126/science.1162986`.
101. **Rhoads A & Au KF (2015).** *Genomics Proteomics Bioinformatics* 13:278–289. PMID: 26542840; PMC4678779; DOI: `10.1016/j.gpb.2015.08.002`.
102. **Guiblet WM et al. (2018).** Non-B DNA PacBio polymerization stalls & error rate. *Genome Res* 28:1767–1778. PMID: 30401733; PMC6280752; DOI: `10.1101/gr.241257.118`.
103. **Wenger AM et al. (2019).** *Nat Biotechnol* 37:1155–1162. PMID: 31406327; PMC6776680; DOI: `10.1038/s41587-019-0217-9`.
104. **Strauss BS (1991).** *Bioessays* 13:79–84. PMID: 2029269; DOI: `10.1002/bies.950130206`.
105. **Strauss BS (2002).** *DNA Repair (Amst)* 1:125–135. PMID: 12509259; DOI: `10.1016/s1568-7864(01)00014-3`.
106. **Huang Y et al. (2010).** *PLoS ONE* 5:e8888. PMID: 20126651; PMC2811190; DOI: `10.1371/journal.pone.0008888`.
107. **Jin SG, Kadam S & Pfeifer GP (2010).** *Nucleic Acids Res* 38:e125. PMID: 20371518; PMC2887978; DOI: `10.1093/nar/gkq223`.
108. **Warnecke PM et al. (2002).** *Methods* 27:101–107. PMID: 12095266; DOI: `10.1016/s1046-2023(02)00060-9`.
109. **Olova N et al. (2018).** *Genome Biol* 19:33. PMID: 29544553; PMC5856372; DOI: `10.1186/s13059-018-1408-2`.
110. **Taylor JS (2026).** Nanopore sequencing of DNA photoproducts. *Photochem Photobiol*. PMID: 41230660; DOI: `10.1111/php.70052`.
111. **Liu Q et al. (2019).** *BMC Genomics* 20:78. PMID: 30712508; PMC6360650; DOI: `10.1186/s12864-018-5372-8`.
112. **Liu H et al. (2019).** *Nat Commun* 10:4079. PMID: 31501426; PMC6734003; DOI: `10.1038/s41467-019-11713-9`.
113. **Tourancheau A et al. (2021).** *Nat Methods* 18:491–498. PMID: 33820988; PMC8107137; DOI: `10.1038/s41592-021-01109-3`.
114. **Kulkarni O et al. (2026).** *Nat Commun*. PMID: 42457719; PMC13490465; DOI: `10.1038/s41467-026-75183-6`.

---

## Summary Takeaway for Verification Team

Conjecture #5 is **genuinely novel**—zero prior publications, preprints, or theses through December 2026 have reported a ~24× sense-strand excess of A-rich PacBio CLR insertions at exonic `CT` sites in *Emiliania/Gephyrocapsa huxleyi*, sense-strand bisulfite resistance at `CTT`/`CTC` inside nucleosome cores, or parallel `CTT`/`TCT` signatures in *Euglena* and dinoflagellates linked to a candidate glycosyltransferase. The literature supplies **strong biochemical plausibility on both sides of the ledger**: (i) viral/eukaryotic glycosylated cytosines (Song et al. 2011; Iyer et al. 2013; Lee et al. 2026), CHH-enriched algal 5gmC (Wang et al. 2025), and the ssDNA-preferring dinoflagellate TET/JBP hydroxylase `CryTJ1` (Li et al. 2024) show how a bulky, bisulfite-resistant, PacBio-stalling cytosine/thymine mark *could* be enzymatically written on the transcription-exposed sense strand; while (ii) **TC-NER-driven sense-strand retention of bulky/dipyrimidine lesions inside nucleosome cores** (Mellon et al. 1987; Hu et al. 2015, 2017; Mao et al. 2016; Clark et al. 2011; Taylor 2026), **R-loop ssDNA damage**, **PacBio CLR post-hoc A-rich stall/slippage artifacts** (Guiblet et al. 2018; Strauss 2002), and the **eukaryotic 6mA artifact saga** (O'Brown et al. 2019; Kong et al. 2022) mandate rigorous computational re-measurement and eventual LC-MS/MS chemical verification.
