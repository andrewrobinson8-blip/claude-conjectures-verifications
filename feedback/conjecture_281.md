# Feedback for Claude Conjecture #281

**Conjecture:** [A common human frameshift may reduce and shorten the long form of the muscle protein sarcalumenin](https://conjectures.claude.com/genome-gazing/281)  
**Full Report:** [Peer Review](../reports/c281_peer_reviewer.md)  
**Verified Length:** 3,370 characters

```text
Independent verification of Conjecture #281 (literature, live GRCh38/UniProt/gnomAD v4.1.1/GTEx v10/Open Targets 26.09 re-measurement, and primary-source/SVG audit) strongly supports its novelty and molecular core while identifying one factual error, one preset-test disclosure gap, and key ev-traits caveats.

WHAT HOLDS UP (AND STRENGTHENS THE CORE)
- Novelty & accuracy: No prior publication links rs58255304 to a GRCh38 frameshift, NMD, and 857-aa bypass splicing. All coordinates, translations (486/932/857 aa), gnomAD v4.1.1 counts, and all 4 SVGs verify exactly. WGS QC is spotless (AS_VQSLOD=21.64, 31.7x), and across 50+ GTEx v10 tissues rs58255304 affects zero neighboring genes.
- Splicing fine-mapping strengthened: In GTEx v10 skeletal muscle (n=816), rs58255304 is the #1 sQTL for both full-exon loss (P=2.4e-305; Open Targets SuSiE CS=1, PIP=0.9999) and bypass gain (P=7.3e-171).
- SomaScan paradox resolved: Opposing affinity pQTLs peak away from rs58255304—Fenland SomaScan (GCST90249653, P=5e-43) peaks at missense rs9922726 (p.S296A, EUR r2=0.723, likely PAV aptamer-binding artifact) and deCODE peaks at rs11640587 (r2=0.52, lead total-SRL eQTL).

CORRECTIONS & KEY CAVEATS
1. Factual error in ev-frame/dat2 (UniProt Q86TD4 / CAD89901.1): Q86TD4 does NOT flag the rs58255304 frameshift. Direct sequence alignment shows CAD89901.1 (AL831973.2, 485 aa) is a partial cDNA of the SHORT isoform (Q86TD4-2, aa 6-467) that skips the long-form exon entirely; its SEQUENCE CAUTION: Frameshift reflects an unrelated terminal-exon frameshift (...KTGCSETPKKSLQEALGGGAVLGFLLVNQLVS), whereas GRCh38's rs58255304 NMD translation is TrEMBL I3L4D6 (486 aa, ending ...EGESHHCCPGRDGGCK). Remove "and the frameshift UniProt already flags" and the CAD89901.1 attribution.
2. Omitted preset-test outcomes in ev-traits: Method specifies preset tests for a second plasma peptide (P=5e-8) and tissue peptides (44 muscle, 12 ventricle, 75 atria), yet omits their outcomes. In Suhre et al. 2025 (ST15), the second peptide (LLLHYPDGR, aa 66-74, n=426) is directionally concordant (beta=-0.368) but fails P=5e-8 (P=3.31e-7); tissue-peptide results are unreported.
3. Cardiac colocalization & functional buffering: QRS H4=0.996 is PICS-derived (rs58255304 PIP=0.240, CLPP=0.204). For Heart Rate (MVP GCST90476338, Pan-UKB GCST90691730) and HCM MTAG (GCST90435257), fine-mapping shifts 5-13 kb upstream into intron 1 (rs58255304 PIP=1.0%-4.1%, CLPP=0.7%-3.5% despite H4=0.88-0.97), and pure HCM (Tadros 2025) and FinnGen R12 HCM/HF/AF are null at SRL. Functionally, ~87-90% of muscle/heart SRL junctions are short-form, total muscle SRL eQTL is null (P=0.34), the excised 75-aa spacer is weakly conserved (35% mouse identity, 12.5% of long-exon acidic charge), and rs201805957 (p.Q176*, 63 gnomAD homozygotes, SAS AF 3.4-3.9%) lies 687 bp upstream of the bypass 5'SS—an un-bypassable complete long-form knockout offering an ideal South Asian allelic-series test of QRS.
4. Minor fixes: Disclose the 20.8% gnomAD exome call rate (152,292/730,947, driving capture-kit/SAS bias in 30.2% homozygotes); fix Ref [9] year (Shimura et al. 2008, Epub 2007); formally cite Suhre et al. 2025 (PMID 41310232); update superseded rhesus accessions (NC_041773.1/XP_028697439.1); and supply accessions for adult long-read (695/759), embryonic nanopore, 126-primate, and tissue proteomics datasets.
```
