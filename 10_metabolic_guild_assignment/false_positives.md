# Annotation calls suppressed in guild assignment

Suppression rules applied by `metabolic_guild_assignment.py` before a pathway or guild is called.

## KEGG KO calls not used as pathway evidence on their own

| KO | Gene | Reason | Rule |
|----|------|--------|------|
| K00925 | ack (acetate kinase) | Ubiquitous; no evidence of aceticlastic methanogenesis without MCR | Aceticlastic call requires pta and mcrA |
| K00297 | metF (methylene-THF reductase) | Present in Wood-Ljungdahl and non-Wood-Ljungdahl organisms alike | Wood-Ljungdahl call requires CODH and MeTr |
| K04069 | pflA (pyruvate formate-lyase activating enzyme) | Near-universal in this dataset | Not used as a Stickland marker |
| K13953 | "MtaB" of *Moorella* | Radical SAM enzyme, not a methanol:corrinoid methyltransferase | Suppressed; the *Moorella* mtaB is detected through K04480 and the custom HMM |
| K14083 | mttB (trimethylamine corrinoid methyltransferase) | Bacterial trimethylamine demethylation is not methanogenesis | Methylamine to CH4 scored low confidence without McrA |
| K04480 | mtaB | Detects the archaeal MtaB only | Bacterial carriers detected by the custom `mtaB_bac` HMM |

## METABOLIC function hits

| Function | Reason | Rule |
|---|---|---|
| dsrABD | ACS-fold similarity gives hits in organisms that do not reduce sulfate | Sulfate-reducer call requires aprA (K00394) |
| acdA | Present in nearly every MAG | Not used on its own |

K05841 (MiaB family, radical SAM) shares the name "MtaB" with the methanol:corrinoid methyltransferase; the methyltransferase is identified by EC 2.1.1.90.

## Pathway confidence levels

| Pathway | Confirmed (3) | Likely (2) | Low confidence (1) | Not called |
|---|---|---|---|---|
| CO2 to CH4 | McrABC AND (M00567 OR METABOLIC mcrABC hit) | McrA alone | - | - |
| Methanol to CH4 | M00356 AND McrA | - | - | MtaB without McrA |
| Methylamine to CH4 | M00563 AND McrA | - | MttB (K14083) without McrA | - |
| Wood-Ljungdahl | CODH (K00198) and MeTr (K15023) | - | CODH alone | MetF or Fhs alone |
| Dissimilatory sulfate reduction | AprA (K00394) and DsrA (K11180) | - | Either alone | dsrABD hit alone |
| Butyrate | - | Ptb (K00634) and Buk (K00929) | Buk alone | - |
| Acetate | Pta (K00625), Ack (K00925) and M00579 | Pta and Ack | - | Ack alone; acdA hit alone |
| Rnf | at least 5 of 6 subunits (K03612 to K03617) | 4 of 6 | 3 of 6 | fewer than 3 |
| HdrABC | 3 of 3 subunits (K03388, K03389, K03390) | 2 of 3 | - | - |
| Formate dehydrogenase | METABOLIC fdoG/fdhA hit AND K00125 | Either alone | - | - |
| N2 fixation | - | M00175 | - | - |
| Hydrogenases | METABOLIC hit per group | - | - | - |
