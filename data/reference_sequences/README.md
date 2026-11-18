# COI Reference Sequences for Mosquitoes

## Overview

This directory contains COI (Cytochrome c Oxidase subunit I) reference sequences for mosquito species. The alignment step lines up your consensus sequences with them.

**Dataset:** 46 COI sequences from 34 organisms in 7 genera
**Source:** GenBank accessions from Hoque et al. 2022
**Gene region:** Mitochondrial COI barcode region, trimmed (657 to 750 bp)
**Primary file:** `socal_mosquitoes.fasta`
**List of accessions:** `accession_list.txt`

## Citation

All GenBank accessions were extracted from:

**Hoque MM, Valentine MJ, Kelly PJ, Barua S, Barrantes Murillo DF, Wang C.** (2022)
*Modification of the Folmer primers for the cytochrome c oxidase gene facilitates identification of mosquitoes.*
Parasites & Vectors 15:437.
DOI: [10.1186/s13071-022-05494-2](https://doi.org/10.1186/s13071-022-05494-2)

### Paper Summary

The Hoque et al. 2022 study developed improved COI primers (AUCOS - Auburn University COI System) for mosquito identification, which showed superior performance compared to the traditional Folmer primers (FCOS). The AUCOS system:
- Successfully amplified 67.5% of mosquito samples vs 16.7% with FCOS
- Provided higher quality sequence data
- Correctly identified Aedes, Anopheles, Deinocerites, and Uranotaenia species
- Had challenges with Culex species identification (common issue in mosquito barcoding)

## Species in the File

Each name is the organism given in that sequence's own GenBank record.

| Genus | Organisms | Sequences |
|-------|-----------|-----------|
| Aedes | 5 | 10 |
| Anopheles | 9 | 9 |
| Culex | 10 | 17 |
| Ochlerotatus | 3 | 3 |
| Psorophora | 5 | 5 |
| Deinocerites | 1 | 1 |
| Mansonia | 1 | 1 |

`accession_list.txt` lists every organism with its accessions and lengths.

## File Format

**File:** `socal_mosquitoes.fasta`
**Format:** FASTA nucleotide sequences
**Headers:** `>Genus_species_AccessionNumber Organism`

Example:
```
>Aedes_aegypti_MN299002.1 Aedes aegypti
CATTGGTCAACAAATCATAAAGATATTGGAACTTTATATTTCATTTTTGGAGTATGATCTGGAATAGTCGGAACTTCTCT...
```

## How This File Was Made

1. The accessions in Tables 2 and 3 of Hoque et al. 2022 were downloaded from GenBank.
2. Where both AUCOS primers were found in a sequence, it was trimmed to the region between them, the same region your reads cover. Where they were not found, a sequence of 640 to 800 bases was kept as downloaded and a longer one was cut to its first 750 bases (the 2025 trimming script, `trim_references_to_barcode.py`).
3. Each header was set to the organism named in its own GenBank record, and an accession that appeared more than once was kept once.

## Usage

`./run-analysis.sh align` adds these sequences to your consensus sequences and aligns them all with MAFFT. The BLAST step searches GenBank itself, not this file.

## Notes and Limitations

1. **Culex species identification:** As noted in the original paper, COI barcoding has challenges distinguishing between closely related Culex species, particularly within the Cx. pipiens complex (pipiens, quinquefasciatus, and their hybrids).

2. **Geographic variation:** These sequences represent global samples. Local California populations may show some sequence variation.

3. **Missing accession:** One accession (KR653634.100) could not be downloaded because the accession number in the original paper is malformed.

4. **Taxonomic updates:** Mosquito taxonomy is actively being revised. Some species names or classifications may have been updated since original sequence submission. For example, GenBank lists some records under *Ochlerotatus* that other sources place in *Aedes*.

## References

1. Hoque MM, Valentine MJ, Kelly PJ, Barua S, Barrantes Murillo DF, Wang C. (2022) Modification of the Folmer primers for the cytochrome c oxidase gene facilitates identification of mosquitoes. Parasites & Vectors 15:437. https://doi.org/10.1186/s13071-022-05494-2

2. Folmer O, Black M, Hoeh W, Lutz R, Vrijenhoek R. (1994) DNA primers for amplification of mitochondrial cytochrome c oxidase subunit I from diverse metazoan invertebrates. Molecular Marine Biology and Biotechnology 3:294-299.

3. Hebert PDN, Cywinska A, Ball SL, DeWaard JR. (2003) Biological identifications through DNA barcodes. Proceedings of the Royal Society B 270:313-321.

---

**License:** Data from public GenBank records
