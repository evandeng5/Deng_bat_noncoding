# Motif scans for RYR2-P and CAMK2D-E

Figure 3D and 3K compare predicted motif occurrences in orthologous sequences. The source tables and the current manuscript differ on the nucleotide background used for scoring. The workflow runs both settings and records their hits separately.

## Windows and inputs

| Element | Archived motif label | GRCh38 window (1-based, inclusive) | Human bases | MSA columns | Study sequences |
|---|---|---|---:|---:|---:|
| RYR2-P | BAR073 | chr1:237,041,929–237,042,278 | 350 | 478 | 14 bats + 6 outgroups |
| CAMK2D-E | BAR250 | chr4:113,760,171–113,760,366 | 196 | 298 | 15 bats + 6 outgroups |

These cCRE-guided windows extend beyond the illustrated deletion subregions. With `input_type: maf`, the extractor reads chr1 and chr4 from the same `discovery.maf` path pattern as the discovery workflow (plain or gzip). You can also set a `maf` path under an individual locus. The extractor clips overlapping blocks to the human coordinates, orders them by reference position and joins their aligned columns. Species absent from a block receive gap padding. Incomplete or overlapping reference coverage raises an error. With `input_type: aligned`, supply the archived gap-preserving FASTA files for both windows. Sequence identifiers must match the project species labels. [Motif configuration](../config/motifs.yaml)

Download the complete H14CORE v14 MEME-format file to the configured database path. The workflow verifies 1,595 matrices and SHA-256 `852c05f10240c510ed49a31fef643e7aeed20b672861fb253ab1815cc2fb0326`. [HOCOMOCO v14 motif file](https://hocomoco14.autosome.org/final_bundle/hocomoco14/H14CORE/formatted_motifs/H14CORE_meme_format.meme)

```sh
snakemake --cores 2 --use-conda motifs
```

For each species, the workflow removes alignment gaps and N characters, retains a base-to-column map, and scans both strands with FIMO 5.5.9 at a nominal per-match P threshold of 0.005. The `fimo.tsv` and `mapped_hits.tsv` files are under `results/motifs/{locus}/{background}/`. Sequence and alignment coordinates are 1-based and inclusive. A minus-strand hit retains increasing start and end coordinates and FIMO's strand-oriented matched sequence.

## Which background recovers the figure source?

The comparison below uses the two archived aligned FASTAs and the complete H14CORE file. A coordinate match requires the motif ID, species, ungapped interval, alignment interval, strand and matched sequence to agree. A numerical match additionally requires equality of FIMO's reported score and nominal P.

| Background | Locus | Full scan hits | Curated coordinate matches | Curated numerical matches |
|---|---|---:|---:|---:|
| `nrdb` (FIMO default) | RYR2-P | 233,011 | 66/66 | 66/66 |
| `nrdb` | CAMK2D-E | 86,010 | 50/50 | 50/50 |
| `uniform` (manuscript Methods) | RYR2-P | 142,675 | 66/66 | 0/66 |
| `uniform` | CAMK2D-E | 62,020 | 48/50 | 0/50 |

The two CAMK2D-E occurrences that cross the threshold are HAND2 matches in mouse (P = 0.00465 with NRDB, 0.00566 with uniform) and cattle (0.00497 and 0.00580). The source-table results support this Methods wording: “Both strands were scanned with FIMO 5.5.9 against 1,595 HOCOMOCO H14CORE matrices using FIMO’s non-redundant database nucleotide background and a nominal per-match threshold of P < 0.005.”

The 116 source-table occurrences comprise five distinct motifs at each locus. The final CAMK2D-E panel displays four numbered motifs. The scan and source table alone do not establish which four were placed in the final artwork. Motif predictions describe sequence matches; biological occupancy requires independent evidence. The archived source tables permit direct testing of the curated occurrences. They do not provide an independent benchmark for every hit in the full scans.

The RYR2-P extraction was also checked from original project MAF blocks and matched all 20 archived aligned sequences exactly. The local chr4 MAF excerpt starts 41 bases into the CAMK2D-E window; the archived complete aligned FASTA supplied the CAMK2D-E scan in this check.

To verify numerical matches with the original curated tables:

```sh
python tests/motifs/verify_hits.py results/motifs/RYR2-P/nrdb/mapped_hits.tsv /path/to/BAR073.msa_hits.tsv
python tests/motifs/verify_hits.py results/motifs/CAMK2D-E/nrdb/mapped_hits.tsv /path/to/BAR250.msa_hits.tsv
```
