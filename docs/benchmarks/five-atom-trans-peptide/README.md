# Five-atom trans peptide template for backbone repair

The benchmark removes known backbone atoms from 29 pocket sites in four crystal structures and asks each method to put them back. Both PDBFixer arms use the same fork revision, seed 42 and built-in relaxation. The prototype changes only the starting positions of missing backbone atoms for which a five-atom peptide unit can be fitted. The third arm uses native template-guided Boltz-2 predictions on the same partial protein fragments. [Fork revision](https://github.com/ad-atomica/atomica-pdbfixer/tree/600f4913a5ca961d59df2defa50caf4f4bb472a8)

## Results

Each cell gives median RMSD in Å for the hidden atoms and the number of repairs passing Atomica's geometry checks. Each mask contributes equally, including repairs that failed geometry.

| Hidden atoms | Current fork | Five-atom fork prototype | Template-guided Boltz-2 |
| --- | --- | --- | --- |
| One atom | 0.142 · 82/116 | 0.076 · 116/116 | 0.042 · 116/116 |
| Two to four atoms | 0.491 · 159/348 | 0.077 · 348/348 | 0.090 · 344/348 |
| Eight atoms across two adjacent residues, both side chains present | 1.747 · 0/4 | 1.621 · 0/4 | 0.143 · 4/4 |

For the one- to four-atom cases, the five-atom fit improved final RMSD relative to the current fork in 429/464 paired comparisons. Every supplied atom retained its coordinates across all 1,404 repairs. The eight-atom cases exposed the limit of local placement. In each case the five-atom unit could place two atoms and the fork initialized the other six from its residue templates.

![Distribution of coordinate errors for one-atom and multi-atom repairs](error-distributions.png)

The per-mask data include all 468 cases and all three methods, the mask identities, geometry outcomes, largest individual errors and SHA-256 hashes. The grouped results also give the 95th percentile and worst RMSD by missing-atom pattern and protein. [Per-mask measurements](per-mask.csv) · [Grouped results](summary.csv)

## Inspect or verify the evidence

The archive contains the four source deposits, 468 masked inputs, Boltz-2 donors, 1,404 final structures, initial and final PDBFixer coordinates, template fit records, checksums and the scripts used to produce and score the comparison. The original experiment's method and environment are documented in `five-atom-comparison/README.md` inside the archive. [Download the evidence archive](five-atom-peptide-evidence.tar.xz)

Archive SHA-256 is `d2f3e4a8e095d4c23699b842711f8ac8d29712380eff0e964cf783199730eb72`.

To check the coordinates and RMSDs independently, download and extract the archive in an empty directory. The verifier requires Python 3.10 or newer, Gemmi and NumPy.

```sh
tar -xJf five-atom-peptide-evidence.tar.xz
python five-atom-comparison/verify.py
```

The independent check reads all 1,404 saved structures, compares 3,036 individual hidden-atom errors and verifies 947,370 retained-atom coordinate records. The recorded geometry results come from Atomica's placed-atom checks for bonds, clashes, stereochemistry and completed peptide frames. The reported cases overlap within four proteins. All tested peptide bonds are internal and trans. These data cover backbone atoms in partially observed residues. Cis bonds, termini, whole missing residues and side-chain placement require separate evidence.

Source structures are streptavidin, calmodulin, FKBP12 and Crk SH3. The deposited binding partners identify pocket sites. The repairs received protein alone. [1STP](https://www.rcsb.org/structure/1STP) · [1CLL](https://www.rcsb.org/structure/1CLL) · [1FKF](https://www.rcsb.org/structure/1FKF) · [1CKA](https://www.rcsb.org/structure/1CKA)
