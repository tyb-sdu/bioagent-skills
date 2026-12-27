# RCSB PDB reference structures

The public benchmarks use fixed, whitespace-normalized PDB and SDF files. [sources.json](sources.json)
records each RCSB PDB download URL and SHA-256 of the bundled bytes. The 2XHT files are shared
with [the original case](../hsp90_data/NOTICE.md). All other snapshots were staged by
[GitHub Actions](https://github.com/tyb-sdu/bioagent-skills/actions/runs/52114025586).

| Structure | Ligand instance (author numbering) | Receptor | Omitted incomplete residue |
| --- | --- | --- | --- |
| [2XHT](https://doi.org/10.2210/pdb2XHT/pdb) | C0Y A1224 | Human Hsp90α | Lys224 |
| [3MXF](https://doi.org/10.2210/pdb3MXF/pdb) | JQ1 A1 | Human BRD4 | Lys141 |
| [1M17](https://doi.org/10.2210/pdb1M17/pdb) | AQ4 A999 | Human EGFR | None |
| [1IEP](https://doi.org/10.2210/pdb1IEP/pdb) | STI A201 | Mouse c-Abl | None |

The PDB archive and chemical component data are available under CC0 1.0.
See [RCSB PDB data-use policy](https://www.rcsb.org/pages/policies). Cite the linked
entries and their primary articles when using these structures in research.
The panel was selected for single-chain pockets with a separately available CCD
conformer. It is independent of the PoseBusters benchmark collection.
