# Human holo redocking | prespecified external check

This is a known-site pose recovery test for the BioAgent 0.76.0 engine at
[`f0e6121`](https://github.com/tyb-sdu/bioagent-skills/commit/f0e612159775ac7b10aa4e01586e65da73c1822f).
It tests a new set of structures without choosing parameters on those structures.
It does not evaluate unknown pockets, unseen target families, activity or binding affinity.

## Freeze before prediction

1. Start from the [authors' published 308 identifiers](https://github.com/maabuu/posebusters/issues/16)
   for the [PoseBusters benchmark](https://doi.org/10.1039/D3SC04185A).
   Use identifiers only. Record obsolete entries, retain one human protein entity with
   one UniProt accession, and exclude the four development ligands and target accessions
   listed in [cohort.py](cohort.py). A related protein or scaffold can still occur.
2. Sort the [census](human.csv) by ascending SHA-256 of the ASCII string
   `bioagent-holdout-v1:PDB_CCD` with uppercase codes. Select the first 16 compatible
   complexes with distinct UniProt and CCD IDs. The cap controls runner time. Log every
   decision, including unused reserves. No reference pose scores enter selection.
3. Use the first author chain and residue number containing the specified ligand, in
   lexicographic chain and numeric residue order. Require one-character author chains,
   blank or A alternative locations, no ligand LINK record, a protein heavy atom within
   4 Å and no other chain or non-water component within 4 Å in the asymmetric unit.
   Check the deposited SDF against all ligand heavy atoms in the PDB and the CCD ideal
   ligand for connectivity, charge and stereochemistry. Keep the unmodified protein
   ATOM heavy atoms on that chain. Require standard Meeko receptor preparation.
   No receptor repair, cofactor modeling, reference plausibility filtering or docking
   during staging. These restrictions limit the population to compatible cases.
4. Commit the selection log, cases and checksums before running any predictions.
   Keep answers separate. The predictor receives the rigid holo chain, CCD ideal
   ligand and deposited ligand heavy-atom centroid rounded to 0.001 Å. It cannot
   see the experimental orientation or internal conformation. The public answer
   key is available to the evaluator only after the ranked predictions are saved.

## Locked endpoint

Use the original Vina engine, one CPU, seed 20261222, exhaustiveness 16, a 20 Å cube
and up to nine ranked poses. Use CCD ideal starting conformers with explicit H for
all cases. No per-target exception, conformer search, second seed or reranking.

The primary endpoint is the fraction of **all 16** for which **rank 1** has symmetry-aware
heavy-atom RMSD ≤ 2.0 Å in the receptor frame (RDKit CalcRMS without fitting) and
passes every non-RMSD check in PoseBusters 0.6.5 redock. Report a descriptive 95%
Wilson interval. Report RMSD alone and recovery by any single returned pose separately.
The latter uses the answer to pick a pose and is diagnostic. All unscorable cases,
timeouts and engine errors count as misses. Missing or tampered artifacts invalidate
the run. Never substitute another case or pool the four development controls.

Once results are inspected these cases become regression controls. Any adaptation
requires an untouched panel for a fresh performance estimate.

The [PDB archive and CCD data](https://www.rcsb.org/pages/policies) are available
under CC0. Cite the individual structure entries and their primary papers when reusing
them. This is a new subset and input preparation, not a reproduction of the full paper.
