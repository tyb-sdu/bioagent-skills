# Reviewed software coverage

This is an installation catalog, not a claim that the agent can perform every scientific analysis or install every tool with one click. Each software package has one `catalog/<id>.json` recipe. The 10 Agent Skills describe reusable workflows shared by many recipes. Run `python scripts/bioinstall.py coverage` for live counts, `tasks` for all task labels, and `plan <id>` for a platform-specific assessment.

The table assigns each of the 69 reviewed packages to one primary domain. **Auto** means a pinned conda/PyPI route exists for selected OS/architectures. **Guide** means the agent presents reviewed installation instructions. The [analysis workflows](REMOTE_ANALYSIS.md) are tracked separately.

| Primary domain | Auto | Guide |
| --- | --- | --- |
| Protein/complex structure prediction | — | AlphaFold 2, AlphaFold 3, Boltz-2, LocalColabFold, RoseTTAFold3, MODELLER |
| Protein design | — | ProteinMPNN, LigandMPNN, RFdiffusion, RFdiffusion3, Rosetta, PyRosetta |
| Docking and interactions | AutoDock Vina, smina, Meeko, ProLIF | AutoDock-GPU, GNINA, DiffDock, HADDOCK3, LightDock, PLIP, BINANA |
| Protein binding-pocket detection | fpocket | P2Rank |
| Secondary-structure assignment and atomic validation | DSSP | MolProbity |
| Structure comparison and peptide geometry | Biotite, PeptideBuilder | US-align, TM-align |
| Molecular dynamics and free energy | GROMACS, OpenMM, MDAnalysis, MDTraj, OpenMMForceFields, ProDy | NAMD, AmberTools, OpenFE |
| Structure preparation, electrostatics and surface analysis | RDKit, PDBFixer, PROPKA, FreeSASA, Open Babel, ParmEd, Gemmi, PDB2PQR, APBS, pdb-tools | — |
| Nucleic-acid thermodynamics and simulation | ViennaRNA (Python interface only) | NUPACK 4, oxDNA, RNAstructure |
| Cryo-EM processing and model building | — | RELION, CryoSPARC, ModelAngelo, Phenix, Coot |
| Molecular visualization | — | VMD, UCSF ChimeraX, PyMOL Open Source |
| Quantum chemistry | Psi4 | — |
| Bulk transcriptome differential expression | — | DESeq2, limma, PyDESeq2 |
| Single-cell expression analysis | — | Scanpy, Seurat |
| Gene-set enrichment | — | GSEApy |

Read [installation-test boundaries](INSTALL_TESTING.md) before interpreting the automatic routes. Each declared operating-system route of the 26 automatic recipes has a configured installation smoke job, but only a subset of its declared architectures may be tested, and a configured job is not a passing result. Model weights, genetic databases, GPU drivers, commercial permissions, user registration, scientific input preparation, and research computation are not silently supplied by this repository.
