# Structure Generation

[← Back to Tool Reference](../tool_reference.md)

---

### BoltzGen

Generates protein binders (proteins, peptides, or nanobodies) targeting specified molecules using an end-to-end pipeline that combines diffusion-based backbone generation, inverse folding, structure prediction, and multi-metric filtering.

**Tags**: generate-backbone, design-sequence, protein, small-molecule, nucleic-acid, complex, binding, interactions, sasa, binder-design, covalent, symmetry, motif-scaffolding, all-atom

**References**:
- https://github.com/HannesStark/boltzgen
- https://www.biorxiv.org/content/10.1101/2025.11.20.689494v1.full.pdf

**Installation**: Install BoltzGen via pip with Python ≥3.11:
```bash
mamba create -n boltzgen python=3.11
mamba activate boltzgen
pip install boltzgen
```

**Resources**: GPU needed. Generation of 1000 designs for a small-molecule binder of 140-180 residues from design to affinity takes approx. 12-14 h (A100) or 6-7 h (H100). The analysis step requires 64 GB of memory.

**Parameters**:

The design can be specified manually (Option 1, a full YAML/dict) or built automatically from BioPipelines inputs (Option 2). Provide either `design_spec`, or one of the automatic-build inputs.
- `design_spec`: Union[str, Dict] = None - Option 1: YAML configuration string/dict or path to YAML file defining:
  - Target entities (proteins, ligands from .cif/.pdb files)
  - Binder specification (sequence ranges like "80..140")
  - Binding site constraints (binding_types, not_binding)
  - Secondary structure specifications (helix/sheet/loop)
  - Structural constraints (disulfide bonds, covalent connections)
- `ligand`: Union[DataStream, StandardizedOutput] = None - Option 2 (for `protocol="protein-small_molecule"`): compounds stream to build a small-molecule target from.
- `target_structure`: Union[str, DataStream, StandardizedOutput] = None - Option 2 (for `protocol="protein-anything"`): target structure to build the design spec from.
- `binder_spec`: Union[str, Dict] = None - Option 2: binder specification (e.g. sequence range) for automatic building.
- `binding_region`: str = None - Option 2: binding-site region on the target.
- `protocol`: str = "protein-anything" - Design protocol:
  - "protein-anything": General protein binder design
  - "peptide-anything": Peptide binder design
  - "protein-small_molecule": Protein-small molecule binder design
  - "nanobody-anything": Nanobody design
- `num_designs`: int = 10000 - Total designs to generate
- `budget`: int = 100 - Final number after diversity filtering
- `design_checkpoints`: Optional[List[str]] = None - Model checkpoint paths
- `step_scale`: Optional[float] = None - Diffusion step scale
- `noise_scale`: Optional[float] = None - Diffusion noise scale
- `diffusion_batch_size`: Optional[int] = None - Samples per trunk run (auto if None)
- `inverse_fold_num_sequences`: int = 1 - Sequences per backbone
- `skip_inverse_folding`: bool = False - Skip sequence redesign
- `alpha`: float = None - Quality/diversity trade-off (0.0=quality only, 1.0=diversity only; None uses the pipeline default)
- `filter_biased`: bool = True - Remove amino acid composition outliers
- `refolding_rmsd_threshold`: Optional[float] = None - RMSD cutoff against the refolded model for the highest-confidence subset
- `additional_filters`: Optional[List[str]] = None - Hard threshold expressions (e.g., ["design_ALA>0.3"])
- `metrics_override`: Optional[Dict[str, float]] = None - Per-metric ranking weights
- `devices`: Optional[int] = None - Number of GPUs (auto-detect if None)
- `reuse`: Union[DataStream, StandardizedOutput, str, None] = None - Resume an interrupted run (pass the previous run's output or path)
- `steps`: Optional[List[str]] = None - Run only specific pipeline steps
- `cache_dir`: Optional[str] = None - Model download location

Which streams and tables exist depends on `steps`. With the default full pipeline all of them are produced.

**Streams**:
- `structures` — the designs as mmCIF. Which set you get depends on `steps`: with `filtering`, the top-`budget` ranked designs, ids `rank01…rank<budget>`; when `folding`/`design_folding` runs *without* `filtering`, the refolded intermediate designs instead. Either way the stream is reached as `.streams.structures`.
- `sequences` (only with the `filtering` step) — value-based sequences of the ranked designs.

**Tables** (only produced if the corresponding step runs):
- `aggregate_metrics` (`analysis` step) — one row per design:

  | id | file_name | designed_sequence | designed_chain_sequence | num_prot_tokens | num_lig_atoms | num_resolved_tokens | num_tokens | num_design | UNK_fraction | GLY_fraction | ALA_fraction | CYS_fraction | SER_fraction | PRO_fraction | THR_fraction | VAL_fraction | ILE_fraction | ASN_fraction | ASP_fraction | LEU_fraction | MET_fraction | GLN_fraction | GLU_fraction | LYS_fraction | HIS_fraction | PHE_fraction | ARG_fraction | TYR_fraction | TRP_fraction | loop | helix | sheet | liability_score | liability_num_violations | liability_high_severity_violations | liability_medium_severity_violations | liability_low_severity_violations | native_rmsd | native_rmsd_bb | native_rmsd_refolded | native_rmsd_bb_refolded | bb_rmsd | bb_rmsd_design | bb_rmsd_target | design_ptm | design_iptm | design_to_target_iptm | min_design_to_target_pae | min_interaction_pae | affinity_pred_value | affinity_probability_binary1 |
  |----|-----------|-------------------|-------------------------|-----------------|---------------|---------------------|------------|------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|------|-------|-------|-----------------|--------------------------|------------------------------------|--------------------------------------|-----------------------------------|-------------|----------------|----------------------|-------------------------|---------|----------------|----------------|------------|-------------|-----------------------|--------------------------|---------------------|---------------------|------------------------------|

  **Units.** `affinity_pred_value` comes from the same Boltz affinity head as Boltz2: `log10(IC50)` with IC50 in µM, so **lower is stronger**. `affinity_probability_binary1` is the probability the design binds at all, 0–1, **higher is more likely**. Neither is comparable to another tool's affinity number.

- `per_target_metrics` (`analysis` step) — one row per target:

  | target_id | num_prot_tokens | num_lig_atoms | num_resolved_tokens | num_tokens | num_design | UNK_fraction | GLY_fraction | ALA_fraction | CYS_fraction | SER_fraction | PRO_fraction | THR_fraction | VAL_fraction | ILE_fraction | ASN_fraction | ASP_fraction | LEU_fraction | MET_fraction | GLN_fraction | GLU_fraction | LYS_fraction | HIS_fraction | PHE_fraction | ARG_fraction | TYR_fraction | TRP_fraction | loop | helix | sheet | liability_score | liability_num_violations | bb_rmsd | bb_rmsd_design | design_ptm | design_iptm | design_to_target_iptm | min_design_to_target_pae | affinity_pred_value | affinity_probability_binary1 |
  |-----------|-----------------|---------------|---------------------|------------|------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|--------------|------|-------|-------|-----------------|--------------------------|---------|----------------|------------|-------------|-----------------------|--------------------------|---------------------|------------------------------|

- `all_designs_metrics` (`filtering` step) — every design, ranked:

  | id | final_rank | designed_sequence | designed_chain_sequence | num_design | affinity_probability_binary1 | design_to_target_iptm | min_design_to_target_pae | design_ptm | filter_rmsd | designfolding-filter_rmsd | plip_hbonds_refolded | delta_sasa_refolded | design_largest_hydrophobic_patch_refolded | design_chain_hydrophobicity | design_hydrophobicity | loop | helix | sheet | file_name |
  |----|------------|-------------------|-------------------------|------------|------------------------------|-----------------------|--------------------------|------------|-------------|---------------------------|----------------------|---------------------|-------------------------------------------|-----------------------------|-----------------------|------|-------|-------|-----------|

- `final_designs_metrics` (`filtering` step) — the same schema, cut to the top `budget`:

  | id | final_rank | designed_sequence | designed_chain_sequence | num_design | affinity_probability_binary1 | design_to_target_iptm | min_design_to_target_pae | design_ptm | filter_rmsd | designfolding-filter_rmsd | plip_hbonds_refolded | delta_sasa_refolded | design_largest_hydrophobic_patch_refolded | design_chain_hydrophobicity | design_hydrophobicity | loop | helix | sheet | file_name |
  |----|------------|-------------------|-------------------------|------------|------------------------------|-----------------------|--------------------------|------------|-------------|---------------------------|----------------------|---------------------|-------------------------------------------|-----------------------------|-----------------------|------|-------|-------|-----------|

**Notes**:
- **Residue indexing**: All residue indices start at 1 and use canonical mmcif `label_asym_id`, not `auth_asym_id`
- **Sequence specification**: Use ranges like "80..140" for random length, "15..20AAAA" for random prefix + fixed tail
- **Output structure**: Pipeline generates intermediate designs, inverse-folded structures, and final ranked designs with comprehensive metrics
- **Small molecule binders**: From the preprint:
```text
Our computational design pipeline generated on the order of 10 or 20 thousands designs of length 140 to 180 residues for each target. The initial set was filtered to a highest-confidence subset of 100 designs based on RMSD < 2.5 Å relative to the Boltz-2 refolded models. Within this filtered pool, designs were ranked using a composite metric (interaction score + Boltz score), which effectively integrates predicted structural fidelity with biophysical interaction quality. We slightly modify the weights of Boltz-2 metrics: design_iiptm: 1.1, design_ptm: 1.1, neg_min_design_to_target_pae: 1.1, plip_hbonds_refolded: 2, plip_saltbridge_refolded: 2, and delta_sasa_refolded: 2. To identify essential interactions, we fragmented the chemical groups of rucaparib and calculated the number of hydrogen bonds formed with each fragment. We prioritized designs forming hydrogen bonds with the carboxamide chemical groups, as this interaction is considered essential for specific binding.
```

**Example**:
```python
from biopipelines.boltzgen import BoltzGen

# YAML design specification
design_yaml = """
entities:
  - protein:
      id: C
      sequence: 80..140
  - file:
      path: target.cif
      include:
        - chain:
            id: A
"""

boltzgen = BoltzGen(
    design_spec=design_yaml,
    protocol="protein-anything",
    num_designs=10000,
    budget=100,
    alpha=0.5
)

# Access final designs
best_designs = boltzgen.tables.final_designs_metrics
```

**Example with File**:
```python
from biopipelines.boltzgen import BoltzGen

# Using external YAML file
boltzgen = BoltzGen(
    design_spec="designs/my_binder.yaml",
    protocol="peptide-anything",
    num_designs=5000,
    budget=50,
    additional_filters=["design_ALA<0.3", "filter_rmsd_design<2.5"]
)
```

---

### PocketGen

Designs a protein binding pocket tailored to a chosen target ligand. For each (scaffold, ligand) pair, PocketGen jointly redesigns the pocket residues' **sequence and side-chain atoms** so the pocket accommodates the ligand. One designed pocket per pair (8 samples per pair internally).

The scaffold must have the **ligand bound as HETATM** in the binding site — those coordinates define the pocket PocketGen edits. The ligand is supplied as a compounds stream carrying both the 3-letter `code` (present in the scaffold) and the canonical `smiles` (used as a bond-order template), typically `Ligand("CODE", smiles="...")`. See [The Ligand Contract](../developer_manual.md#the-ligand-contract-compounds--chemistry-structures--coordinates).

**Tags**: design-sequence, generate-backbone, protein, small-molecule, pocket, all-atom, sidechain

**References**: https://github.com/zaixizhang/PocketGen · https://www.nature.com/articles/s42256-024-00920-9

**Resources**: GPU. Request `Resources(gpu="A100")`. The environment's torch (1.13.1+cu117) lists kernels up to sm_86 only and warns that an H100 (sm_90) is not compatible. `gpu="any"` can land on an H100. The wrapper declares H100, H200 and GH200 as unsupported (`RESOURCE_REQUIREMENTS`), and generating the batch scripts warns when the request is one of them or may land on one.

**Environment**: `pocketgen`

**Installation**: `PocketGen.install()` clones the repo, creates the env, and downloads the pretrained checkpoint.

**Parameters**:
- `structures`: DataStream | StandardizedOutput (required) — Scaffold backbones with the ligand bound as HETATM.
- `ligand`: DataStream | StandardizedOutput (required) — Compounds stream with the bound ligand's `code` and `smiles`.

**Streams**:
- `structures` — relaxed PDB per pair (designed pocket grafted into the scaffold).
- `sequences` — designed pocket sequence per pair.

**Tables**:
- `sequences`: | id | structures.id | compounds.id | sample | sequence |
- `missing`: | id | removed_by | kind | cause |

**Example**:
```python
from biopipelines.pocketgen import PocketGen
from biopipelines.entities import PDB, Ligand

scaffold = PDB("2p16", convert="pdb")          # ligand bound as HETATM
lig = Ligand("GG2", smiles="...")               # CCD code + canonical SMILES
pg = PocketGen(structures=scaffold, ligand=lig)
```

---

### FLOWR

Generates 3D ligands inside a protein pocket by flow matching, de novo or conditioned on part of a reference ligand. Each input structure is one pocket, and FLOWR samples `num_molecules` new molecules in it, written as a `compounds` stream (SMILES) and a `structures` stream (one SDF pose per molecule, in the coordinate frame of the input structure).

The pocket is given in one of two ways. With `ligand`, a ligand bound in each structure (`Ligand("ZIT")` or the bare code `"ZIT"`; the first copy when a structure holds several; its `smiles`, when it has one, is the bond-order template) is the reference: FLOWR keeps the protein residues within `pocket_cutoff` of it, the reference sets the molecule size, and its atoms can be held fixed by `conditioning`. With `pocket_residues`, a chain-aware selection such as `"A10-25+B7"` is the pocket and `num_heavy_atoms` sets the size; there is no reference, so no conditioning. See [The Ligand Contract](../developer_manual.md#the-ligand-contract-compounds--chemistry-structures--coordinates).

`conditioning` keeps atoms of the reference ligand fixed at the reference coordinates while the rest of the molecule is generated: `"interaction"` the atoms that interact with the pocket (ProLIF, so the complex needs hydrogens: supply a protonated structure or set `protonate_pocket=True`), `"functional_group"` the functional-group atoms, `"scaffold"` the Murcko scaffold, `"linker"` everything but the linker, which is regenerated, and `"substructure"` the atoms matching the SMILES in `substructure`. When the reference has no atom of the requested kind, nothing is fixed. One task runs at a time, always at the reference size.

FLOWR does not score its molecules: upstream writes no per-molecule score, and the `pockets` table only counts what came back. Upstream keeps sampling until it has `num_molecules` valid molecules or reaches its round limit, then drops any molecule above 0.9 Tanimoto similarity (ECFP4) to an earlier one, so a pocket can return fewer than requested; each missing id is a `filter` row in `missing`.

Not implemented: the checkpoint trained with explicit hydrogens, flexible (apo) pockets, interaction recovery and the other evaluation scripts, and the sampler options `coord_noise_std`, `categorical_strategy`, `ode_sampling_strategy` and `corrector_iters`. The upstream repository is no longer maintained; its authors continue the work in FLOWR.root.

**Tags**: generate-backbone, small-molecule, protein, pocket

**References**: https://github.com/jule-c/flowr · https://www.nature.com/articles/s43588-026-00998-8 · https://arxiv.org/abs/2504.10564

**Resources**: GPU. Upstream recommends at least 40 GB of GPU memory; lower `batch_cost` on a smaller card.

**Environment**: `FLOWR`

**Installation**: `FLOWR.install()` clones the repository, builds the env (torch 2.5.1, CUDA 11.8) and downloads `flowr_noHs.ckpt` (630 MB) from Zenodo record 15737419, checking its md5. The code is MIT-licensed according to the README and the paper, but the repository ships no LICENSE file. The checkpoint is licensed Creative Commons Attribution 4.0 International (cc-by-4.0) on Zenodo.

**Parameters**:
- `structures`: DataStream | StandardizedOutput (required) — Protein or complex structures, PDB.
- `ligand`: str | DataStream | StandardizedOutput — Reference ligand bound in each structure (residue code, or a compounds stream). Exactly one of `ligand` and `pocket_residues`.
- `pocket_residues`: str — Chain-aware residue selection that is the pocket, e.g. `"A10-25+B7"`; a bare chain letter takes the whole chain.
- `num_molecules`: int — Molecules requested per pocket (default 100).
- `integration_steps`: int — Steps of the flow (default 100).
- `conditioning`: str — None (de novo), `"interaction"`, `"functional_group"`, `"scaffold"`, `"linker"` or `"substructure"`. Needs `ligand`.
- `substructure`: str — SMILES of the fragment kept fixed; required with `conditioning="substructure"`.
- `sample_sizes`: bool — Draw each molecule's size within 10 % of the reference (default: on for de novo generation from a reference ligand, off otherwise). Refused with `conditioning`.
- `num_heavy_atoms`: int — Molecule size from 5 to 80 heavy atoms; required with `pocket_residues`, not allowed with `ligand`.
- `pocket_cutoff`: float — Distance in A from the reference ligand within which residues enter the pocket (default 6.0).
- `protonate_pocket`: bool — Add hydrogens to the protein before the pocket is built (default False). Worked with `"interaction"` on streptavidin (1STP); on factor Xa (2P16) upstream's ProLIF step failed on the hydrogenated pocket (RDKit: explicit valence of a hydrogen is 4).
- `protonate_ligands`: bool — Add hydrogens to the generated molecules and relax them in the pocket; the poses are then the protonated ones (default False). Failed on both structures tried (2P16, 1STP): upstream's pocket reading raises an RDKit `KekulizeException` inside the protonation, swallows it and returns no molecule, so the pocket fails.
- `batch_cost`: int — Upstream's batch size knob (default 100).
- `seed`: int — Random seed (default 42).

**Streams**:
- `compounds` — one row per generated molecule, ids `<structure id>_<k>`.
- `structures` — one SDF pose per molecule, same ids.

**Tables**:
- `compounds`: | id | structures.id | sample | format | code | ccd | smiles |
- `pockets`: | id | pocket | n_requested | n_generated |
- `missing`: | id | removed_by | kind | cause |

**Example**:
```python
from biopipelines.flowr import FLOWR
from biopipelines.entities import PDB, Ligand

complex_ = PDB("2p16", convert="pdb")           # ligand bound as HETATM
gen = FLOWR(structures=complex_, ligand=Ligand("GG2", smiles="..."), num_molecules=50)

# keep the Murcko scaffold of the bound ligand and regenerate the rest
grown = FLOWR(structures=complex_, ligand=Ligand("GG2", smiles="..."), conditioning="scaffold")
```

---

### RFD4Proteina

Sequence-structure co-design with RFD4-Proteina (Baker Lab and NVIDIA GenAIR), an all-atom flow-matching model driven by a YAML condition spec. Each input structure becomes one design problem: a contig keeps residues of the input and inserts designed segments of variable length, and conditions say what is fixed, what is a hotspot and what is free. The model returns the designed structure and its sequence in one pass.

**Tags**: generate-backbone, design-sequence, protein, small-molecule, complex, pocket, motif-scaffolding, binder-design, all-atom

**References**:
- Code: https://github.com/RosettaCommons/RFD4-Proteina
- Docs: https://rfd4-proteina.org/latest/
- Condition spec reference: https://rfd4-proteina.org/latest/reference/yaml-json.html
- Weights: https://huggingface.co/nvidia/RFD4-Proteina

**License**: the code is BSD-3-Clause. The weights are covered by the same license, verbatim from the Hugging Face model card (`license: bsd-3-clause`): "The RFD4-Proteína model and weights are released under the BSD 3-Clause License, Copyright (c) 2026, Institute for Protein Design, University of Washington. Optional third-party assets distributed alongside the model — the AlphaFold2 and OpenFold3/AlphaFold3 refolding images and the OpenFold3 payload — carry their own upstream terms; see the note under *Other repository files* and their provenance files. The training data has its own source terms, described on the dataset card." The repository's GitHub page states the code license only; the model card is the source for the weights.

**Requirements**: Linux x86-64, Python 3.12, an NVIDIA GPU of Ampere generation or newer (upstream lists A100, H100, H200, L40S, RTX 6000 Ada and Blackwell parts) and a CUDA 13-compatible driver. aarch64 (Daint) is not supported.

**Installation**:

```python
RFD4Proteina.install()
```

creates the `RFD4Proteina` env (Python 3.12, `pip install "rfd4-proteina[all-cuda13]"` with the CUDA 13 build of PyTorch) and downloads the weights bundle (`config.json` and `model.safetensors`, about 1.7 GB) of `nvidia/RFD4-Proteina` into `folders.repositories.RFD4Proteina` (`<data>/rfd4_proteina` by default). The bundle is pinned to the Hub commit that the installed package's own `configs/inference.yaml` names (`hf_ckpt_revision`), resolved to a commit hash and written to `REVISION` next to the files. Runs load that directory with `hf_ckpt_path=<dir>`, so they are offline and a later move of the Hub's `main` cannot change them; the step log prints the revision.

**Tasks** (`task=`):

| Task | Status | What the wrapper writes |
|------|--------|-------------------------|
| `protein_binder` | implemented | Upstream's recommended PPI recipe: backbone of every preserved chain as one internal-coordinate group (`C_CRDGRP`), its full sequence (`C_SEQ`), and `hotspots` as `C_HOT`. Every preserved chain is taken to be a protein target. |
| `small_molecule_binder` | implemented | Nothing of its own. The ligand is part of the input structure and is kept by a preserved segment of the contig (`150, /0, B386`); upstream sequence-conditions ligands itself and the pose is left to the model unless `conditions` fix it. |
| `motif_scaffold` | implemented, indexed motifs | Every preserved segment is fixed in coordinates and identity (`C_CRD` and `C_SEQ`); the model designs the scaffold around it. |

Not implemented as a recipe, reachable only through `conditions` or forwarded overrides and untested: unindexed motifs and enzyme active sites with catalytic tip atoms (`C_IDX`), DNA binders, antibody and nanobody design, partial diffusion and inverse folding, reward-guided search, and the refolding metrics.

**Parameters**:
- `structures`: DataStream | StandardizedOutput - Input structures (target, motif or ligand complex). A CIF is used as it is; any other file (PDB) is converted to CIF with AtomWorks first, because upstream refuses PDB (it does not encode the bonds and charges the model consumes). The converted bonds and charges are not audited here: for a ligand that is not a CCD component, supply a CIF. A `Ligand(structures=..., codes=...)` output is accepted. Residue numbers in `contig` and `hotspots` are those of the input structure.
- `contig`: str - Upstream contig string, one for all inputs, e.g. `"50-120, /0, A17-131"`. `/0` breaks the chain, `A17-131` keeps a range of the input chain A, `50-120` is a designed segment of variable length, `E1:2-20` a named one (a trailing `P`, `R` or `D` sets the chain type). At least one preserved segment is required. Checked at construction against the rules upstream enforces. `contigs` is a synonym.
- `task`: str = "protein_binder" - "protein_binder", "small_molecule_binder" or "motif_scaffold".
- `hotspots`: str | dict = None - Interface atoms as `C_HOT`: `"A56:CG,OH;A115:CG,SD"` (atoms), `"A67,A89"` (whole residues) or `{"A56": "CG,OH"}`. Same spellings as `RFdiffusion3(select_hotspots=...)`.
- `conditions`: dict = None - Raw upstream conditions appended after the recipe, `{annotation: {value: [{"select": "sel('A/*/[10-20]')"}]}}`, for example `{"C_RAS": {"BURIED": [{"select": "sel('B')"}]}}`. Where selections overlap, later entries win. Annotations and selection syntax: the condition spec reference above.
- `num_designs`: int = 1 - Designs per input structure (upstream `num_replicates`, accepted as a synonym).
- `thinking`: str = "medium" - Trunk-evaluation budget over 60 denoising steps: "low", "medium" or "high". For `protein_binder` 120, 180 or 300 evaluations (`<budget>/front_loaded`); for `small_molecule_binder` and `motif_scaffold` 120, 150 or 180 (`<budget>/midpeak`), following upstream's task table and cookbook.
- `batch_size`: int = 1 - Designs generated in parallel on the GPU. Raise it only after the longest input fits at 1.
- `seed`: int = None - Random seed; a fresh one each run when unset.
- `metrics_tags`: list[str] = None - Upstream inline-metric tags that need no refolding oracle, e.g. `["design", "hotspot_conditioning"]`. Unset runs with `'~metrics'` (no scoring, the documented smoke-test path). Tags that run an AlphaFold 2/3 or OpenFold3 oracle (`*_refolding`, `antibody`) are refused because the install does not set those up; refold designs with Boltz2 or AlphaFold.
- `checkpoint`: str = None - Directory of a model bundle to load instead of the installed one.
- Further keyword arguments are forwarded as Hydra overrides, e.g. `**{"generation.args.nsteps": 80}`, or `compile_lengths="null"` to skip the minutes-long `torch.compile` warm-up on a first run. The keys the wrapper manages (`inputs`, `out_dir`, `num_replicates`, `batch_size`, `seed`, `recycle_strategy`, `hf_ckpt_path`, `hf_ckpt_revision`, `metrics_tags`, `compress_outputs`, `global_prefix`, `job_id`, `gen_njobs`, `subset_to_examples`, `hydra.run.dir`) are refused.

**Streams**: `structures` (one PDB per design, ids `<input id>_<1..num_designs>`; upstream numbers replicates from 0, the wrapper from 1), `sequences` (value-based, one row per polymer chain; a contig with a chain break declares the lazy `<structure>[_<?>]`, as RFdiffusion3 does).

**Tables**:
- `structures`:

  | id | structures.id | design | cif | pdb | n_chains | n_residues | fixed | designed |
  |----|---------------|--------|-----|-----|----------|------------|-------|----------|

  `structures.id` is the input structure the design came from, the provenance column named after the `structures` parameter and the same in all three tables. `design` is the replicate number 1..`num_designs`. `cif` is the annotated CIF `rfd4-generate` wrote (kept under `_execution/rfd4/inference_samples/`).

  `fixed` and `designed` are chain-aware selection strings (`"A1-65+A74-107"`) over the design's own numbering — the numbering its PDB carries — so they can be handed straight to a sequence designer: `ProteinMPNN(structures=rfd.streams.structures, fixed=(rfd.tables.structures, "fixed"))`. They are read off the generated CIF's per-atom conditioning annotation, not parsed from the contig, so they report the positions that were actually built: `fixed` are the coordinate-conditioned ones (the contig's preserved segments), `designed` the rest. A preserved segment whose parent has unresolved residues therefore comes out shorter than the contig asks for — `A50-73` on a parent missing 41-54 arrives as 19 positions, not 24 — and these two columns are where that shows. Both are empty for a design that failed, and for one whose CIF carries no conditioning annotation (the step log says so).

- `sequences`:

  | id | design | structures.id | source_pdb | chain | sequence | length |
  |----|--------|---------------|------------|-------|----------|--------|

  `design` is the id of the design the chain belongs to, the key the chain rows of one design are grouped by; it is the `id` of that design in `structures` and `metrics`, so `sequences` joins them with `left_on="design", right_on="id"`. Not to be confused with `structures.design`, the replicate number.

- `metrics` (upstream inline metrics, one row per design):

  | id | structures.id |
  |----|---------------|

  Plus one column per upstream metric when `metrics_tags` is set, prefixed by the metric key (e.g. `clash_metrics.frac_atoms_clashing_1p5A`; see the upstream metrics reference). The run record (`seed`, `ckpt_path`, `ckpt_name`) is kept; the `generation.*` configuration dump and the path columns are dropped. A design that scoring did not reach has NaN.

  **The two columns above are a minimum, not the full schema.** Which metrics upstream emits is known only once it has run, so the wrapper cannot declare them at configuration time: `rfd4proteina.tables.metrics` lists `id` and `structures.id` alone, while the written CSV carries every metric column as well. Read the file's header, not the declaration, to see what a given run produced.

- `missing`:

  | id | removed_by | kind | cause |
  |----|------------|------|-------|

  A design that was expected and not written, or whose conversion failed, is a `failure` row. The tool never filters on a metric.

**Example**:
```python
from biopipelines.rfd4proteina import RFD4Proteina

# Binder to PD-L1: keep chain A 17-131 of the target, design a 50-120 residue binder
binder = RFD4Proteina(
    structures=target,
    contig="50-120, /0, A17-131",
    hotspots="A56:CG,OH;A115:CG,SD;A123:CD2,OH",
    num_designs=8, batch_size=8,
    metrics_tags=["design", "hotspot_conditioning"],
)

# Small-molecule binder: the ligand is residue 386 of chain B of the input complex
pocket = RFD4Proteina(
    structures=complex_with_ligand,
    contig="150, /0, B386",
    task="small_molecule_binder", thinking="medium", num_designs=8,
)

# Indexed motif scaffolding: keep A10-25 and A60-70 and design around them
scaffold = RFD4Proteina(
    structures=motif,
    contig="A10-25, 20-40, A60-70, 20-40",
    task="motif_scaffold", num_designs=8,
)

# A condition outside the recipes, written in upstream's own spelling
fixed_pose = RFD4Proteina(
    structures=complex_with_ligand,
    contig="150, /0, B386", task="small_molecule_binder",
    conditions={"C_CRD": {True: [{"select": "is_ligand"}]}},   # fix the ligand pose
)
```

---

### RFdiffusion

Generates novel protein backbone structures using diffusion models. Designs de novo proteins or scaffolds functional motifs into new contexts.

**Tags**: generate-backbone, protein, complex, symmetry, motif-scaffolding, binder-design

**References**: https://www.nature.com/articles/s41586-023-06415-8

**Installation**: Go to the data directory, then clone the RFdiffusion git repository and download the weights as indicated in https://github.com/RosettaCommons/RFdiffusion. Create the SE3nv environment from the biopipelines directory:
```bash
mamba env create -f environments/SE3nv.yaml
mamba activate SE3nv
pip install -r environments/SE3nv_pip_requirements.txt
```
If the BioPipelines SE3nv.yaml fails (e.g., due to CUDA version mismatch), try the official environment file from the cloned RFdiffusion repository instead: `mamba env create -f env/SE3nv.yml`. Then install SE3Transformer and RFdiffusion:
```bash
cd env/SE3Transformer
pip install --no-cache-dir -r requirements.txt
python setup.py install
cd ../.. # change into the root directory of the repository
pip install -e . # install the rfdiffusion module from the root of the repository
```

**Parameters**:
- `contigs`: str | (TableInfo, column) - Contig specification (e.g., "A1-100", "10-20,A6-140"). Required for every mode except fold conditioning (which runs from a scaffold set). May be a table column reference resolved per-input-PDB at runtime — useful when each input structure needs its own contig.
- `pdb`: Optional[Union[DataStream, StandardizedOutput]] = None - Input PDB template(s) (optional). **When the input stream holds multiple structures, RFdiffusion now runs once per input PDB** (a runtime loop over the input ids), producing `num_designs` designs for each — so an upstream pose ensemble (e.g. PLACER's models) propagates fully into design instead of only the first structure being used. Not accepted together with fold conditioning (`scaffold_dir`, `target_ss`, `target_adj`), which takes its target from `target_path` and would ignore it; the combination is refused when the step is configured.
- `inpaint`: str | (TableInfo, column) = "" - Inpainting specification (also accepts a per-PDB table column reference)
- `inpaint_str`: str | (TableInfo, column) = "" - Secondary-structure inpainting specification (also accepts a per-PDB table column reference)
- `num_designs`: int = 1 - Number of backbone designs to generate per input PDB
- `active_site`: bool = False - Use active site model for small motifs (<30 residues)
- `steps`: int = 50 - Number of diffusion steps
- `partial_steps`: int = 0 - Partial diffusion steps
- `reproducible`: bool = False - Use deterministic sampling
- `design_startnum`: int = 1 - Starting number for design IDs
- `hotspot_res`: Optional[List[str]] = None - Interface residues the binder should engage, e.g. `["A30","A33","A34"]` (`ppi.hotspot_res`). Binder design only; requires `pdb`, or, under fold conditioning, `target_path` with `target_ss` / `target_adj`.
- `symmetry`: Optional[str] = None - Point group for symmetric-oligomer generation: a named group (`"tetrahedral"`, `"octahedral"`, `"icosahedral"`) or a cyclic/dihedral group (`"c4"`, `"d2"`). Switches to RFdiffusion's `symmetry` config; the run is unconditional, so `pdb` must not be set and `contigs` is the total assembly length. Pair with an `olig_contacts` guiding potential.
- `guiding_potentials`: str | GuidingPotential | List = None - Guiding potential(s) (`potentials.guiding_potentials`). Use the typed builder `RFdiffusion.GuidingPotential.olig_contacts(...)` (or `monomer_ROG`, `binder_ncontacts`, …); a raw hydra string or a list is also accepted.
- `guide_scale`: Optional[float] = None - Global multiplier on the guiding potential (`potentials.guide_scale`).
- `guide_decay`: Optional[str] = None - Potential decay over the trajectory (`potentials.guide_decay`): `"constant"`/`"linear"`/`"quadratic"`/`"cubic"`.
- `cyclic`: bool = False - Close the backbone into a macrocycle (`inference.cyclic`).
- `cyc_chains`: Optional[str] = None - Chain letter(s) to cyclize (`inference.cyc_chains`); requires `cyclic=True`.
- `provide_seq`: Optional[str] = None - Residue range(s) whose sequence is fixed during partial diffusion (`contigmap.provide_seq`); requires `partial_steps > 0`.
- `length`: Optional[str] = None - Total output length, exact or a range (`contigmap.length`, e.g. `"309"` or `"309-311"`). Constrains the *sum* of the diffused segments while each keeps its own range, so a two-linker contig `A1-20/1-4/B1-100/1-4/A50-90` with the total pinned admits (1,4) and (4,1) but not (1,1) or (4,4). Counts the whole chain, motif residues included.
- `noise_scale_ca` / `noise_scale_frame`: Optional[float] = None - Translational / rotational denoiser noise scale (`denoiser.noise_scale_ca` / `noise_scale_frame`); values < 1 (often 0) reduce diversity but raise quality, common for binder design.
- `inpaint_str_helix` / `inpaint_str_strand`: Optional[str] = None - Residues whose secondary structure is masked and forced to helix / strand (`contigmap.inpaint_str_helix` / `inpaint_str_strand`).
- `scaffold_dir`: Optional[str] = None - Directory of scaffold `_ss.pt` / `_adj.pt` files for fold conditioning (`scaffoldguided.scaffold_dir`); setting it (or `target_ss`/`target_adj`) turns on `scaffoldguided.scaffoldguided` and the run is driven by the scaffold set rather than `contigs`. It is one run named after the step, so the output ids are `<step name>_<n>` and no `pdb` input is accepted.
- `target_ss` / `target_adj`: Optional[str] = None - Precomputed target secondary-structure / block-adjacency tensor files (`scaffoldguided.target_ss` / `target_adj`). These are small per-target `.pt` inputs produced by upstream `helper_scripts/make_secstruc_adj.py` — **not** model weights. Setting either implies `scaffoldguided.target_pdb=True`.
- `target_path`: Optional[str] = None - Target structure for fold-conditioned binder design (`scaffoldguided.target_path`); the structure a `pdb` input would be in the other modes. Emitted only with `target_ss` / `target_adj`.
- `mask_loops`: Optional[bool] = None - Allow input loops to be remodelled (`scaffoldguided.mask_loops`).
- `sampled_insertion` / `sampled_N` / `sampled_C`: Optional[int] = None - Sampled scaffold length variation: total insertion, N-terminus, C-terminus (`scaffoldguided.sampled_insertion` / `sampled_N` / `sampled_C`).

The guiding-potential types differ per RFdiffusion variant, so each tool exposes its own `Tool.GuidingPotential` whitelisting only the types that model implements. Base `RFdiffusion.GuidingPotential` covers `monomer_ROG`, `monomer_contacts`, `olig_contacts`, `binder_ROG`, `binder_ncontacts`, `interface_ncontacts`, `substrate_contacts`; `RFdiffusionAllAtom.GuidingPotential` allows only `ligand_ncontacts`. Calling an unsupported builder raises.

**Streams**: `structures` (the `structures_map.csv` adds a `structures.id` parent-PDB provenance column in the PDB-conditioned case).

**Tables**:
- `structures`:

  | id | pdb | fixed | designed | source_fixed | plddt_mean | status |
  |----|-----|-------|----------|--------------|------------|--------|

  `fixed` / `designed` are chain-aware residue selections of the output; `source_fixed` is the motif's residues in the input PDB (motif scaffolding only). `plddt_mean` is RFdiffusion's own per-trajectory pLDDT averaged over residues at the final step (empty when the trb carries none).

- `missing`: | id | removed_by | kind | cause |

  One `failure` row per design an input's run did not make, its `cause` the error line that run printed (a crashed input is named and explained, and the step is marked FAILED for the designs it did not make), plus the upstream manifest forwarded. An input an upstream filter dropped never ran and is excused, not a failure. An upstream filter drops ids at execution time, after this step has declared its outputs; without the manifest the completion check counts those ids as outputs still owed and marks the step FAILED for inputs it correctly skipped.

**Examples**:
```python
from biopipelines.rfdiffusion import RFdiffusion

# Unconditional / motif scaffolding
rfd = RFdiffusion(contigs="50-100", num_designs=10)

# Symmetric oligomer (the GitHub-issue case): C3 with inter/intra contacts
rfd_sym = RFdiffusion(
    contigs="240", symmetry="c3", num_designs=4,
    guiding_potentials=RFdiffusion.GuidingPotential.olig_contacts(
        weight_intra=1, weight_inter=0.1,
        olig_intra_all=True, olig_inter_all=True),
    guide_scale=2, guide_decay="quadratic",
)

# Binder design with interface hotspots (low noise)
rfd_binder = RFdiffusion(
    contigs="A17-29/0 50-50", pdb=target,
    hotspot_res=["A23", "A26", "A27"],
    noise_scale_ca=0, noise_scale_frame=0, num_designs=20,
)

# Fold conditioning from a scaffold set (no contigs)
rfd_fold = RFdiffusion(scaffold_dir="./examples/ppi_scaffolds_subset", num_designs=10)
```

---

### RFdiffusion2

Enzyme active-site scaffolding and small-molecule binder design. Its defining capability is **atomic** motif specification: an active site is given as individual side-chain atoms (`contig_atoms`) that the model scaffolds either at fixed sequence positions (indexed) or anywhere along the chain (`contig_as_guidepost=True`, unindexed). Also supports RASA-conditioned buried-binder design. Distinct from RFdiffusionAllAtom (earlier all-atom model) and RFdiffusion3 (the foundry/rfd3 successor).

**Tags**: generate-backbone, protein, small-molecule, pocket, motif-scaffolding, all-atom, binder-design

**References**:
- Github: https://github.com/RosettaCommons/RFdiffusion2
- Docs: https://rosettacommons.github.io/RFdiffusion2/

**Installation**:

`RFdiffusion2.install()` clones the repo and runs the upstream `setup.py`, which downloads the model weights and the Apptainer container image (`rf_diffusion/exec/bakerlab_rf_diffusion_aa.sif`). The tool runs through that container — point `containers.RFdiffusion2` at the `.sif` in your `config.<variant>.yaml`. The download is large (30+ minutes); `python setup.py overwrite` resumes if interrupted.

**Parameters**:
- `ligand`: Union[str, DataStream, StandardizedOutput] - Bound ligand(s) as a compounds stream (`Ligand(codes="NAD")` or a tool's compounds output). Every id's 3-letter `code` is read at runtime and joined into `inference.ligand='NAD,OXM'`. A bare string is shorthand for `Ligand(codes=...)`.
- `pdb`: Union[DataStream, StandardizedOutput] - Input active-site/theozyme (or ligand-only binder target) structure(s). **Multiple input structures are iterated** — one design run per input PDB (`num_designs` each).
- `contigs`: str | (TableInfo, column) - Contig specification (RFdiffusion2 uses `,` separators, e.g. `"46,A106-106,59,A166-166,2,A169-169,23,A193-193,46"`, or a bare length like `"150"` for binder design). A string is broadcast to every input PDB; a table column reference is resolved per input-PDB id at runtime.
- `contig_atoms`: Dict[str, str] = None - Per-residue side-chain atoms defining the atomic motif, e.g. `{"A106": "NE,CD,CZ", "A166": "OD1,CG"}` → `contigmap.contig_atoms`.
- `contig_as_guidepost`: bool = True - True scaffolds the motif unindexed (the model places it); False keeps the indexed contig positions. → `inference.contig_as_guidepost`.
- `only_guidepost_positions`: str = None - Restrict guidepost treatment to these positions (e.g. `"A106"`); the rest stay indexed.
- `partially_fixed_ligand`: Dict[str, List[str]] = None - Per-ligand subset of atoms to keep fixed, e.g. `{"NAD": ["O7N", "C7N"]}` → `++inference.partially_fixed_ligand` (appended; not in the base config struct).
- `length`: str = None - Total design length for binder mode (e.g. `"150-150"`) → `contigmap.length`.
- `relative_sasa`: float = None - Relative-SASA target for RASA-conditioned binder design (e.g. `0` to fully bury). Enables `inference.conditions.relative_sasa_v2`.
- `num_designs`: int = 1 - Number of designs per input PDB.
- `design_startnum`: int = 1 - Starting design number.
- `deterministic`: bool = False - Fixed RNG for reproducible outputs.
- `seed_offset`: int = None - Seed offset when deterministic.

The sweep/benchmark orchestrator (`benchmark/pipeline.py`, `sweep.*`), the `stop_step='end'` sequence-fitting/folding follow-on, and PyMOL visualization are **not** wrapped — the framework owns scheduling and downstream sequence/fold steps are separate tools.

**Streams**: `structures` (`.pdb`, with `.trb` trajectory siblings)

**Tables**:
- `structures`: | id | pdb | fixed | designed | source_fixed | plddt_mean | status |
- `missing`: | id | removed_by | kind | cause |

  One `failure` row per design an input's run did not make, its `cause` the error line that run printed (a crashed input is named and explained, and the step is marked FAILED for the designs it did not make), plus the upstream manifest forwarded. An input an upstream filter dropped never ran and is excused, not a failure.

**Example** (active-site scaffolding, the open-source demo case):

```python
from biopipelines.rfdiffusion2 import RFdiffusion2
from biopipelines.entities import PDB, Ligand

site = PDB("/path/to/M0584_1ldm.pdb")
rfd2 = RFdiffusion2(
    pdb=site,
    ligand=Ligand(codes=["NAD", "OXM"]),  # one compounds stream, two codes -> inference.ligand='NAD,OXM'
    contigs="46,A106-106,59,A166-166,2,A169-169,23,A193-193,46",
    contig_atoms={"A106": "NE,CD,CZ", "A166": "OD1,CG",
                  "A169": "NH2,CZ", "A193": "NE2,CD2,CE1"},
    contig_as_guidepost=True,
    num_designs=8,
)
```

---

### RFdiffusion3

Third-generation all-atom diffusion model for protein design. Operates at the atomic level (4 backbone + 10 sidechain atoms per residue) rather than residue-level, enabling precise design of sidechain interactions with ligands, catalytic residues, DNA/RNA, and symmetric assemblies. Approximately 10× faster than RFdiffusion2 with higher success rates on enzyme design benchmarks.

**Tags**: generate-backbone, design-sequence, protein, small-molecule, nucleic-acid, symmetry, motif-scaffolding, binder-design, all-atom

**References**:
- Paper: https://www.biorxiv.org/content/10.1101/2024.11.13.623358v1
- Github: https://github.com/RosettaCommons/foundry/blob/production/models/rfd3
- Input: https://github.com/RosettaCommons/foundry/blob/production/models/rfd3/docs/input.md

**Installation**:

RFdiffusion3 is part of the foundry framework, which requires Python ≥3.12. Install in a dedicated conda environment:

```bash
srun --pty --time=02:00:00 --mem=16GB bash
mamba create -n foundry python=3.12
mamba activate foundry
pip install "rc-foundry[all]"
#Download model weights. Default is ~/.foundry/checkpoints
mkdir /home/$USER/data/rfdiffusion3
foundry install rfd3 --checkpoint-dir /home/$USER/data/rfdiffusion3
```
`RFdiffusion3.install()` does this itself. It counts an existing `foundry` env as installed only when `rfd3.engine` imports, and applies `environments/foundry.pip.txt` (which keeps `atomworks[ml]<3`) again to one that does not, so an env built before the pin is repaired in place.

**Parameters**:
- `contig`: str | (TableInfo, column) = "" - Contig specification defining protein chain ranges and design regions
  - Format: "A1-50,60-80,B1-100" (chain letters indicate motif from input PDB)
  - "/0" indicates chain break (adds 200aa jump)
  - Numbers without prefix = design new residues
  - May be a table column reference resolved per-input-PDB at runtime (each input structure gets its own contig)
- `contigs`: str | (TableInfo, column) - A first-class synonym for `contig=`, not a deprecated one: RFdiffusion, RFdiffusion2 and RFdiffusionAllAtom all spell this parameter `contigs`, so the plural has to work here too. It **binds the parameter** rather than being forwarded to the hydra CLI — which is what it used to do, since RFdiffusion3 renders untyped kwargs as `key=value` overrides: the plural was reported as a probable misspelling, passed through as a bogus override, and the job ran to completion producing unconditioned de-novo backbones with the motif silently discarded. Using it prints nothing. Passing `contig=` and `contigs=` together raises.
- `length`: Union[str, int] = None - Length range for designed regions (e.g., "50-150")
- `pdb`: Optional[Union[DataStream, StandardizedOutput]] = None - Input PDB structure(s), optional for de novo design. **Multiple input structures are iterated** — one design run per input PDB (`num_designs` each), so a pose ensemble propagates fully into design instead of only the first structure being used.
- `ligand`: Optional[Union[str, DataStream, StandardizedOutput]] = None - Ligand to design around (compounds stream or 3-letter code)
- `num_designs`: int = 1 - Number of designs to generate
- `num_models`: int = 1 - Number of models per design. Roughly equivalent to number of sequences per design in backbone-only design
- `prefix`: str = None - Base name for output designs
- `select_hotspots`: Union[str, Dict[str, str]] = None - Hotspot residues and/or specific atoms (e.g., {"A181": "CG2,CG1", "A407": "NE1,CZ2"})
- `select_fixed_atoms`: Union[bool, str, Dict[str, str]] = None - Chain ranges to control atomic constraints
- `select_buried`: Union[str, Dict[str, str]] = None - Residues/atoms to drive toward a buried environment (RASA). For a custom (non-CCD) ligand, code it `UNL` first (see the custom-ligand example) or the selection silently hits zero atoms.
- `select_partially_buried`: Union[str, Dict[str, str]] = None - Third RASA label between buried and exposed
- `select_exposed`: Union[str, Dict[str, str]] = None - Residues/atoms to drive toward a solvent-exposed environment
- `select_hbond_donor`: Dict[str, str] = None - Atoms to constrain as hydrogen-bond donors
- `select_hbond_acceptor`: Dict[str, str] = None - Atoms to constrain as hydrogen-bond acceptors
- `unindex`: Union[str, Dict[str, str]] = None - Unindexed motif components (no fixed sequence index) — the atomic-motif enzyme path (catalytic tip atoms) and diffused nucleic-acid motifs. Requires a contig or length; must not overlap the contig.
- `select_unfixed_sequence`: Union[bool, str, Dict[str, str]] = None - Components whose sequence is freed (diffused) rather than fixed. Excludes ligands/DNA (those keep fixed sequence).
- `redesign_motif_sidechains`: Union[bool, str] = None - Fixed-backbone sequence design over the motif when a contig is provided.
- `symmetry`: Union[str, Dict] = None - Symmetry group id ("C3", "D2", "T", "O", "I"); a string is shorthand for `{"id": ...}`. A dict may also set `is_unsym_motif` (comma list of contigs/ligands left unsymmetrized, e.g. DNA strands) and `is_symmetric_motif`. Setting this auto-selects the symmetry sampler.
- `ori_token`: Optional[List[float]] = None - Explicit origin/center-of-mass coordinates.
- `infer_ori_strategy`: str = None - Center-of-mass guidance strategy, "com" or "hotspots".
- `is_non_loopy`: bool = None - Non-loopy global conditioning.
- `plddt_enhanced`: bool = None - pLDDT enhancement (upstream default True).
- `partial_t`: float = None - Angstroms of noise for partial diffusion (≤15 recommended). Requires an input structure; `length` must not be set.
- `cfg`: bool = None - Enable classifier-free guidance (improves adherence to ligand burial / H-bond conditions).
- `cfg_scale`: float = None - CFG guidance strength (paper uses 2.0 for diffused-ligand binders).
- `step_scale`: float = None - Sampler step scale η (paper 1.5; higher = less diverse, more designable).
- `noise_scale`: float = None - Sampler noise γ₀ (paper 0.6; 0.0 for ODE sampling).
- `num_steps`: int = None - Number of denoising timesteps (paper 200).
- `center_option`: str = None - Centering, "all", "motif", or "diffuse".
- `seed`: int = None - Inference seed for reproducibility.
- `json_config`: Union[str, Dict] = None - Raw foundry JSON config (string or dict) to pass through directly
- `design_startnum`: int = 1 - Starting number for design IDs

The `cfg*`, `step_scale`, `noise_scale`, `num_steps`, `center_option`, and `seed` parameters are emitted as Hydra `inference_sampler.*` overrides on the `rfd3 design` command line (mapped to foundry keys: `noise_scale`→`gamma_0`, `num_steps`→`num_timesteps`). All other parameters above are written into the per-design inputs JSON.

**Streams**: `structures`, `sequences` (value-based, extracted from the designed backbones)

`sequences` carries **one row per chain**, as everything else in the framework does. A contig with no chain break declares one id per structure; a contig carrying `/0` declares the lazy `<structure>[_<?>]`, because the writer appends `_<chain>` only when a design actually has several chains. A downstream consumer selecting a bare `bb_1` against rows `bb_1_A, bb_1_B` matches nothing, so use the stream itself rather than hand-written ids.

RFdiffusion3 emits no `designs` stream, so `Grouped(rfd3)` has no default axis to partition by. To refold a multi-chain design as one complex, name the partition explicitly: `Grouped(rfd3.streams.sequences, groups=rfd3.streams.structures)`.

**Tables**:
- `structures`:

  | id | design | model | pdb | fixed | designed | contig | length | time | status |
  |----|--------|-------|-----|-------|----------|--------|--------|------|--------|

- `metrics` (per-design geometry and topology checks):

  | id | design | model | max_ca_deviation | n_chainbreaks | n_clashing_interresidue_w_sidechain | n_clashing_interresidue_w_backbone | ligand_clashes | ligand_min_distance | non_loop_fraction | loop_fraction | helix_fraction | sheet_fraction | num_ss_elements | radius_of_gyration | alanine_content | glycine_content | num_residues |
  |----|--------|-------|------------------|---------------|-------------------------------------|------------------------------------|----------------|---------------------|-------------------|---------------|----------------|----------------|-----------------|--------------------|-----------------|-----------------|--------------|

- `specifications` (what was actually sampled for each design):

  | id | design | model | sampled_contig | num_tokens_in | num_residues_in | num_chains | num_atoms | num_residues |
  |----|--------|-------|----------------|---------------|-----------------|------------|-----------|--------------|

- `missing`: | id | removed_by | kind | cause |

  One `failure` row per design an input's run did not make, its `cause` the error line that run printed (a crashed input is named and explained, and the step is marked FAILED for the designs it did not make), plus the upstream manifest forwarded. An input an upstream filter dropped never ran and is excused, not a failure. `rfd3 design` stops at the first input it cannot parse, so the inputs a batch left without outputs are run again one by one and a crash costs only its own input.

- `sequences`:

  | id | source_id | source_pdb | chain | sequence | length |
  |----|-----------|------------|-------|----------|--------|

**Example**:
```python
from biopipelines.rfdiffusion3 import RFdiffusion3

# De novo protein design
rfd3 = RFdiffusion3(
    contig="80-120",
    num_designs=10
)

# Binder design with hotspots
# You can see the name of each atom in pymol picking mode
# If your ligand pdb doesn't have numbering of atoms (e.g. C, C, ...) you can assign individual ids in pymol with the command rename, and then save the pdb
rfd3 = RFdiffusion3(
    pdb=target_pdb,
    contig="50-80,A1-100",
    select_hotspots={"A45": "NE,CZ", "A67": "OG"},
    num_designs=20
)

# Enzyme atomic-motif scaffolding (unindexed catalytic tip atoms + substrate)
rfd3 = RFdiffusion3(
    pdb=active_site_pdb,
    contig="80-150",
    unindex="A50-52",            # catalytic residues, sequence position found during diffusion
    redesign_motif_sidechains=True,
    num_designs=50
)

# Symmetric oligomer (C3) — symmetric noise auto-selects the symmetry sampler
rfd3 = RFdiffusion3(length="100-120", symmetry="C3", num_designs=10)

# Diffused small-molecule binder: placed ligand + buried + classifier-free guidance
# (paper Fig 3c inference settings: η=1.5, γ₀=0.6, 200 steps, CFG scale 2).
# The ligand must carry coordinates — foundry appends it to an input atom array, so
# supply it bound via Ligand(codes=, structures=) or pass a pdb with it as HETATM.
rfd3 = RFdiffusion3(
    length="80-120",
    ligand=Ligand(codes="SAM", structures=posed_sam),
    select_buried="B1",
    cfg=True, cfg_scale=2.0,
    step_scale=1.5, noise_scale=0.6, num_steps=200,
    num_designs=400,
)

# CUSTOM (non-CCD) ligand — e.g. a SMILES-derived dye. If its residue code collides
# with a real CCD entry (LIG, SAM, …), atomworks loads that component's reference
# conformer and the atom names won't match the structure, so a RASA selector resolves
# to zero atoms and fails with "could not broadcast ... (0,3)". Code it UNL (atomworks'
# DO_NOT_MATCH_CCD sentinel) so its atoms are read from the structure:
prepped = PDB(my_pose, PDB.rename("LIG", "UNL"))
rfd3_custom = RFdiffusion3(
    pdb=prepped, ligand=Ligand(codes="UNL", structures=prepped),
    contig="65-95,A84-182", select_buried="B1", cfg=True, cfg_scale=2.0,
)

# Protein-DNA binder: design against an input (e.g. AF3-predicted) DNA structure.
# Keep the DNA strands fixed via select_fixed_atoms; free their sequence to co-diffuse
# the DNA conformation with select_unfixed_sequence.
rfd3 = RFdiffusion3(
    pdb=dna_structure,
    contig="80-120",
    num_designs=100,
)
```

---

### HBDesigner

Designs highly-connected hydrogen-bonding networks that satisfy the requested constraints onto an input protein backbone. For each input structure it samples candidate networks, packs and scores them with PyRosetta, and keeps the top-ranked designs.

**Tags**: design-sequence, protein, complex, residues, interactions, energy, sasa, sidechain, all-atom

**References**: https://github.com/Kuhlman-Lab/HBDesigner — docs at https://rosettacommons.github.io/HBDesigner/

**Installation**: `HBDesigner.install(device="gpu")` (default; pass `device="cpu"` for CPU) clones the repo into the `HBDesigner` data folder, creates the `hbdesigner` env from the device-matching vendored spec (`environments/hbdesigner.<device>.yaml` + `hbdesigner.<device>.pip.txt`, from the upstream `env_gpu.yaml` / `env_cpu.yaml`: torch 2.8 (+cu128 or +cpu), the matching PyG extension wheels, and PyRosetta), then `pip install -e .`-es the HBDesigner package from the clone — editable, because `run_hbdesigner` resolves its `model_weights/` relative to the package location, so it must import from the repo (which ships the weights), not a copy in site-packages. The env name is `hbdesigner` for both devices. HBDesigner depends on PyRosetta, which is free for academic use but requires a paid license for commercial use — installing accepts that license.

**Parameters**:
- `structures`: Union[DataStream, StandardizedOutput] (required) - Input backbone(s). **HBDesigner runs once per input structure** (a runtime loop over the input ids), so an upstream backbone ensemble propagates fully into design.
- `n_res`: int = 2 - Hydrogen-bonding network size (2-6 residues).
- `n_samples`: int = 100 - Unique samples generated before packing/scoring.
- `top_k`: int = 5 - Designs retained per input after ranking, surfaced as `<parent>_<1..top_k>`. Use `top_k=1` for the single best design per input.
- `design_model`: str = "design_020" - Model checkpoint: `"design_020"` (moderate noise) or `"design_002"` (low noise).
- `guide_res`: Optional[str | (TableInfo, column)] = None - Residues to center the design around (PDB chain/resnum, e.g. `"A12,B13"`). String is broadcast to every input; a column reference is resolved per-input-id at runtime.
- `guide_seq`: Optional[str | (TableInfo, column)] = None - Amino-acid types to constrain the network (`"X"` leaves a position free). Same string-or-column-reference forms as `guide_res`.
- `anchor_res`: Optional[str | (TableInfo, column)] = None - Residues that must appear in every designed network. Same forms as `guide_res`.
- `seed`: Optional[int] = None - Random seed for reproducibility.

**Streams**:
- `structures` (.pdb) — the designed HBNet backbones.
- `sequences` (csv) — one-letter sequence per designed backbone (HBDesigner emits no FASTA; extracted from the PDB).

**Tables**:
- `summary` (one row per retained design; the metric columns mirror HBDesigner's per-run stats CSV): | id | structures.id | Scaffold | Output_PDB | Rank | HB_Score_full | HB_Score_hb | Avg_Burial | saturation | buried_heavy_unsats | buried_unsat_Hpol | network |
- `sequences`: | id | structures.id | sequence |
- `missing`: | id | removed_by | kind | cause |

```python
from biopipelines.hbdesigner import HBDesigner

# Unconditional HBNet design on each input backbone, keep the single best per input
hb = HBDesigner(structures=backbones, n_res=3, n_samples=200, top_k=1)

# Keep the top 8 designs as a fan-out ensemble, centered on a guide residue
hb = HBDesigner(
    structures=backbones,
    n_res=4,
    top_k=8,
    guide_res="A34,A38",
    anchor_res="A34",
)
```

---

### RFdiffusionAllAtom

Generates protein structures with explicit modeling of ligands and small molecules. Diffusion model that handles all-atom representation including non-protein entities.

**Tags**: generate-backbone, protein, small-molecule, complex, all-atom, motif-scaffolding, binder-design

**References**: https://www.science.org/doi/10.1126/science.adl2528.

**Installation**: Works in SE3nv environment as installed with RFdiffusion.

**Parameters**:
- `ligand`: Union[str, DataStream, StandardizedOutput] (required) - Compounds stream (`Ligand(codes="ATP")` or any compounds-producing tool) or a 3-letter code; the residue `code` is read from the stream at runtime and passed to `inference.ligand=`. An input structure named after a ligand of the stream (a prepared ligand keeps its ligand's id) is designed against that ligand's `code`. When the stream holds one ligand it is the ligand of every structure, so one ligand is reused across several proteins. A structure that matches none of several ligands has no ligand to be designed against: it is skipped and is a `failure` row of `missing` whose cause names the ligands, and the other structures go on. Without `pdb` the single unconditional run uses the first ligand.
- `pdb`: Optional[Union[DataStream, StandardizedOutput]] = None - Input PDB template(s). **Multiple input structures are iterated** — one design run per input PDB (`num_designs` each), so a pose ensemble propagates fully into design instead of only the first structure being used.
- `contigs`: str | (TableInfo, column) = "" - Contig specification. Accepts a table column reference resolved per-input-PDB at runtime (each pose can get its own contig).
- `inpaint`: str | (TableInfo, column) = "" - Inpainting specification (also accepts a per-PDB table column reference)
- `num_designs`: int = 1 - Number of designs per input PDB
- `active_site`: bool = False - Use active site model
- `steps`: int = 50 - Inference diffusion steps (Baker-lab default; trained at 200 but ~50 is equivalent quality at ~4x speed, ~20 also reported equivalent)
- `partial_steps`: int = 0 - Partial diffusion steps
- `reproducible`: bool = False - Deterministic sampling
- `design_startnum`: int = 1 - Starting design number
- `ppi_design`: bool = False - Enable protein-protein interface design
- `ppi_hotspot_residues`: List[str] = None - Hotspot residues for PPI
- `ppi_binder_length`: int = None - Length of PPI binder
- `autogenerate_contigs`: bool = False - Auto-infer fixed contig segments
- `model_only_neighbors`: bool = False - Only remodel residues near ligand
- `num_recycles`: int = 1 - Number of diffusion recycles
- `scaffold_guided`: bool = False - Enforce strict adherence to scaffold
- `align_motif`: bool = True - Pre-align functional motif
- `deterministic`: bool = False - Fixed RNG seeds
- `inpaint_str`: str = None - Secondary structure pattern for inpainting
- `inpaint_seq`: str = None - Sequence pattern for inpainting
- `inpaint_length`: int = None - Target length for inpainted regions
- `guiding_potentials`: str = None - Guiding-potential spec (`potentials.guiding_potentials`). See "Directing the design toward the ligand" below.
- `guide_scale`: float = None - Global multiplier on the guiding potential (`potentials.guide_scale`).
- `guide_decay`: str = None - How potential influence decays over the trajectory (`potentials.guide_decay`): "constant", "linear", "quadratic", or "cubic".

**Directing the design toward the ligand (pocket enclosure):**

A plain contig (e.g. `40-60,A84-182`) constrains only what is *fixed*; it does not tell the model the newly generated region should *contact* the ligand, so the new segment often drifts away from the bound molecule. To pull the diffusing backbone onto the ligand, add the `ligand_ncontacts` guiding potential (an attractive protein–ligand contact term).

Use the typed builder `RFdiffusionAllAtom.GuidingPotential.ligand_ncontacts(...)` rather than hand-writing the hydra string — you get named arguments, defaults, and validation:

```python
rfdaa = RFdiffusionAllAtom(
    pdb=poses,
    ligand=Ligand(codes="LIG"),
    contigs="40-60,A84-182",
    num_designs=2,
    guiding_potentials=RFdiffusionAllAtom.GuidingPotential.ligand_ncontacts(
        weight=3, r_0=8, d_0=4),
    guide_decay="quadratic",
)
```

`ligand_ncontacts(weight, r_0, d_0)` — pull the design onto the ligand. `weight` 1–10 (higher = pulls harder), `r_0` ~8 Å (contact switching distance), `d_0` ~4 Å (always-in-contact). Start moderate and inspect; raise `weight`/`guide_scale` if the region still drifts off the ligand.

Notes:
- A raw hydra string is still accepted for `guiding_potentials` (back-compat).
- Alternative directing levers: **RFdiffusion3** conditions natively on ligand burial via `select_buried` (RASA) and on contacts via `select_hotspots` / `select_hbond_donor/acceptor`; **BoltzGen** has a `protein-small_molecule` protocol with `binding_region`. See the RFdiffusion3 and BoltzGen sections.

**Streams**: `structures`

**Tables**:
- `structures`:

  | id | pdb | fixed | designed | source_fixed | plddt_mean | status |
  |----|-----|-------|----------|--------------|------------|--------|

- `missing`: | id | removed_by | kind | cause |

  One `failure` row per design an input's run did not make, its `cause` the error line that run printed (a crashed input is named and explained, and the step is marked FAILED for the designs it did not make), plus the upstream manifest forwarded. An input an upstream filter dropped never ran and is excused, not a failure.

**Example**:
```python
from biopipelines.rfdiffusion_allatom import RFdiffusionAllAtom
from biopipelines.ligand import Ligand

rfdaa = RFdiffusionAllAtom(
    pdb=template,
    ligand=Ligand(codes="LIG"),
    contigs='10-20,A6-140',
    num_designs=5
)
```

---
