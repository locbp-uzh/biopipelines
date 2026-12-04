# Inputs & I/O

[← Back to Tool Reference](../tool_reference.md)

These tools bring data **into** a pipeline (structures, sequences, ligands, compound libraries, existing tables) and take results **out** (plots, PyMOL sessions, reloaded previous runs). The basic input entities are exported from `biopipelines.entities`:

```python
from biopipelines.entities import PDB, RCSB, Sequence, Ligand, CompoundLibrary
```

For MSA generation/conversion see [MSAs](msas.md); for molecule format conversion and descriptors see [Cheminformatics](cheminformatics.md).

---

### CompoundLibrary

Creates compound collections from dictionaries with optional combinatorial expansion.

**Tags**: fetch, small-molecule, covalent

**Environment**: `biopipelines`

**Parameters**:
- `library`: str | Dict | CompoundDataset - Dictionary with SMILES, path to CSV, path to `.cdxml` file (ChemDraw R-group enumeration), or a public dataset constant (see *Public datasets* below)
- `primary_key`: str = None - Root key for expansion. Auto-detected by scanning keys in insertion order for `<placeholder>` patterns.
- `covalent`: bool = False - Generate CCD/PKL files for covalent binding
- `validate_smiles`: bool = True - Validate SMILES during expansion
- `generate_images`: bool = False - Generate a PNG image per compound using RDKit (no extra dependencies)

**Streams**: `compounds`, `images` (if `generate_images=True`)

**Tables**:
- `compounds`: | id | format | smiles | ccd | {branching_keys} |
- `covalent_compounds` (only when `covalent=True`): | id | format | smiles | ccd |

**Examples**:

```python
from biopipelines.entities import CompoundLibrary

# Simple dictionary (no expansion): keys are compound IDs, values are SMILES
library = CompoundLibrary({
    "aspirin": "CC(=O)OC1=CC=CC=C1C(=O)O",
    "caffeine": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"
})

# With expansion using <key> placeholders — primary key auto-detected by order of appearance
library = CompoundLibrary({
    "scaffold": "<linker><fluorophore>",
    "linker": ["CCOCC", "CCOCCOCC"],
    "fluorophore": ["c1ccc(N)cc1"]
})
# Generates 2 compounds; branching columns 'linker' and 'fluorophore' track substituents

# From CDXML file (ChemDraw R-group enumeration)
# Fragment names defined in ChemDraw are used in branching columns
library = CompoundLibrary("my_library.cdxml")

# From CSV file (expansion supported if SMILES column contains <placeholders>)
library = CompoundLibrary("my_library.csv")

# With 2D molecule images
library = CompoundLibrary({...}, generate_images=True)
```

**Public datasets**:

Passing a dataset constant instead of a path builds the library from a published compound collection. The archive is downloaded once into `folders.cache/CompoundDatasets/` and verified against a checksum; every later run reads the cached CSV, so only the first pipeline on a machine touches the network. Resolution happens at configuration time, which needs network access on the host that builds the pipeline (a cluster login node, not necessarily a compute node).

The datasets carry no filtering parameters — narrow them downstream with [Panda](data_management.md#panda), e.g. `Panda.filter("tag_name == 'Cyanine'")` or `Panda.drop_duplicates("smiles")`.

| Constant | Rows | Unique SMILES | Notes |
|---|---|---|---|
| `CompoundLibrary.FluoDB` | 55,169 | 35,535 | Full aggregated database |
| `CompoundLibrary.FluoDBLite` | 49,851 | 30,939 | Complexes and mixtures removed |
| `CompoundLibrary.DYES` | 25,896 | 20,649 | No absorption/emission |
| `CompoundLibrary.Deep4Chem` | 20,014 | 6,809 | |
| `CompoundLibrary.ChemFluor` | 4,052 | 2,595 | |
| `CompoundLibrary.DyeAggregation` | 4,043 | 3,712 | No emission |
| `CompoundLibrary.DSSCDB` | 2,551 | 2,269 | Dye-sensitized solar cells |
| `CompoundLibrary.ChemDataExtractor` | 2,219 | 2,206 | No emission or PLQY |
| `CompoundLibrary.PhotochemCAD` | 427 | 268 | No emission |

All nine come from the FluoDB release (CC BY 4.0, doi:10.6084/m9.figshare.26317933; [Nat Commun 16, 2025](https://doi.org/10.1038/s41467-025-58881-5)). The eight source databases are the collections FluoDB aggregates, exposed individually.

Rows are one fluorophore–solvent pair, so a molecule recurs across solvents — hence unique SMILES being well below the row count. Photophysical columns are sparse: only 26,070 of FluoDB's 55,169 rows carry an emission wavelength, so filtering on `emission_nm` silently drops rows with no measurement.

**Dataset tables**: `compounds`: | id | format | smiles | ccd | absorption_nm | emission_nm | plqy | extinction | solvent | reference_doi | source | tag_name |

`tag_name` (FluoDB and FluoDB-Lite only) is a scaffold class — BODIPY, Porphyrin, Acridines, PAHs, Triphenylamine, Carbazole, Coumarin, Cyanine, Naphthalimide, SquaricAcid, Benz, and ring-size codes — and is the most useful axis for cutting the set to a workable size.

```python
from biopipelines.entities import CompoundLibrary
from biopipelines.panda import Panda

dyes = CompoundLibrary(CompoundLibrary.FluoDB)

cyanines = Panda(
    tables=dyes.tables.compounds,
    operations=[Panda.filter("tag_name == 'Cyanine'"),
                Panda.drop_duplicates("smiles")],
)
```

**CDXML R-Group Enumeration**:

Draw the following in a single ChemDraw `.cdxml` file:

- **Core scaffold**: the main molecule with **R1**, **R2**, etc. at substitution points (using ChemDraw's R-group substitution table)
- **R-group fragments**: defined in the R-group table, one per substitution point

To assign display names to substituents (shown in branching columns instead of SMILES), add chemical property labels to the fragment structures in ChemDraw (Structure > Chemical Properties, or use text labels linked to fragments via the ChemDraw property tool).

The output CSV includes branching columns (R1, R2, ...) showing the substituent name or SMILES at each position.

Requires RDKit (`conda install -c conda-forge rdkit`).

---

### Foldcomp

Extracts domains from a Foldcomp-compressed copy of the AlphaFold Database. It takes a table of AFDB entries with the first and last residue of each domain, decompresses every entry from a local database in one `foldcomp decompress --id-list` pass, cuts the ranges out of the decompressed models and writes one PDB per domain together with its mean pLDDT. Foldcomp has no residue-range option, so the cut is done by this tool.

**Tags**: data, protein, residues

**Environment**: `foldcomp` (bioconda binary; `Foldcomp.install()` builds it from `environments/foldcomp.yaml`). The tool runs on CPU; request memory for the database you use (see below).

**The AFDB clusters and their domains.** The AFDB clusters of Barrio-Hernandez et al. (cluster.foldseek.com) identify each member by its bare UniProt accession (`A0A009F5K6`) and cluster whole chains, so the membership files (`1-AFDBClusters-...`, `5-allmembers-...`) carry no residue ranges. The domain boundaries of that release are in `4-domain-clustering.zip`, file `Structures_from_groups.csv` with the columns `structure_ID` (accession + `_<n>`), `structure_start`, `structure_end`, `group_ID`, `uniprot`, `pfam_all` and `pfam_overlap_rel`. The release does not state the convention of the positions; they are read here as 1-based, inclusive positions on the UniProt sequence (the smallest `structure_start` in the file is 1, the largest `structure_end` 2665). Load that file with [Table](#table) and pass `uniprot`, `structure_start` and `structure_end`. A bare accession is expanded to `AF-<accession>-F1-model_v<model_version>`, the name stored in the database; a full AFDB name (`AF-P69905-F1-model_v4`) is used as given, which is how a fragment `F2` of a long protein is requested.

**Database.** `database` is the path prefix of a Foldcomp database: the stem shared by `<prefix>`, `<prefix>.index`, `<prefix>.dbtype` and `<prefix>.lookup`. The tool never downloads one while it runs. Published databases (https://opendata.mmseqs.org/foldcomp/): `afdb_swissprot_v4` (3 GB), `afdb_rep_dark_v4` (2.3 GB), `afdb_rep_v4` (10 GB, the AFDB cluster representatives) and `afdb_uniprot_v4` (1.1 TB, the full AFDB, so the one to use for arbitrary cluster members); an entry absent from the chosen database is a failure row in `missing`. `Foldcomp.install(swissprot_dir="/path")` downloads the four files of `afdb_swissprot_v4` once (resumable, skipped when complete) and prints the prefix to pass as `database`; fetch a larger database yourself. Foldcomp reads the whole `.lookup` file into memory before it looks names up (9 GB on disk for `afdb_uniprot_v4`), so give the step memory accordingly with `Resources`. All distinct entries are requested in a single Foldcomp call, so the cost does not grow with the number of ranges per entry.

**Numbering.** Each domain is renumbered from 1 and keeps its chain letter; atom serials restart at 1. The `offset` column records the shift, so original residue number = residue number in the file + `offset`. Every tool downstream then sees a standalone chain starting at residue 1 (selections, fixed positions, contigs), and the UniProt numbering stays recoverable. A range running past the model is clipped to it and flagged in `clipped`; the id keeps the requested range.

**pLDDT.** `plddt_mean` is the mean over the domain's residues of the B-factor column of the decompressed model. Foldcomp stores one 8-bit value per residue between the minimum and maximum of the chain, so a value differs from the original AFDB file by at most 0.2 pLDDT points.

**Parameters**:
- `entries`: TableReference (required) — column of AFDB entries, a table column (`tool.tables.name.column`) or a `(TableInfo | path, column)` tuple.
- `start`: TableReference (required) — column with the first residue of each domain, from the same table as `entries`.
- `end`: TableReference (required) — column with the last residue of each domain (inclusive), from the same table.
- `database`: str (required) — path prefix of a local Foldcomp database. The path is echoed inside double quotes in the generated script, so one holding `"`, a backtick, `$` or a backslash is refused at configuration.
- `model_version`: int = 4 — the `N` of `model_vN` in the database's entry names, used to expand bare accessions; 4 for every published AFDB database.
- `threads`: int = 1 — CPU threads Foldcomp uses (`-t`); match the CPUs requested with `Resources(cpus=...)`.

**Streams**: `structures`

The ids are `<entry>_<start>-<end>` as written in the table (for example `A0A009F5K6_12-150`) and are lazy, because the table is read when the step runs.

**Tables**:
- `domains`: `id | entry | database_name | start | end | length | offset | entry_length | plddt_mean | found | clipped`. One row per distinct domain id of the table. `start` and `end` are the requested range, `length` the residues written, `entry_length` the residues of the database model, `found` whether the domain was written and `clipped` whether the range was cut to the model. An id that failed carries NaN for what it could not obtain.
- `missing`: `id | removed_by | kind | cause`. `kind="failure"` for an entry that is not in the database, a range outside the model (the cause names the model's residues and length), and an entry or position that cannot be parsed.

The decompressed entries are not kept; `_execution/` holds the id list sent to Foldcomp and its log.

**Example**:
```python
from biopipelines import Foldcomp, Panda, Resources, Table

domains = Table("Structures_from_groups.csv", table_name="domains")

Resources(cpus=4, memory="64GB", time="4:00:00")
cut = Foldcomp(entries=domains.tables.domains.uniprot,
               start=domains.tables.domains.structure_start,
               end=domains.tables.domains.structure_end,
               database="/data/foldcomp/afdb_rep_v4",
               threads=4)

# keep confidently predicted domains
good = Panda(tables=cut.tables.domains,
             operations=[Panda.filter("plddt_mean > 80")],
             pool=cut)
```

**Reference**: Kim et al. Foldcomp: a library and format for compressing and indexing large protein structure sets. *Bioinformatics*, doi:10.1093/bioinformatics/btad153; Barrio-Hernandez et al. Clustering predicted structures at the scale of the known protein universe. *Nature*, doi:10.1038/s41586-023-06510-w. https://github.com/steineggerlab/foldcomp

---

### Ligand

Fetches small molecules from RCSB (CCD) or PubChem (name, CID, CAS) or generates from SMILES.

**Tags**: fetch, small-molecule

**Environment**: `biopipelines`

**Parameters**:
- `lookup`: str | List[str] | Dict[str, str] = None - Lookup values (CCD, CID, CAS, name), or path to a `.txt` file (one SMILES per line) or `.cdxml` file (ChemDraw molecules). File types are auto-detected by extension.
- `ids`: str | List[str] = None - Custom IDs (defaults to lookup / file-derived names / "smilesN")
- `codes`: str | List[str] = None - Residue code(s), 1-5 alphanumeric (extended CCD). **What else you pass selects the mode** — see *Which mode `codes` selects* below. With chemistry (`lookup`/`smiles`) it is the residue label the compounds stream carries downstream; with `structures=` it names the HETATM to carve out; on its own it names an existing HETATM residue and nothing else. Defaults to the lookup value (when that is itself a valid CCD code) or `"LIG"`.
- `code`: str | List[str] = None - A synonym for `codes=` that will soon be deprecated. It binds `codes` and the pipeline runs as written, but each use prints one `[contract:deprecated_alias]` notice. Passing `code=` and `codes=` together raises.
- `source`: str = None - Force "rcsb" or "pubchem" (auto-detects if None)
- `local_folder`: str = None - Check first before ligands/
- `smiles`: str | List[str] | Dict[str, str] = None - Direct SMILES input (bypasses lookup)
- `structures`: DataStream | StandardizedOutput = None - Extract the ligand's bound coordinates from these structures (keeps the crystal pose). With `codes=` and no `lookup`/`smiles` it **fans out over the input structures**: N structures × 1 code gives N ligands keyed by the input ids, N × M codes gives N·M ligands keyed `<structure_id>_<code>`, and both maps carry a `structures.id` provenance column. `ids=` is not accepted in this mode (ids are derived) and a code missing from a given structure routes that pair to the `failed` table while the rest proceed. Combined with `lookup`/`smiles` it instead overlays bound coordinates onto that one chemistry entry, so it requires a single input structure. See [The Ligand Contract](../developer_manual.md#the-ligand-contract-compounds--chemistry-structures--coordinates).
- `template_smiles`: str = None - One SMILES describing the chemistry of every ligand carved by the `structures=` + `codes=` path, written into the emitted compounds stream's `smiles` column. **Only valid in that mode.** Without it a carved ligand carries a residue code and coordinates but no chemistry, so every downstream consumer (`write_ligand_sdf`, RTMScore, OpenMM's `ligand=`, Gnina/Vina score mode) has to perceive bond orders from the coordinates — which loses aromaticity, formal charges and bond orders on any structure without CONECT records. The string is not parsed by RDKit at configuration time, so a wrong tautomer or an unparseable SMILES lands in the column silently; check it against the molecule you carved.
- `generate_images`: bool = False - Generate PNG images per ligand using RDKit
- `compounds`: DataStream | StandardizedOutput = None - Existing compounds stream to enrich. Mutually exclusive with the ligand-construction inputs.
- `vendor_lookup`: bool = False - Resolve each compound to a PubChem CID and append live chemical-vendor evidence from PUG-View. Works both while constructing ligands and with `compounds=` enrichment; enrichment preserves the input rows, IDs, and extra columns.

**Auto-detection** (when source=None):
- 1-5 uppercase alphanumeric → RCSB (CCD)
- Purely numeric → PubChem (CID)
- XX-XX-X format → PubChem (CAS)
- Otherwise → PubChem (name)

**Streams**: `structures`, `compounds`, `images` (if `generate_images=True`)

The `structures` stream is **SDF** for fetched/generated ligands (download, PubChem, SMILES) and the input structure's own format (pdb/cif) for the `structures=` HETATM-extract path; it is absent in code-only mode. `Ligand` does not write PDB/CIF coordinates itself — for those, convert afterwards with `OpenBabel(compounds=lig, convert_3d="pdb"|"cif")`. The residue code (1-5 chars, extended-CCD capable) lives on the `compounds` stream and is independent of the coordinate file's format.

**Tables**:
- `compounds`: | id | format | code | lookup | source | ccd | cid | cas | smiles | name | formula | file_path | vendor_status | vendor_count | vendors | vendor_urls | vendor_checked_at | vendor_error |
- `failed`: | lookup | error_message | source | attempted_path |

The vendor columns are populated only when a vendor check runs; otherwise they are blank.

**Examples**:

```python
from biopipelines.entities import Ligand

# RCSB by CCD code
atp = Ligand("ATP")

# PubChem by name
aspirin = Ligand("aspirin", codes="ASP")

# Direct SMILES
ethanol = Ligand(smiles="CCO", ids="ethanol", codes="ETH")

# From a .txt file (one SMILES per line): IDs become myligands1, myligands2, ...
ligands = Ligand("myligands.txt")

# From a .cdxml file: each molecule becomes a ligand; ChemDraw names used as IDs
ligands = Ligand("my_ligands.cdxml")

# Add current PubChem chemical-vendor evidence to an existing compounds stream.
# vendors/vendor_urls are JSON arrays; individual lookup failures remain as rows
# with vendor_status="error" and the reason in vendor_error.
available = Ligand(compounds=screened, vendor_lookup=True)
```

**Which mode `codes` selects.** There is one `codes` parameter, and the rest of the call decides what it means. `codes` was once two confusable parameters — `codes=` for the residue label on a ligand whose chemistry you had supplied, `code=` for code-only construction with no chemistry at all — one letter apart, mutually exclusive, and mistyping one for the other silently produced a chemistry-free stub.

| Call | Mode | Chemistry | `structures` stream |
|---|---|---|---|
| `Ligand(codes="UNL")` | code-only: names an existing HETATM residue | none | absent |
| `Ligand(smiles=…, ids=…, codes="BGD")` | labelled chemistry (the dominant usage) | from `smiles=` | SDF |
| `Ligand(lookup=…, codes="BGD")` | labelled chemistry | fetched | SDF |
| `Ligand(codes="STI", structures=complex)` | carve that residue out of the given structures | none, unless `template_smiles=` | the input's own format |
| `Ligand("aspirin")` | `lookup` is the first positional, so this fetches chemistry — **not** code-only | fetched | SDF |

Because a forgotten `smiles=` now yields a chemistry-free stub instead of an error, the code-only path announces itself on stderr rather than letting the omission surface in whatever downstream tool needed the molecule:

```
[contract:code_only_ligand] Ligand(codes='UNL') carries no chemistry, only a residue code
    Pass lookup or smiles to retrieve chemical information.
```

That notice is deliberately suppressed for the bare-string `ligand="LIG"` shorthand, where filtering by residue code is the entire intent. Like every [contract check](../developer_manual.md#contract-enforcement) it is severity-gated: `BIOPIPELINES_ENFORCE_CODE_ONLY_LIGAND=off` silences it, `=raise` makes it fatal.

A code-only Ligand has no SMILES, so it cannot be converted to 3-D — hand it to tools that only need the ligand's residue code (LigandMPNN, PoseBusters, PLIP, …). To turn a SMILES-carrying Ligand into a 3-D file, run [OpenBabel](cheminformatics.md#openbabel).

**Two calls that used to raise and now work.** `Ligand(codes=…, structures=…)` was rejected as "not compatible"; it is now the carve path. `Ligand(code=…, smiles=…)` was rejected as "mutually exclusive"; it is now the labelled-chemistry case. Examples printed against the old API therefore behave differently rather than failing — check yours against the table above.

`Compound` is another name for `Ligand`, named for the `compounds` stream it emits — see [Structure and Compound](../user_manual.md#structure-and-compound).

---

### Load / LoadMultiple {#load}

Reload previously produced pipeline outputs back into a run.

**Load** — loads a single tool's output folder.

**Tags**: data

**Parameters**:
- `path`: str - Path to the tool's output folder (the one holding `.expected_outputs.json`)
- `filter`: str = None - Pandas query filter
- `validate_files`: bool = True - Resolve streams against their map_table and check file existence
- `drop`: str | List[str] = None - Stream name(s) to leave out, for a stream whose files were deliberately not brought along with the folder

```python
from biopipelines.load import Load

prev = Load(
    path="/path/to/job/003_Boltz2",
    filter="confidence_score > 0.8"
)
```

With `validate_files=True` (the default), each file-based stream is resolved through its `map_table`, which lists one row per id the producer actually wrote. The stream's ids are narrowed to those rows and its `<id>` file template is replaced with the concrete paths, so a run that declared 300 designs but produced 290 loads as 290 — downstream tools never inherit the 10 phantom ids. Only files the map_table lists are statted, and two conditions are reported separately: *absent* (a listed file is not on disk) and *unresolved* (a stream carries an `<id>` template with no map_table behind it to resolve it against).

A stream with no files (value-based, such as ProteinMPNN's `sequences` and `designs`) is narrowed the same way, and drops the ids `tables/missing.csv` excuses. Its map_table is the only record of what it holds, so a batch cut from a finished step by copying the folder and narrowing the tables (the manifest left whole) loads as the batch: a tool that declares its outputs from the stream's ids (`AlphaFold`, `Boltz2`, `ESMFold`, `DNAEncoder`, and `Pool`, which sums them over its runs) declares only what the batch holds, and its completion check no longer waits for the rest of the producer's designs. The new ids are the declared ids that the map_table lists, in declared order, as an explicit list; a map_table row the declaration does not name never adds an id. A map_table that lists none of the declared ids is keyed in another id space and is ignored (the declared ids stay, with a warning), and one with zero rows means the step produced nothing. `recovery_summary()` names these streams like any other. A pending step is not narrowed.

With `validate_files=False` nothing is resolved: ids propagate exactly as declared, including compact patterns. Downstream tools must then consume `tables/missing.csv` to excuse ids that were never produced.

A folder copied to another machine without one of its streams still declares it, and the Load step's completion check looks for every declared file whatever `validate_files` says, so the step ends FAILED with its other streams intact. Name the stream in `drop` to leave it out: `Load("/path/to/job/004_AlphaFold", drop="msas")`. A dropped stream is not declared by the Load step, so it is neither checked nor offered downstream, and a name the folder does not declare as a stream is refused with the list of those it does.

A step that has not run yet can be loaded too. Its `.expected_outputs.json` exists from configuration time, but it has no `_COMPLETED`/`_FAILED` marker; such a folder (at its original path) is `pending`, and its declared ids pass downstream unreconciled, to be resolved against the map_table when the consumers execute. The pipeline must wait for the producer, for example with `Dependencies()`:

```python
with Pipeline("Project", "Refine", "Continue a run that is still going"):
    Dependencies("12345678")                        # the job producing 003_Boltz2
    Resources(gpu="A100", time="4:00:00")
    prev = Load("/path/to/job/003_Boltz2")          # pending: declared ids
    seqs = LigandMPNN(structures=prev)
```

`filter=` is refused on a pending step, since its table does not exist yet; filter its tables downstream with `Panda.filter` instead. A folder moved away from its job folder has left its marker behind and is always treated as finished output.

**LoadMultiple** — loads multiple outputs from a ToolOutputs folder. Returns a dict mapping identifiers to `Load` objects.

**Parameters**:
- `path`: str - Path to job folder or ToolOutputs folder
- `tool`: str = None - Filter by tool name
- `suffix`: str = None - Filter by filename suffix
- `in_suffix`: str | List[str] = None - Keep only outputs whose suffix contains this (any of these) substring(s)
- `not_in_suffix`: str | List[str] = None - Drop outputs whose suffix contains this (any of these) substring(s)
- `ascending`: bool = True - Sort order

```python
from biopipelines.load import LoadMultiple

# All Boltz2 outputs
all_boltz = LoadMultiple("/path/to/job/", tool="Boltz2")
# Access: all_boltz["003_Boltz2"], all_boltz["007_Boltz2"], etc.

# Filter by suffix
cycle10 = LoadMultiple("/path/to/job/", suffix="Cycle10")
```

---

### PDB

Fetches protein structures with priority: `local_folder` → `pdbs/` → RCSB download. Accepts and emits mmCIF as readily as PDB, which is why it is also exported as `Structure` — see [Structure and Compound](../user_manual.md#structure-and-compound). Both spellings are first-class; outputs are named `PDB` either way.

**Tags**: fetch, protein, small-molecule, residues, covalent

**Environment**: `biopipelines`

**Parameters**:
- `pdbs`: str | List[str] - PDB IDs or folder path
- `ids`: str | List[str] = None - Custom IDs (defaults to pdbs)
- `convert`: str = None - Target format to convert to ("pdb", "cif", or None). When None, no conversion is performed: structures are kept in whatever format they are found locally or downloaded from RCSB. The structures stream will have format "pdb|cif". In a converted mmCIF, `label_seq_id` is a sequential index over the residues in the file and `auth_seq_id` carries the author numbering, per the mmCIF specification; a consumer that resolves residue numbers must read `auth_seq_id`, which is the numbering every selection and table column in this framework speaks. Filtering a chain or removing waters or residues drops the CONECT, LINK, SSBOND, SITE and ANISOU records that named the deleted atoms.
- `local_folder`: str = None - Check first before pdbs/
- `biological_assembly`: bool = False - Download biological assembly
- `remove_waters`: bool = True - Remove water molecules
- `chain`: str | List[str] = "auto" - Which chain(s) to extract the sequence from.
  - `"auto"` (default): emit one row `<id>,<sequence>` per input — the longest chain of the structure (or the longest entity returned by RCSB FASTA when the input is a PDB code). The structure file on disk keeps every chain.
  - `"all"`: emit one row `<id>_<chain_letter>,<sequence>` per chain present in the structure (sequences pulled from the RCSB FASTA endpoint when the input is a PDB code, otherwise from the structure file). No aggregate longest row — each id identifies a single chain unambiguously.
  - `["A", "C", ...]`: explicit list of chain letters. Emits one row `<id>_<chain_letter>,<sequence>` per listed chain (cardinality known at config time). Useful when the structure has many chains but only a few are biologically relevant.
  - `"A"` / `"B"` / ... : single chain. The structure file on disk is filtered to that chain only and a single row `<id>,<sequence_for_that_chain>` is emitted.
- `split_chains`: bool = False - When True (and `chain` is `"all"` or a list), additionally split the structure file into one `.pdb` (or `.cif`) per chain letter at `<output>/<custom_id>_<letter>.<ext>`, with the structures stream IDs becoming `<custom_id>_<letter>`. Mutually exclusive with the single-chain forms (`"auto"` / explicit chain letter).
- `fetch_compounds`: bool = True - Fetch SMILES for ligands from RCSB. Set to False when compounds are not needed to avoid per-ligand API calls.

**Operations** (optional positional args):
- `PDB.rename(old, new)` - Rename residues (e.g., for RFdiffusion3 compatibility)
- `PDB.remove(selection, remove_hetatm=True)` - Remove residues by selection. `selection` is a PyMOL-style string (`"1-83"`, `"1-83+90-95"`, `"A1-83"`), a table column reference (`tool.tables.structures.col`), or an equivalent `(TableInfo, "col")` tuple. A column reference is resolved per-structure by ID match (single-row table broadcasts to all; unmatched structures are left unchanged) — so each structure can be truncated by its own value from an upstream table. By default (`remove_hetatm=True`) a HETATM (ligand/ion) numbered inside the selected range is removed along with the protein residues. A bound ligand survives truncation when it sits *outside* the removed range — that's the usual "dock against the full protein, then drop a segment" case. **If a ligand shares a residue number with the removed span (e.g. a dye is residue 1 on chain B while you drop protein residues 1-83), chain-qualify the selection — `PDB.remove("A1-83")` — so only the protein chain is touched and the ligand is left intact.** Alternatively set `remove_hetatm=False` to drop only protein ATOM records and keep all HETATM.
- `PDB.break_bond(atom1, atom2)` - Sever a bond between two atoms (PyMOL `unbond` style), removing any CONECT/LINK records joining them; coordinates untouched. Atoms use `<residue>.<atom>` syntax (`"A145.SG"`, `"LIG.C12"`). Use it to detach a covalently-tethered ligand after it has served its purpose — e.g. break the BG–Cys145 thioether on PLACER's covalent conformers so downstream design (RFdiffusion) sees the dye as a separate non-covalent HETATM.
- `PDB.rotate_bond(atom1, atom2, angle)` - Rotate the fragment on `atom2`'s side of the `atom1`–`atom2` bond by `angle` degrees about the bond axis; `atom1`'s side stays fixed. The moving fragment is found by graph connectivity *within `atom2`'s residue* (atoms reachable from `atom2` without crossing the bond), so the protein backbone is never disturbed and only the chosen rotatable bond's downstream atoms move. If the bond lies in a ring (`atom1` reachable from `atom2` another way) the op refuses and leaves coordinates untouched. Atoms use `<residue>.<atom>` syntax. Use it to re-orient a flexible ligand moiety while keeping a covalent anchor fixed — e.g. swing a dye's fluorophore toward a target region by rotating ~180° about a linker bond.

**Streams**: `structures`, `sequences`, `compounds`

**Tables**:
- `structures`: | id | pdb_id | file | format | file_size | source |
- `sequences`: | id | sequence |
- `compounds`: | id | code | format | smiles | ccd |
- `failed`: | pdb_id | error_message | source | attempted_path |
- `missing` (only when an input axis carries an upstream manifest): | id | removed_by | kind | cause |

**Stream cardinality vs `chain` / `split_chains`**:

| Setting | `structures` rows / input | `sequences` rows / input |
|---|---|---|
| `chain="auto"` (default) | 1 | 1 (longest) |
| `chain="A"` (or any letter) | 1 (filtered to that chain) | 1 (that chain) |
| `chain="all"`, `split_chains=False` | 1 (full structure, all chains) | one per chain in the structure (lazy ids) |
| `chain="all"`, `split_chains=True` | one per chain in the structure (lazy ids) | one per chain in the structure (lazy ids) |
| `chain=["A","C"]`, `split_chains=False` | 1 (full structure, all chains) | 2 (`<id>_A`, `<id>_C`, literal ids) |
| `chain=["A","C"]`, `split_chains=True` | 2 (`<id>_A`, `<id>_C`, literal ids) | 2 (`<id>_A`, `<id>_C`, literal ids) |

**Examples**:

```python
from biopipelines.entities import PDB

# Simple fetch
protein = PDB("4ufc")

# Multiple with custom IDs
proteins = PDB(["4ufc", "1aki"], ids=["POI1", "POI2"])

# From folder
proteins = PDB("/path/to/structures")

# With ligand renaming (e.g. UNL for RFdiffusion3/atomworks custom-ligand compatibility)
pdb = PDB("structure.pdb", PDB.rename("LIG", "UNL"))

# Biological assembly
pdb = PDB("4ufc", biological_assembly=True, remove_waters=False)

# Per-chain sequences, single structure file (e.g. for ProteinMPNN over a complex)
hba = PDB("1A3N", chain="all")           # 4 sequence rows: 1A3N_A, 1A3N_B, 1A3N_C, 1A3N_D

# Per-chain sequences AND per-chain structure files
ake_chains = PDB("4AKE", chain="all", split_chains=True)
                                          # structures: 4AKE_A.pdb, 4AKE_B.pdb
                                          # sequences:  4AKE_A, 4AKE_B

# Subset of chains by explicit list (e.g. drop a non-biological copy)
hba_ab = PDB("1A3N", chain=["A", "B"])    # sequences: 1A3N_A, 1A3N_B (literal ids)
```

---

### Plot

Creates plots from CSV data.

**Tags**: visualize

**Environment**: None (uses matplotlib at execution time)

**Operations**:
- `Scatter(data, x, y, color)` - Scatter plot
- `Histogram(data, x)` - Distribution histogram
- `Bar(data, x, y)` - Bar chart
- `Column(data, y, labels, style)` - Prism-style column plot
- `Line(data, x, y, labels, color)` - Line plot for evolution/trends
- `HeatMap(data, columns)` - Correlation heatmap

**Column styles**: "column", "simple_bar", "scatter", "box", "floating_bar"

**Streams**: `plots` (one image per operation)

**Tables**:
- `metadata` (one row per emitted plot): | filename | type | title | x_column | y_column | data_sources |

**Example**:

```python
from biopipelines.plot import Plot

Plot(
    Plot.Scatter(
        data=results.tables.analysis,
        x="pLDDT",
        y="affinity",
        color="source"
    )
)

Plot(
    Plot.Column(
        data=[cycle0.tables.conf, cycle1.tables.conf],
        y="plddt",
        labels=["Cycle 0", "Cycle 1"],
        style="box"
    )
)

Plot(
    Plot.Line(
        data=[best1.tables.result, best2.tables.result, best3.tables.result],
        x="iteration",
        y="affinity_probability_binary",
        labels=["best1", "best2", "best3"],
        title="Affinity Evolution"
    )
)
```

---

### PyMOL

Creates PyMOL sessions using a declarative operation-based API.

> **⚠ Ray-traced rendering is VERY SLOW.** With the default settings (`ray_trace_mode, 1`) every PNG is ray-traced at ~5–10 s each. `RenderEach` renders one image *per structure*, so on a few hundred–thousand structures it takes **hours** and can silently blow a short batch walltime. Only render a small, curated set (e.g. the top-N winners after scoring), never a full design pool. To inspect many structures cheaply, save a session (`Save`) and open it interactively instead.

**Tags**: visualize, protein, small-molecule, residues

**Resources**: Requires a GPU node.

**Environment**: `ProteinEnv`

**Default Settings** (applied automatically):
```
show cartoon
set seq_view, 1
set cartoon_gap_cutoff, 0
set sphere_scale, 0.2
set ray_trace_mode, 1
set ray_shadows, 0
set spec_reflect, 0
set ray_trace_frames, 1
set ray_trace_color, gray20
```

To override defaults, use `PyMOL.Set()` before other operations.

**Operations**:
- `Names(prefix, basename, suffix)` - Set ID → name mapping
- `Load(structures)` - Load structures
- `Color(structures, selection, color)` - Color selection
- `ColorAF(structures, upper=100)` - Color by pLDDT (AlphaFold scheme)
- `ColorAlign(reference, targets, ...)` - Color by sequence alignment against reference
- `Align(method, target)` - Align objects (methods: "align", "super", "cealign")
- `Show(structures, representation, selection)` - Show representation
- `Hide(structures, representation, selection)` - Hide representation
- `Set(setting, value, selection)` - Set PyMOL setting
- `Center(selection="all")` - Center view on selection without changing orientation
- `Zoom(selection="all", buffer=5.0)` - Zoom to fit selection with buffer (Angstroms)
- `Orient(selection="all")` - Orient view to show selection from best angle
- `Save(filename=None)` - Save session to `_extras/<filename>` (absolute paths honored); defaults to `_extras/<session>.pse`
- `Render(structures, orient_selection, width, height, filename, dpi)` - Render single PNG
- `RenderEach(structures, ...)` - Render each structure individually as PNG. **SLOW** (~5–10 s ray-traced per structure); pass only a small curated set, not a full design pool — see the warning above.

**Streams**: `renders` (PNG per rendered structure, when using Render/RenderEach)

**Tables**:
- `missing` (only when an input axis carries an upstream manifest): | id | removed_by | kind | cause |

**RenderEach Parameters**:
- `structures`: Structures to render
- `orient_selection`: Selection to orient towards (default: "resn LIG")
- `color_protein`: "plddt" for confidence coloring, or color name (default: "plddt")
- `color_ligand`: "byatom" for element colors, or color name (default: "byatom")
- `ligand_selection`: Selection for ligand (default: "resn LIG")
- `plddt_upper`: Upper bound for pLDDT (default: 1 for Boltz2, use 100 for AlphaFold)
- `width`, `height`: Image dimensions (default: 1920x1080)
- `dpi`: Image DPI (default: 300)
- `background`: Background color (default: "white")

**ColorAlign Parameters**:
- `reference`: Reference structure for sequence alignment
- `targets`: Target structure(s) to color based on alignment
- `identical`: Color for identical residues (default: "white")
- `similar`: Color for similar amino acid groups (default: "wheat")
- `different`: Color for non-similar mismatches (default: "wheat")
- `notcovered`: Color for gaps/unaligned regions (default: "gray50")
- `show_mutations`: Show sticks for mutated residues (default: True)

**Amino Acid Groups** (for similar coloring):
- Aliphatic: A, V, L, I, M
- Aromatic: F, W, Y
- Polar: S, T, N, Q
- Positive: K, R, H
- Negative: D, E
- Special: C, G, P

**Examples**:

```python
from biopipelines.pymol import PyMOL

# Basic session with alignment
PyMOL(session="my_session",
    PyMOL.Load(boltz),
    PyMOL.ColorAF(boltz),
    PyMOL.Align("align")
)

# Override default settings
PyMOL(session="custom",
    PyMOL.Set("ray_shadows", 1),
    PyMOL.Set("cartoon_gap_cutoff", 10),
    PyMOL.Load(structures),
    PyMOL.ColorAF(structures)
)

# Render each structure individually
PyMOL(session="renders",
    PyMOL.RenderEach(
        structures=boltz,
        orient_selection="resn LIG",
        color_protein="plddt",
        plddt_upper=1,  # Boltz2 uses 0-1 confidence
        width=1920,
        height=1080
    )
)

# AlphaFold structures (pLDDT 0-100)
PyMOL(session="af_renders",
    PyMOL.RenderEach(
        structures=alphafold,
        color_protein="plddt",
        plddt_upper=100
    )
)

# Color by sequence alignment against reference
PyMOL(session="alignment_view",
    PyMOL.ColorAlign(
        reference=xrc_structure,
        targets=designed_sequences,
        identical="white",
        similar="palegreen",
        different="salmon",
        notcovered="gray50",
        show_mutations=True
    )
)
```

---

### RCSB

Searches the RCSB PDB Search API v2 and downloads matching structures.

**Tags**: fetch, protein, small-molecule

**Environment**: `biopipelines`

**Parameters**:
- `*queries`: One or more query objects (combined with logical_operator)
- `max_results`: int = 10 - Maximum PDB entries to return. With a compounds-stream query (see *Searching from a compounds stream*) this is the cap **per compound**.
- `total_max_results`: int = None - Cap on the unioned hit count for a compounds-stream query, applied after deduplication and keeping the highest-scoring entries. `None` keeps every unique hit.
- `return_type`: str = "entry" - Result granularity ("entry", "assembly", "polymer_entity", "polymer_instance")
- `sort`: str = "score" - Sort field ("score", "resolution", "release_date", or RCSB attribute)
- `convert`: str = None - Target format to convert to ("pdb", "cif", or None). When None, no conversion is performed: each structure is kept in whatever format is downloaded from RCSB (PDB if available, CIF as fallback). The structures stream will have format "pdb|cif".
- `ids`: str | List[str] = None - Custom IDs (defaults to PDB IDs)
- `remove_waters`: bool = True - Remove water molecules
- `chain`: str = "auto" - Which chain to extract the sequence from. Same semantics as `PDB.chain` (`"auto"` longest only, `"all"` per-chain rows, or an explicit letter).
- `fetch_compounds`: bool = True - Fetch SMILES for ligands from RCSB. Set to False when compounds are not needed to avoid per-ligand API calls.
- `logical_operator`: str = "and" - How to combine queries ("and" or "or")

**Query Types**:
- `RCSB.Text(value)` - Full-text search (supports +, |, -, quoted phrases)
- `RCSB.Sequence(sequence, identity_cutoff, evalue_cutoff, sequence_type)` - BLAST-like similarity
- `RCSB.SeqMotif(pattern, pattern_type, sequence_type)` - Motif search (prosite/simple/regex)
- `RCSB.Structure(entry_id, assembly_id)` - 3D structure similarity
- `RCSB.StrucMotif(residues, pdb_id, assembly_id)` - Structure motif search
- `RCSB.Chemical(value, match_type, descriptor_type)` - Chemical similarity (by SMILES/InChI, or a compounds stream — see below)
- `StructureAttribute.*` - Typed attribute search (see below)

**StructureAttribute** — typed descriptors organised by RCSB category. Each attribute exposes comparison methods that return a query object:

| Method | Description |
|--------|-------------|
| `.equals(value)` | Exact match. Accepts an enum member or plain value. |
| `.is_any(*values)` | Value is one of the options (OR). |
| `.contains(text)` | Contains words (case-insensitive). |
| `.contains_phrase(text)` | Contains exact phrase. |
| `.between(low, high)` | Numeric or date range (inclusive by default). |
| `.greater_than(value, or_equal=False)` | Greater than (or equal). |
| `.less_than(value, or_equal=False)` | Less than (or equal). |
| `.exists()` | Attribute is not null. |
| `.not_equals(value)` | Negated exact match. |
| `.not_any(*values)` | Negated "in" operator. |

**StructureAttribute categories and attributes**:

`StructureAttribute.IDsAndKeywords`
- `EntryId`, `StructureKeywords`, `AdditionalKeywords`

`StructureAttribute.StructureDetails`
- `StructureTitle`, `DepositDate`, `ReleaseDate`, `RevisionDate`

`StructureAttribute.EntryFeatures`
- `MolecularWeight`, `NumberOfProteinEntities`, `NumberOfRnaEntities`, `NumberOfDnaEntities`
- `TotalPolymerResidues`, `EntryPolymerComposition`, `EntryPolymerTypes`

`StructureAttribute.PolymerMolecularFeatures`
- `PolymerEntityDescription`, `PolymerEntityType`, `PolymerEntitySequenceLength`, `MonomerComponentId`
- `ScientificName`, `TaxonomyId`, `GeneName`, `EnzymeClassification`

`StructureAttribute.NonpolymerFeatures`
- `ComponentIdentifier`, `FormulaWeight`, `LigandQscore`

`StructureAttribute.AssemblyFeatures`
- `SymmetryType`, `SymmetrySymbol`, `OligomericState`

`StructureAttribute.Methods`
- `ExperimentalMethod`, `Resolution`

`StructureAttribute.BindingAffinity`
- `Value`, `Type` — measured affinities curated from Binding MOAD, BindingDB and PDBBind.

  Units follow the measurement type: nM for the concentration and binding constants (IC50, EC50, Kd, Ka, Ki), kJ/mol for the thermodynamic ones.

  An entry carries a *list* of affinity records, and `Value` and `Type` are matched independently against that list. Combining them selects entries having some record of that type and some record in that range — not necessarily the same record. Filter the exact pairing downstream when it matters.

  Only these two fields are usable. `unit`, `symbol`, `provenance_code` and `reference_sequence_identity` are not search-enabled, and `comp_id` — though search-enabled and populated — matches nothing outside a nested group, so none are exposed.

```python
from biopipelines.entities import RCSB
from biopipelines.rcsb import StructureAttribute, BindingAffinityType

# Kinase structures with a sub-100 nM dissociation constant on record
results = RCSB(
    StructureAttribute.BindingAffinity.Type.equals(BindingAffinityType.KD),
    StructureAttribute.BindingAffinity.Value.less_than(100),
    StructureAttribute.PolymerMolecularFeatures.PolymerEntityDescription.contains("kinase"),
    max_results=50,
)
```

**Value enums** (for use with `.equals()` / `.is_any()`):
- `PolymerEntityType` — `PROTEIN`, `DNA`, `RNA`, `NA_HYBRID`, `OTHER`
- `BindingAffinityType` — `IC50`, `EC50`, `KD`, `KA`, `KI`, `DELTA_G`, `DELTA_H`, `MINUS_T_DELTA_S`
- `SymmetryType` — `ASYMMETRIC`, `HOMO_2_MER`, `HOMO_3_MER`, `HOMO_4_MER`, `HOMO_5_MER`, `HOMO_6_MER`, `HOMO_7_MER`, `PSEUDO_SYMMETRIC`, `HETEROMERIC`
- `ExperimentalMethod` — `X_RAY_DIFFRACTION`, `ELECTRON_MICROSCOPY`, `SOLUTION_NMR`, `SOLID_STATE_NMR`, `NEUTRON_DIFFRACTION`, `ELECTRON_CRYSTALLOGRAPHY`, `FIBER_DIFFRACTION`, `EPR`, `FLUORESCENCE_TRANSFER`, `INFRARED_SPECTROSCOPY`

**Streams**: `structures`, `sequences`, `compounds`

**Tables**:
- `structures`: | id | pdb_id | file | format | file_size | source |
- `sequences`: | id | sequence |
- `compounds`: | id | code | format | smiles | ccd |
- `failed`: | pdb_id | error_message | source | attempted_path |
- `search_results` — two shapes, depending on whether the query came from a compounds stream:
  - literal descriptor (entry metadata): | id | pdb_id | result_id | score | title | resolution | method | molecular_weight_kda | organism | entity_description | protein_entity_count | residue_count | citation_title | citation_journal | citation_year | citation_authors | release_date | deposit_date |
  - compounds-stream query (provenance instead): | id | pdb_id | result_id | score | compounds.id | query_smiles |
- `missing`: | pdb_id | error_message | source | attempted_path |

**Searching from a compounds stream**:

`RCSB.Chemical` accepts a compounds stream (or any tool output carrying one) in place of a literal descriptor. The tool then runs **one search per compound** and unions the hits, deduplicating on PDB ID — the way to ask "which structures bind anything resembling these molecules?" without writing one `RCSB(...)` call per molecule.

This changes when the search happens. With a literal descriptor the search runs at configuration time and the output IDs are known immediately. A stream's SMILES do not exist until the upstream step has run, so the search moves to **execution time** and the output IDs become lazy — resolved when the job runs, like any other runtime fan-out. Two consequences:

- `ids=` cannot be combined with a compounds-stream query (the hit count is unknown at configuration time) and raises.
- `search_results` carries provenance instead of entry metadata: | id | pdb_id | result_id | score | compounds.id | query_smiles |. It has one row per entry/compound match, so an entry found by several compounds appears several times with canonical, single-valued `compounds.id` provenance. The structure download remains deduplicated by `id`. Entry metadata (title, resolution, organism, …) is not fetched, since that lookup needs IDs the search has not yet produced.

Only one query per `RCSB(...)` call may draw from a stream; a second raises. Other queries combine with it as usual, so attribute filters apply to every per-compound search.

`max_results` is the per-compound cap, so N compounds can yield up to N × `max_results` unique entries — use `total_max_results` to bound the union.

```python
from biopipelines.entities import RCSB, CompoundLibrary
from biopipelines.rcsb import StructureAttribute
from biopipelines.panda import Panda

dyes = CompoundLibrary(CompoundLibrary.FluoDB)
cyanines = Panda(
    tables=dyes.tables.compounds,
    operations=[Panda.filter("tag_name == 'Cyanine'"),
                Panda.drop_duplicates("smiles"),
                Panda.head(20)],
)

# One substructure search per dye, restricted to well-resolved structures
binders = RCSB(
    RCSB.Chemical(cyanines, match_type="sub-struct-graph-relaxed"),
    StructureAttribute.Methods.Resolution.less_than(2.5),
    max_results=10,
    total_max_results=100,
)
```

A whole-molecule fingerprint search on a large dye rarely returns anything — matching a substructure (a fluorophore core or a warhead) is what produces hits.

**Examples**:

```python
from biopipelines.entities import RCSB
from biopipelines.rcsb import StructureAttribute, PolymerEntityType, SymmetryType, ExperimentalMethod

# Typed attribute search (recommended)
results = RCSB(
    StructureAttribute.NonpolymerFeatures.ComponentIdentifier.is_any("FMN"),
    StructureAttribute.PolymerMolecularFeatures.PolymerEntityType.equals(PolymerEntityType.PROTEIN),
    StructureAttribute.AssemblyFeatures.SymmetryType.equals(SymmetryType.ASYMMETRIC),
    StructureAttribute.PolymerMolecularFeatures.PolymerEntitySequenceLength.between(80, 300),
    max_results=100,
)

# Text search
results = RCSB(
    RCSB.Text("insulin receptor"),
    max_results=10
)

# Resolution + organism filter
results = RCSB(
    StructureAttribute.PolymerMolecularFeatures.ScientificName.equals("Homo sapiens"),
    StructureAttribute.Methods.Resolution.less_than(2.0),
    max_results=20
)

# Sequence similarity search
results = RCSB(
    RCSB.Sequence("MKTVRQERLKSIVRILERSKEPVSGAQ", identity_cutoff=0.9),
    max_results=50
)

# Structure similarity
results = RCSB(
    RCSB.Structure("4HHB", assembly_id=1),
    max_results=10
)

# Sequence motif (PROSITE format)
results = RCSB(
    RCSB.SeqMotif("C-x(2,4)-C-x(3)-[LIVMFYWC]-x(8)-H-x(3,5)-H", pattern_type="prosite"),
    max_results=100
)

# Chemical similarity (by SMILES)
results = RCSB(
    RCSB.Chemical("c1ccc(cc1)C(=O)O", match_type="fingerprint-similarity"),
    max_results=10
)

# Mixed: text + typed attributes
results = RCSB(
    RCSB.Text("kinase"),
    StructureAttribute.Methods.Resolution.less_than(2.5),
    StructureAttribute.PolymerMolecularFeatures.ScientificName.equals("Homo sapiens"),
    max_results=50,
    sort="resolution"
)

# Use downstream
af = AlphaFold(proteins=results)
```

---

### Scripting

Runs a user-authored script as a typed, two-phase pipeline step — an escape hatch for one-off glue logic that doesn't justify a full tool wrapper. The script declares its own outputs, so downstream tools consume its streams and tables like any other tool's output. The script implements two functions: `configuration(inputs)` runs at config time and is pure shape-prediction (no disk reads — the input files don't exist yet), returning the output streams/tables with ids derived from the input ids; `execution(inputs, outputs)` runs at execution time in the configured env, against real files.

**Keep imports inside the two functions, never at module top level** — the script's top-level code runs in both phases. `configuration()` runs in the pipeline's own Python (the `biopipelines` env, at config time): import `Stream`/`Table` from `biopipelines.scripting_api` there. `execution()` runs later in the env named by `env`: import whatever that env provides (`numpy`, `torch`, a tool package) there. A top-level `import torch` would crash config-time pipeline-build (torch isn't in the `biopipelines` env). `execution()` **may** import biopipelines itself (e.g. `get_mapped_ids`, `DataStream`) when its env carries biopipelines' deps — the default `biopipelines` env does, and a custom env does after `pip install -e ".[scripting]"` (see *Using the biopipelines API* below).

**Environment**: user-specified via `env` (defaults to `biopipelines`). The tool does not create the env — it must already exist.

**Parameters**:
- `script`: str (required) — A `.py` file defining `configuration(inputs)` and `execution(inputs, outputs)`. A bare filename (`"my_step.py"`) is looked up in the configured scripts folder — `folders.infrastructure.scripts`, default `<biopipelines>/my_scripts` — so a script kept there needs no path. An existing path given as-is (absolute, or relative to the working directory) is used directly and always wins; a missing script raises, naming every place searched. On a cluster the file must be reachable on the runtime host (synced, not just local) — keeping it in the scripts folder, which lives under the repo, gets it synced with everything else.

**The step keeps the script it ran.** At configuration time the resolved file is copied to `<step>/_configuration/<name>.py` and the runner executes that copy, with the original folder added to `sys.path` so a helper importing a sibling module still works. The run therefore records the code that produced its outputs — which `my_scripts/` being gitignored would otherwise lose — and editing the helper after submission cannot change a step that has not started yet.
- `inputs`: Dict[str, ...] (required) — Maps a name to a `StandardizedOutput`, a `DataStream`, a whole table (`tool.tables.x` / a `TableInfo`, giving `.row(id)`/`.rows()`/`.columns`), or a table-column reference (`tool.tables.x.col` or `(TableInfo, "col")`, giving `.value(id)`). A `StandardizedOutput` resolves by preferring an exact match on the input key (`inputs={"structures": tool}` → `tool.streams.structures`), falling back to its single non-empty stream when the key doesn't match a stream name (`inputs={"seqs": seq_tool}` → the lone `sequences` stream). It errors only on a genuine ambiguity — no name match and several non-empty streams — in which case pass an explicit stream (`tool.streams.structures`).
- `env`: str = None — Conda env the execution phase runs in.
- `max_dropped`: float = None — a fraction in (0, 1]. After `execution` ends, the step fails when the number of distinct ids recorded through `outputs.drop` exceeds `max_dropped` times the number of distinct ids that entered (across all inputs, as resolved at runtime, so ids an upstream step already filtered do not count). The message gives both counts. Outputs and the `missing` table are written first, so the dropped ids can be inspected. `None` (default) sets no cap. It is the guard against a lookup that fails silently for most ids and passes as a filter.

**Streams**: whatever `configuration()` declares — `Stream(format, ids)` for each (file-based when format is `pdb`/`cif`/`sdf`/...; value-based when format is `csv` and rows carry no `file` column).

**Tables**: whatever `configuration()` declares via `Table(columns=[...])`, plus one the tool always adds:
- `missing`: | id | removed_by | kind | cause | — the ids recorded through `outputs.drop(id, cause=..., kind=...)`, merged with any upstream manifest. `removed_by` is the step id (`007_Scripting`), as for every other tool. `kind` is `filter` (a deliberate drop, excused by the completion check) or `unmatched` (a lookup found no partner for the id; not excused, so the step is flagged like a failure).

**Script API** (`from biopipelines.scripting_api import Stream, Table`). `execution()` returns nothing; every output is filled through its `outputs[name]` handle, where `name` is a key the `configuration` dict declared:

| In the script | At config time (`configuration`) | At execution time (`execution`) |
|---|---|---|
| `inputs["x"].ids` | declared input ids (lazy/pattern preserved) | full runtime ids |
| `inputs["x"].name` / `.format` / `.map_table` / `.metadata` | stream metadata (all `None`/empty for table inputs) | same, resolved |
| `inputs["x"].iterate()` | — | `(id, file_path)` for file streams; `(id, value_dict)` for value streams |
| `inputs["x"].value(id)` | — | per-id lookup for a table-column input |
| `inputs["x"].row(id)` / `.rows()` / `.columns` / `.value(id, col)` | — | whole-table input (passed as `tool.tables.x` / a `TableInfo`) |
| `outputs["s"].file(id, name)` | — | file stream: allocate a path under the stream folder + record the `{id, file}` row |
| `outputs["t"].row(mapping)` | — | append one row (must include `id`) to a value stream or a table |
| `outputs["t"].add(id=, file=, value=, **cols)` | — | append a row with any of file/value/extra columns |
| `outputs["t"].dataframe(df)` | — | hand over a whole DataFrame as the output's rows |
| `outputs["t"] = "path.csv"` | — | adopt an existing CSV as the output (copied into place) |
| `outputs.drop(id, cause="", kind="filter")` | — | record an id the step does not carry forward. `kind="filter"` (default): intentionally filtered out, its absent outputs are excused, not failed. `kind="unmatched"`: a lookup found no partner for it, NOT excused, so the completion check flags the step like a failure. Any other `kind` raises |

`file()` is file-stream-only; `row`/`add`/`dataframe` fill value-based streams and standalone tables alike (both are id-keyed CSVs).

**Example**:
```python
from biopipelines.scripting import Scripting

x = Scripting(
    script="my_step.py",   # found in the scripts folder (default my_scripts/)
    inputs={"structures": folded, "designed": rfd.tables.structures.designed},
    env="myenv",
)
# x.streams.structures, x.tables.<name> — usable downstream
```

```python
# path/to/script.py — note: no imports at top level

def configuration(inputs):
    from biopipelines.scripting_api import Stream, Table   # config-time env (biopipelines)
    ids = inputs["structures"].ids               # output ids derived from input ids
    return {"structures": Stream("pdb", ids),
            "scores": Table(columns=["id", "rmsd"])}

def execution(inputs, outputs):
    import numpy as np                            # execution-time env (`env=`); import its packages HERE
    for sid, path in inputs["structures"].iterate():
        positions = inputs["designed"].value(sid)  # per-id from the table reference
        if positions is None:
            outputs.drop(sid, cause="no designed positions")   # excuse this id downstream
            continue
        out = outputs["structures"].file(sid, f"{sid}.pdb")     # path + {id, file} row
        ...                                                     # write `out`
        outputs["scores"].row({"id": sid, "rmsd": ...})         # a table row
```

**`filter` versus `unmatched`.** A drop that the script chose on the data (a threshold, a duplicate) is `kind="filter"`. An id for which a lookup against another input found no partner is a different event: the script did not decide to drop it, the join failed. Record that as `outputs.drop(sid, cause="no parent row", kind="unmatched")`, so the completion check flags the step instead of excusing the loss, and set `max_dropped` to stop a lookup that fails for most ids from passing as a filter.

**Environment requirements.** The runner (`pipe_scripting.py`) resolves the input streams through the framework before handing them to `execution`, so it imports `pandas` and `biopipelines` itself. Any `env` you name must therefore carry biopipelines' runtime deps — even a script that only touches the `inputs`/`outputs` proxies. The default `biopipelines` env has them. For a custom `env`, install them once into it (this is also what lets `execution` call framework helpers like `get_mapped_ids` / `DataStream` directly):

```bash
conda activate myenv
cd <biopipelines-repo>
pip install -e ".[scripting]"
```

The `[scripting]` extra pulls biopipelines' full runtime, so both the runner and (optionally) `import biopipelines` in your script work in that env. This install is required for **any** custom `env` — even a proxy-only script — because the runner itself imports the framework; it is not optional based on what the script imports.

---

### Sequence

Creates sequences from strings with auto-detection (protein/DNA/RNA).

**Tags**: data, protein, nucleic-acid

**Environment**: `biopipelines`

**Parameters**:
- `seq`: str | List[str] - Sequence string(s)
- `type`: str = "auto" - Sequence type ("auto", "protein", "dna", "rna")
- `ids`: str | List[str] = None - Custom IDs (defaults to "seq_N")

**Streams**: `sequences`, `fasta` (one multi-record FASTA of every sequence)

**Tables**:
- `sequences`: | id | sequence | type | length |

  Extra columns from a CSV/Excel source are carried through after `length`.

**Examples**:

```python
from biopipelines.entities import Sequence

# Single sequence
seq = Sequence("MKTVRQERLKSIVRILERSKEPVSGAQ", ids="my_protein")

# Multiple sequences
seqs = Sequence(["MKTVRQ...", "AETGFT..."], ids=["p1", "p2"])

# DNA sequence
dna = Sequence("ACGTACGT", type="dna", ids="my_gene")
```

---

### Table

Direct table construction from an existing CSV or Excel file. Loads the file at config time, exposes it to downstream tools through the standard `tables.<name>` interface, and (for `.xlsx`/`.xls` inputs) writes a sibling CSV so the run stays CSV-native.

**Tags**: data

**Environment**: `biopipelines` (no extra installation).

**Parameters**:
- `path`: str (required) — Path to a `.csv`, `.xlsx`, or `.xls` file.
- `table_name`: str = `"data"` — Logical table name; downstream tools reference it as `<step>.tables.<table_name>`.
- `name`: str — A deprecated synonym for `table_name=`. It still names the table (and, now, the job as well) but prints one `[contract:deprecated_alias]` line. Pass both and `table_name` names the table while `name` is only the job name.
- `description`: str = `""` — Free-form description captured in provenance.

**Tables**:
- `<table_name>`: the loaded table, columns preserved verbatim.

**Why `name` survives here.** `name` is framework-reserved as the job name, and `Table` was capturing it, so every `Table` step's job name silently vanished. The fix was a parameter of its own — but unlike [`Fuse`](sequence_design.md#fuse), which took the clean break, `Table` keeps `name` as a synonym: its value is the handle a downstream step reaches the table by (`tool.tables.<name>`), so silently redirecting it would break a consumer further down the pipeline rather than just renaming a file. The value is shell-safety-checked wherever it was bound from, so the synonym is not a way past the validator.

**Example**:
```python
from biopipelines.table import Table

# CSV input → directly available as tbl.tables.metrics
tbl = Table("metrics.csv", table_name="metrics", description="Per-design metrics")

# Use a column as a per-structure reference for a downstream tool
ProteinMPNN(structures=proteins, redesigned=tbl.tables.metrics.designed_positions)
```

---

### UniProt

Fetches sequences and annotations from the UniProt REST API. Takes one or more UniProt accessions and produces a `sequences` stream (from the canonical FASTA endpoint) plus an annotations table with organism, length, GO terms, Pfam domains, EC number, and review status — ready for downstream filtering or design.

**Tags**: fetch, protein

**Environment**: `biopipelines`

**Parameters**:
- `accessions`: str | List[str] (required) — One or more UniProt accessions (e.g. `"P69905"`).

**Streams**: `sequences`

**Tables**:
- `sequences`: | id | sequence | type | length |
- `annotations`: | id | name | organism | taxonomy_id | length | go_terms | pfam | ec_number | reviewed |

**Example**:
```python
from biopipelines.uniprot import UniProt

# Fetch human hemoglobin alpha and feed straight into a predictor
hba = UniProt("P69905")
af = AlphaFold(proteins=hba)

# Multiple accessions
kinases = UniProt(["P00533", "P04626", "P06239"])
```
