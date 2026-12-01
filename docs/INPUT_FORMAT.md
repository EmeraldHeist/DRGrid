# Input format

DRGrid needs three files. Paths and column names are set in the configuration ([template](../config/config_template.yml)).

## 1. Counts: genes × libraries
A tab-separated file whose first column is the gene identifier and whose other columns are libraries (a **library** is one sequenced sample: one column here, and one row of the library table below), or an `.rds` file holding a numeric matrix with gene ids as row names and library ids as column names.

```
gene       lib_001  lib_002  lib_003  ...
gene0001       152      140      171
gene0002         0        3        1
```
- Use **integer counts**. If you only have normalised log-scale values, set `input.value_type: log`; the count audit and the count-scale lanes are then skipped.
- Library ids in the header must match the `library` column of the library table exactly. No duplicate gene ids.

## 2. Library table: one row per library
| Column | Required | Meaning |
|---|---|---|
| `library` | yes | library id, as in the count header |
| `group` | yes | the chemical or treatment this library belongs to; control libraries use one common label (default `CONTROL`, set `input.control_label`) |
| `dose` | yes | the dose (any unit; 0 for controls). Treated doses must be positive |
| `plate` | yes | the plate, batch or run the library was prepared on. Always included in the models as a fixed effect |
| `is_control` | yes | `TRUE` for control libraries |
| `block` | yes | **control block**: groups whose control libraries are the same libraries get the same block id (controls and the groups that share them). If every group has its own controls, give each its own block |
| `vehicle` | no | the solvent or carrier; lets DRGrid check that a solvent is not confounded with a group |
| `well` | no | well position (for example `A5`); lets DRGrid check whether controls and treated libraries sit in different rows |
| `raw_reads` | no | read pairs before counting; lets DRGrid check that assigned counts cannot exceed the reads |
| `reference_total` | no | the library's total from another counting method, to check the count scale |

```
library   group      dose   plate  is_control  block  vehicle  well
lib_001   chem_A     0.1    P1     FALSE       B1     DMSO     C4
lib_002   chem_A     0.3    P1     FALSE       B1     DMSO     D7
lib_031   CONTROL    0      P1     TRUE        B1     DMSO     A2
```

If your columns have other names, map them: `input: {columns: {library: sample_id, group: treatment, dose: conc_uM, ...}}`.

### Design the tests assume
- Each group has treated libraries over **several doses**, and matched **control libraries** in its block.
- Ideally one or more libraries per dose per **plate**, so that plate and dose are not confounded. The design audit draws the dose × plate map and flags empty cells.
- A plate (or batch) effect is always in the model, and dose is only ever shuffled **within a plate**.

## 3. Gene sets
A `.gmt` file (one set per line: name, description, then tab-separated gene ids) or an `.rds` file holding a named list of gene id vectors. Gene ids must use the same naming as the count matrix. Sets of 5 to 500 genes are scored by default (`gsva.minSize`, `gsva.maxSize`). Use sets appropriate to your organism and question (for example pathways or Gene Ontology terms). DRGrid does not ship gene sets, so you remain responsible for their licence (some pathway databases restrict redistribution).

```
set01	pathway description	gene0001	gene0007	gene0042 ...
```
