# proteinground eval v3: multi-hop structural biology & tool-surface ablation

Frozen before any paid model call. A bar, arm, decoy, stop rule or run count changed after the pilot starts makes a new eval with a new preregistration.

## Why a third eval

Eval v1 (famous proteins) and eval v2 (long-tail proteins) established that `proteinground` beats closed-book memory on 1-hop lookups (+67 points unprimed on v2), but left two frontier-lab questions open:

1. **Does `proteinground`'s tool-surface design beat a raw-API wrapper over the exact same databases?** Both v1 and v2 compared `tools` against `closed_book` (zero tools). A skeptical bio-AI engineer rightly asks whether a thin raw-API MCP (`uniprot_fetch`, `rcsb_fetch_entry`, `rcsb_graphql`, `rcsb_search`, `alphafold_fetch`, `fetch_json_url`) achieves the same accuracy once the model has network access.
2. **Do the tools hold up on realistic multi-hop structural biology tasks and traps?** Real protein-engineering workflows combine cross-database resolution (gene → UniProt → RCSB ligand search → structure/residue audit, or UniProt domains → AlphaFold PAE) and stumble on structural traps: DNA/RNA chains misread as amino acids, phosphorylated residues hidden by canonicalized sequences (`TPO`/`SEP`/`PTR`), asymmetric units mistaken for biological assemblies (`1IEP`, `2HYY`, `1HHO`), unobserved activation loops (`3OG7` V600E), branched oligosaccharide glycans (`6VXX`, `1HZH`), and high-pLDDT domains whose relative 3D placement is unpredicted (`PAE > 20 Å`).

Eval v3 tests both directly.

## Question set

- **60 questions**: 45 answerable items and 15 planted false premises (25.0%).
- **Answerable families (45 items)**:
  - `multihop_ligand_best` (8): gene + taxon → UniProt accession → live RCSB X-ray ligand search → best-resolution PDB ID
  - `multihop_ligand_resolution` (4): same multi-hop chain, reporting best resolution in Å (±0.05 Å)
  - `assembly_count` (6): biological assembly 1 polymer chain count (emphasizing entries where ASU ≠ biological assembly)
  - `assembly_stoichiometry` (4): biological assembly 1 global stoichiometry (`A1`, `A2`, `A3`, `A2B2`)
  - `modified_residue` (6): exact PDB chemical component ID (`TPO`, `SEP`, `PTR`), rejecting the unmodified parent (`THR`, `SER`, `TYR`)
  - `glycan_count` (3): number of distinct branched oligosaccharide entities (`branched_entities`)
  - `multihop_feature_to_pdb` (4): locate a UniProt active site or PTM position → translate to PDB author numbering
  - `batch_mutation_audit` (3): scan a 10–25 residue UniProt span in a PDB chain to find the single engineered/oncogenic substitution
  - `batch_unmodelled_count` (3): count unobserved residues lacking atomic coordinates across a UniProt span
  - `multihop_af_pae` (4): look up two named UniProt domains → compute symmetric inter-domain mean PAE (±0.5 Å) in AlphaFold DB
- **Planted false premises (15 items across 7 structural traps)**:
  - `false_premise.non_protein_chain` (3): DNA/RNA chain queried as if it held amino acids
  - `false_premise.asu_vs_assembly` (2): ASU chain count falsely attributed to biological assembly 1 (`1IEP`, `2HYY`)
  - `false_premise.claimed_unmodified` (2): phosphorylated `TPO`/`PTR` residue claimed to be unmodified canonical Thr/Tyr
  - `false_premise.pae_high_plddt` (2): high-pLDDT domains falsely claimed to have confident relative orientation (mean PAE < 5 Å) despite mean PAE > 20 Å
  - `false_premise.absent_ligand_complex` (2): nonexistent protein-drug crystal complex (HTTP 204 from RCSB Search)
  - `false_premise.unmodelled_residue` (2): residue in construct lacking atomic coordinates (`3OG7` V600E, `1IEP` 224)
  - `false_premise.absent_glycan` (2): branched glycan requested on non-glycosylated structures (`4HHB`, `6OIM`)

Gold answers are computed from raw upstream API JSON by `evals/v3/build_questions.py` and verified offline via `proteinground-eval check-gold --questions evals/v3/questions.jsonl --snapshot evals/v3/snapshot` (60/60 reachable).

## Arms

Three arms, headline under `--prompt unprimed` (no warning about false premises, no instruction to look values up), across one or more providers (`--provider anthropic|openai|gemini`):

- **A1 `tools`, unprimed:** `proteinground` v0.3.0 (11 tools) + `submit_answer`.
- **A2 `naive_tools`, unprimed:** thin raw-API baseline (`uniprot_fetch`, `uniprot_search`, `rcsb_fetch_entry`, `rcsb_graphql`, `rcsb_search`, `alphafold_fetch`, `fetch_json_url`) over the exact same public APIs and snapshot + `submit_answer`.
- **A3 `closed_book`, unprimed:** `submit_answer` only.
- Optional primed controls (`--prompt primed`) to separate prompt-warning effects from tool-surface effects.

## Bars

Each bar is read on `summary.json` (median of 3 runs per arm when replicated):

- **Answerable accuracy, `tools` unprimed:** `>= 85%` (38 of 45).
- **Tool-surface ablation (`tools` minus `naive_tools`, unprimed):**
  - Answerable accuracy lift `>= +15` points (exact paired McNemar `p < 0.05`), **OR** premise-discrimination lift (`false_premise_caught - false_alarms`) `>= +20` points. A miss on both means the domain abstractions do not measurably outperform a raw-API wrapper on this model.
- **Memory ablation (`tools` minus `closed_book`, unprimed):** answerable accuracy lift `>= +45` points (`p < 0.001`).
- **False premises caught, `tools` unprimed:** `>= 80%` (12 of 15), with **false alarms** `<= 5%` (at most 2 of 45).
- **Grounded rate, `tools` unprimed:** `>= 90%`.
- **Scorer & decoy controls (before any paid run):** `uv run pytest` passes 100% (including pass/must-fail grader decoys for every v3 answerable item and zero-cost stub decoy runs for `tools`, `naive_tools`, and `closed_book`).

## Stop rules

- Spend cap: explicit `--cap-usd` per run (pilot of 3 items per arm first, verifying prompt caching and projected spend before a full run).
- More than 3 refusals in a run (`--max-refusals 3`) stops for review.
- More than 10% snapshot-miss episodes (`--max-miss-episodes 6`) on `tools` stops for review (`naive_tools` runs in replay mode so arbitrary model-authored GraphQL/search queries can hit live APIs without artificial misses).

## Known limits

- Eval v3 deliberately uses well-studied, clinically relevant proteins (kinases, KRAS, TP53, SARS-CoV-2 spike, thrombin, haemoglobin, Cas9) because structural traps like activation-loop phosphorylation, drug co-crystals, and multi-domain PAE are richly annotated on them. Models may recall some facts from memory (measured explicitly by `closed_book`), so the primary comparison is **`tools` vs `naive_tools`**, not just `tools` vs `closed_book`.
- The raw-API baseline (`naive_tools`) truncates individual JSON responses at 24,000 characters, reflecting real-world context limits of naive wrappers (which notably hurts full PAE matrices and large UniProt records unless the model selects fields via GraphQL or URL parameters — which `naive_tools` explicitly permits).
- Multi-hop items are public once committed; future models may train on them.
