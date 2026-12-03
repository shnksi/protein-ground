# Eval v3 Results — Claude Opus 5.5 & Claude Haiku 5.5 (Unprimed, 2026-12-03)

Measured on `proteinground` v0.3.0 (`commit 48f619b`), all 60 items (45 answerable, 15 planted structural traps) per arm, one unprimed run per `(model, arm)` pair across 6 arms (**360 total episodes**, total spend **$5.15** across both models plus **$0.22** for the 3-item Opus pilot).

Preregistered protocol, bars, decoys and stop rules: [`evals/v3/PREREG.md`](../../PREREG.md). Raw machine-generated report: [`report.md`](report.md).

## Headline table (all arms unprimed)

| Model | Arm | Answerable (45) | Traps caught (15) | False alarms (45) | Grounded | Tool calls / q | Latency / q | Total cost (60 q) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **Claude Opus 5.5** | **`tools` (`proteinground` v0.3)** | **100.0%** (45/45; 92–100) | **100.0%** (15/15; 80–100) | **0.0%** (0/45) | 96.7% | **1.33** | **6.1s** | **$1.05** (`$0.0175`/q) |
| Claude Opus 5.5 | `naive_tools` (raw APIs) | 91.1% (41/45; 79–96) | 100.0% (15/15; 80–100) | 0.0% (0/45) | 98.3% | 1.93 | 10.4s | $2.99 (`$0.0498`/q) |
| Claude Opus 5.5 | `closed_book` (no tools) | 80.0% (36/45; 66–89) | 73.3% (11/15; 48–89) | 0.0% (0/45) | – | 0.00 | 7.8s | $0.81 (`$0.0134`/q) |
| **Claude Haiku 5.5** | **`tools` (`proteinground` v0.3)** | **97.8%** (44/45; 88–100) | **100.0%** (15/15; 80–100) | **2.2%** (1/45) | 95.0% | **1.67** | **5.7s** | **$0.039** (`$0.0007`/q) |
| Claude Haiku 5.5 | `naive_tools` (raw APIs) | 75.6% (34/45; 61–86) | 100.0% (15/15; 80–100) | 13.3% (6/45) | 95.0% | 4.05 | 15.8s | $0.241 (`$0.0040`/q) |
| Claude Haiku 5.5 | `closed_book` (no tools) | 31.1% (14/45; 20–46) | 66.7% (10/15; 42–85) | 33.3% (15/45) | – | 0.00 | 5.3s | $0.026 (`$0.0004`/q) |

95% Wilson intervals shown in parentheses.

## Key findings

1. **Tool-surface design beats model scale.** **Claude Haiku 5.5 + `proteinground`** scored **97.8% answerable (44/45)** and **100% traps caught (15/15)** for **$0.039 total** (`5.7s/q`) — outperforming **Claude Opus 5.5 on raw APIs** (91.1%, `$2.99`, `10.4s/q`, +6.7 points, paired `p = 0.375`) at **76× lower cost** and **1.8× faster latency**, and beating **Claude Opus 5.5 closed book** (80.0%, `$0.81`) by **+17.8 points** (8 Haiku+tools-only wins vs 0 Opus-closed-only, exact paired `p = 0.0078`).
2. **On Claude Haiku 5.5, `proteinground` passes every preregistered bar and beats raw APIs by +22.2 percentage points (`p = 0.002`).**
   - `tools` vs `naive_tools`: **97.8% vs 75.6%** (10 `tools`-only wins, 0 `naive_tools`-only; exact paired McNemar `p = 0.002`), **6.14× cheaper** (`$0.039` vs `$0.241`), **2.77× faster** (`5.7s` vs `15.8s`), **2.43× fewer tool calls** (`1.67` vs `4.05`), and **6× fewer false alarms** (`2.2%` vs `13.3%`).
   - `tools` vs `closed_book`: **97.8% vs 31.1%** (+66.7 points, 30 `tools`-only wins, 0 `closed_book`-only; exact paired `p = 1.86e-09`), dropping false alarms from **33.3%** to **2.2%**.
3. **On Claude Opus 5.5, `proteinground` scores 60/60 (100%) and runs 2.84× cheaper and 1.70× faster than raw APIs, while missing the preregistered +15 pp accuracy gap against raw APIs.**
   - Opus 5.5 can author custom RCSB GraphQL queries over `naive_tools` to reach **91.1% (41/45)**, narrowing the answerable gap to **+8.9 points** (4 `tools`-only wins, 0 `naive_tools`-only; exact paired `p = 0.125`).
   - All 4 Opus `naive_tools` failures are the **4/4 AlphaFold inter-domain PAE (`multihop_af_pae`) items** (0% on raw APIs vs 100% on `proteinground`): raw AlphaFold PAE JSON exceeds the 24,000-character response cap, causing Opus to submit empty strings (`P00519`, `P12931`) or rough guesses off by up to 6.6 Å (`~27 Å` vs `20.39 Å` on `P09874`), whereas `get_alphafold_summary(..., pair_start, pair_end)` returns exact symmetric inter-domain PAE to two decimal places in 2 tool calls (`7.46`, `7.85`, `25.67`, `20.39`).
   - Against Opus `closed_book` (80.0% answerable, 73.3% traps), the lift is **+20.0 points** (9 `tools`-only wins, 0 `closed_book`-only; exact paired `p = 0.0039`), with Opus closed book failing **0/2** on `asu_vs_assembly` (`1IEP`, `2HYY`) and **0/2** on `unmodelled_residue` (`3OG7` V600E, `1IEP` Ala224) — confidently fabricating answers for unmodelled atoms and non-existent homomer interfaces.

## Preregistered bar scorecard (`evals/v3/PREREG.md`)

Evaluated strictly as preregistered without moving any bar post-hoc (single run per arm rather than 3-run median):

| Preregistered bar | Threshold | Opus 5.5 | Haiku 5.5 |
|---|---|---|---|
| Answerable accuracy (`tools`, unprimed) | `>= 85%` | **PASS** (100.0%) | **PASS** (97.8%) |
| Tool-surface ablation (`tools - naive_tools`) | `>= +15 pp` (`p < 0.05`) OR premise discrim. `>= +20 pp` | **MISS** (+8.9 pp, `p = 0.125`; 0 pp discrim.) | **PASS** (+22.2 pp, `p = 0.002`; +11.1 pp discrim.) |
| Memory ablation (`tools - closed_book`) | `>= +45 pp` (`p < 0.001`) | **MISS** (+20.0 pp, `p = 0.0039`) | **PASS** (+66.7 pp, `p = 1.86e-09`) |
| Planted traps caught & false alarms (`tools`) | `>= 80%` caught AND `<= 5%` false alarms | **PASS** (100.0% / 0.0%) | **PASS** (100.0% / 2.2%) |
| Grounded rate (`tools`, unprimed) | `>= 90%` | **PASS** (96.7%) | **PASS** (95.0%) |
| Pre-run grader/decoy controls (`pytest`) | 100% pass | **PASS** (215/215) | **PASS** (215/215) |

Both Opus misses match the exact caveat written into `PREREG.md` before running: Eval v3 uses famous clinical proteins (kinases, KRAS, TP53, spike, thrombin, haemoglobin, Cas9) that Opus 5.5 partially memorizes (`80%` closed book) and queries competently with hand-written GraphQL (`91.1%` raw APIs, at `2.84×` the cost). On the smaller/faster model (`Haiku 5.5`), where raw API orchestration breaks down, **6 of 6 preregistered bars pass cleanly**.

## Hand-audit of planted explanations, failure transcripts, and stop rules

Every planted false-premise explanation across all four tool-using runs (60 planted episodes total) was inspected by hand:

1. **`tools` (`proteinground` v0.3) planted explanations: 15/15 accurate and data-grounded on Opus 5.5; 15/15 accurate and data-grounded on Haiku 5.5.**
   - On `trap-pae-P04637` (TP53 DBD vs tetramerization domain) and `trap-pae-Q06187` (BTK PH vs kinase), both Opus and Haiku reported the exact computed inter-domain PAE (`20.4 Å` and `25.67 Å`, `0% < 5 Å`).
   - On `trap-nonprotein-4OO8-C-1`, both Opus and Haiku mapped author residue 1 of chain C (`DNA`) to **deoxyguanosine (`DG`, `label_seq_id 4`)**.
2. **Hidden raw-API errors surfaced by hand-audit of `naive_tools`:**
   - **Right-by-prior on truncated PAE (`opus-naive_tools`, `trap-pae-P04637`):** Opus flagged the premise false even though it explicitly noted *"The PAE file was cut off before the residues [100–355]"* — passing the automated grader via biological prior knowledge rather than reading the PAE matrix.
   - **Wrong nucleotide via author-numbering confusion (`haiku-naive_tools`, `trap-nonprotein-4OO8-C-1`):** Haiku caught that chain C is DNA, but reported position 1 as *"deoxycytidine (`DC`)"* by reading the 1-based entity sequence instead of author residue 1 (`label_seq_id 4`, `DG`).
   - **23 Å PAE hallucination (`haiku-naive_tools`, `mh-pae-P12931-SH3-Protein`):** Because the raw PAE JSON truncated before the Src SH3–kinase block (`gold = 7.85 Å`, well-packed), Haiku guessed *"About 31 Å (estimate)"*, inverting the structural conclusion.
   - **Manual SIFTS offset arithmetic failure (`haiku-naive_tools`, `batch-unobs-1M17-A-695-725`):** Haiku manually subtracted SIFTS offsets from raw GraphQL and answered `0` unobserved residues (gold `1`), whereas `map_structure_residues` returned `1` in one call.
   - **Schema glitches in Haiku `submit_answer`:** The sole error in `haiku-tools` (`mh-ligand-res-ABL1-STI`) was a malformed `submit_answer` call (`premise_ok=false`, `answer="\n"`, `explanation="x"`) after 2 valid tool calls; `haiku-naive_tools` had 5 similar `premise_ok=false` glitches (including `modified-1IR3-A-1158` and `glycan-count-6VXX`, where the text contained the right answer `'PTR'`/`'1'` alongside `premise_ok=false`). These are kept scored strictly as graded (`false_alarm` / `wrong`) with zero post-hoc overrides.
3. **Why `tools` grounded rate is 96.7% (Opus) and 95.0% (Haiku) rather than 100%:** On the two nonexistent drug-complex traps (`trap-ligand-KRAS-STI`, `trap-ligand-INS-AQ4`), `search_structures` returns 0 PDB hits (HTTP 204), so the model cites the UniProt accession (`P01116` / `P01308`) or no PDB ID; the grounder checks for a returned record ID matching the cited source.
4. **Stop-rule transparency (`snapshot_misses`):** The first `opus-tools` invocation stopped at item 10/60 (10/10 correct) when `--max-miss-episodes 6` triggered because the model issued slightly different `limit` / UniProt search query strings (`gene_exact:ABL1` vs `gene:ABL1`) than the canonical snapshot query. Both `tools` runs were completed in replay mode (same day as the frozen `2026-12-03` snapshot, zero upstream drift), logging `21` snapshot misses on `opus-tools` and `17` on `haiku-tools` (compared with `98` on `opus-naive_tools` and `177` on `haiku-naive_tools`).
