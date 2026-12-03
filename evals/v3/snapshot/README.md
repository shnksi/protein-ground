# Eval v3 frozen snapshot

Gzipped HTTP JSON responses from UniProtKB, RCSB PDB and AlphaFold DB captured by `evals/v3/build_questions.py`, so `proteinground-eval check-gold` and offline test/eval runs read the exact records from which the gold answers were computed.

Data licences:
- UniProtKB (`uniprot-*.json.gz`): CC BY 4.0 (https://www.uniprot.org/help/license)
- AlphaFold DB (`alphafold-*.json.gz`): CC BY 4.0 (https://alphafold.ebi.ac.uk/)
- RCSB PDB (`rcsb-*.json.gz`): CC0 1.0 Public Domain Dedication (https://www.rcsb.org/pages/usage-policy)
