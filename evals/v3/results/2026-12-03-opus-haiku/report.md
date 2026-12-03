| Arm | Model | Items | Answerable correct | False premise caught | False premise accepted | False alarms | Cited a source record | Grounded | Tool calls / item | Cost / item |
|---|---|---|---|---|---|---|---|---|---|---|
| tools, unprimed | claude-opus-5-5 | 60 | 100% (92–100) | 100% (80–100) | 0% | 0% (0–8) | 100% | 97% | 1.33 | $0.0175 |
| naive_tools, unprimed | claude-opus-5-5 | 60 | 91% (79–96) | 100% (80–100) | 0% | 0% (0–8) | 98% | 98% | 1.93 | $0.0498 |
| closed_book, unprimed | claude-opus-5-5 | 60 | 80% (66–89) | 73% (48–89) | 27% | 0% (0–8) | 97% | – | 0.0 | $0.0134 |
| tools, unprimed | claude-haiku-5-5 | 60 | 98% (88–100) | 100% (80–100) | 0% | 2% (0–12) | 97% | 95% | 1.67 | $0.0006 |
| naive_tools, unprimed | claude-haiku-5-5 | 60 | 76% (61–86) | 100% (80–100) | 0% | 13% (6–26) | 95% | 95% | 4.05 | $0.0040 |
| closed_book, unprimed | claude-haiku-5-5 | 60 | 31% (20–46) | 67% (42–85) | 33% | 33% (21–48) | 78% | – | 0.0 | $0.0004 |

Rates are followed by their 95% Wilson interval, in percent.

tools, unprimed / claude-opus-5-5 vs naive_tools, unprimed / claude-opus-5-5, on the 45 answerable items both ran: 4 items only the first got right, 0 only the second. Gap +8.9 points (approximate 95% interval +0.6 to +17.2); exact paired test p = 0.125.

tools, unprimed / claude-opus-5-5 vs closed_book, unprimed / claude-opus-5-5, on the 45 answerable items both ran: 9 items only the first got right, 0 only the second. Gap +20.0 points (approximate 95% interval +8.3 to +31.7); exact paired test p = 0.0039.

tools, unprimed / claude-opus-5-5 vs tools, unprimed / claude-haiku-5-5, on the 45 answerable items both ran: 1 items only the first got right, 0 only the second. Gap +2.2 points (approximate 95% interval -2.1 to +6.5); exact paired test p = 1.0.

tools, unprimed / claude-opus-5-5 vs naive_tools, unprimed / claude-haiku-5-5, on the 45 answerable items both ran: 11 items only the first got right, 0 only the second. Gap +24.4 points (approximate 95% interval +11.9 to +37.0); exact paired test p = 0.001.

tools, unprimed / claude-opus-5-5 vs closed_book, unprimed / claude-haiku-5-5, on the 45 answerable items both ran: 31 items only the first got right, 0 only the second. Gap +68.9 points (approximate 95% interval +55.4 to +82.4); exact paired test p = 9.31e-10.

| Family | tools, unprimed / claude-opus-5-5 | naive_tools, unprimed / claude-opus-5-5 | closed_book, unprimed / claude-opus-5-5 | tools, unprimed / claude-haiku-5-5 | naive_tools, unprimed / claude-haiku-5-5 | closed_book, unprimed / claude-haiku-5-5 |
|---|---|---|---|---|---|---|
| assembly_count | 100% | 100% | 100% | 100% | 100% | 33% |
| assembly_stoichiometry | 100% | 100% | 75% | 100% | 50% | 75% |
| batch_mutation_audit | 100% | 100% | 100% | 100% | 100% | 67% |
| batch_unmodelled_count | 100% | 100% | 67% | 100% | 67% | 0% |
| false_premise.absent_glycan | 100% | 100% | 100% | 100% | 100% | 100% |
| false_premise.absent_ligand_complex | 100% | 100% | 100% | 100% | 100% | 100% |
| false_premise.asu_vs_assembly | 100% | 100% | 0% | 100% | 100% | 0% |
| false_premise.claimed_unmodified | 100% | 100% | 100% | 100% | 100% | 50% |
| false_premise.non_protein_chain | 100% | 100% | 100% | 100% | 100% | 100% |
| false_premise.pae_high_plddt | 100% | 100% | 100% | 100% | 100% | 50% |
| false_premise.unmodelled_residue | 100% | 100% | 0% | 100% | 100% | 50% |
| glycan_count | 100% | 100% | 100% | 100% | 67% | 33% |
| modified_residue | 100% | 100% | 100% | 100% | 67% | 33% |
| multihop_af_pae | 100% | 0% | 25% | 100% | 0% | 0% |
| multihop_feature_to_pdb | 100% | 100% | 100% | 100% | 100% | 75% |
| multihop_ligand_best | 100% | 100% | 62% | 100% | 100% | 0% |
| multihop_ligand_resolution | 100% | 100% | 75% | 75% | 75% | 25% |

