# mycovirus: Structure-guided phylogeny of the SsFlalV1 E protein

This repository contains the scripts and workflow used to reconstruct the phylogeny of the E protein of *Sclerotinia sclerotiorum* mycovirus SsFlalV1 (lineage C), using structure-informed 3Di alignments and amino acid (AA) alignments combined in a partitioned maximum-likelihood analysis.

## Repository contents

| File | Description |
|---|---|
| `aa_from_3di_alignment_nobiopy.py` | Projects unaligned AA sequences onto a 3Di alignment, so that AA and 3Di share the same alignment columns. |
| `build_mask_and_apply.py` | Infers the columns retained by trimAl from the full and trimmed 3Di alignments, and applies the same column mask to the AA alignment. |
| `aa_3di_comb_nobio.py` | Concatenates trimmed 3Di and AA alignments and writes an IQ-TREE NEXUS partition file. |
| `3DI/` | The 3Di substitution model file used in IQ-TREE. |

All scripts run with Python 3 and do not require Biopython.

## Methods overview

1. **Structure to 3Di.** Predicted full-length SsFlalV1C glycoprotein structures were converted into 3Di sequences with the `structureto3didescriptor` module in Foldseek.
2. **Structure-informed MSA.** The 3Di sequences were aligned with a modified FAMSA (Deorowicz et al. 2016; Puente-Lelievre et al. 2023). Because each 3Di character represents the structural state of one residue, the alignment reflects structural homology.
3. **Trimming.** The 3Di MSA was trimmed with trimAl using a gap threshold of 35% (`-gt 0.35`), following Mifsud et al. (2024) and Puente-Lelievre et al. (2023).
4. **AA mapping.** Aligned 3Di characters were mapped back to their AA residues with `aa_from_3di_alignment_nobiopy.py`. The same trimming mask was then applied to the AA alignment with `build_mask_and_apply.py`. This yields four MSAs: full 3Di, trimmed 3Di, full AA, and trimmed AA.
5. **Model selection.** The best-fit substitution model for each alignment was chosen with ModelFinder (`-m TESTONLY`) in IQ-TREE 2 (Nguyen et al. 2015). The candidate set included standard models (e.g., LG, WAG, JTT, Dayhoff, Blosum62), the EX-series and EHO models, the custom 3Di model, with `-mfreq FU`, `F` and `-mrate E,G,R`.
6. **Concatenation and partitioning.** The trimmed 3Di and AA alignments were concatenated. Each partition was assigned its own best-fit model.
7. **Tree inference.** The partitioned tree was inferred with IQ-TREE 2. Support was assessed with 1000 ultrafast bootstrap replicates (`-B 1000`) and SH-aLRT tests (`--alrt 1000`).
8. **Model comparison.** Partition-wise log-likelihoods (`-wpl`) were used to compare the combined partitioned model with single-partition (AA-only and 3Di-only) analyses. The combined model fit significantly better, and single-partition trees showed signs of long-branch attraction (LBA), so the combined 3Di + AA partitioned tree was chosen as the final result.

## Requirements

- Python 3.8 or later
- [Foldseek](https://github.com/steineggerlab/foldseek) (structure to 3Di conversion)
- [FAMSA](https://github.com/refresh-bio/FAMSA) (modified version used for 3Di alignment, see Methods)
- [trimAl](http://trimal.cgenomics.org/) (version 1.4 or later)
- [IQ-TREE 2](http://www.iqtree.org/) (version 2.x)

## Workflow

Input and output file names must match the table below. Run the steps in order.

| Step | Tool / script | Input | Output |
|---|---|---|---|
| 1 | Foldseek (`structureto3didescriptor`) | Predicted SsFlalV1C E-protein structures | `all_3di.fasta` |
| 2 | FAMSA | `all_3di.fasta` | `all_3di_famsa.fasta` |
| 3 | trimAl (`-gt 0.35`) | `all_3di_famsa.fasta` | `all_3di_famsa_trim35.fasta` |
| 4 | `aa_from_3di_alignment_nobiopy.py` | Unaligned AA sequences, `all_3di_famsa.fasta` | `AA_projected_all.fasta` |
| 5 | `build_mask_and_apply.py` | `all_3di_famsa.fasta`, `all_3di_famsa_trim35.fasta`, `AA_projected_all.fasta` | `AA_projected_trim35.fasta` |
| 6 | `aa_3di_comb_nobio.py` | `all_3di_famsa_trim35.fasta`, `AA_projected_trim35.fasta` | `E_combined_trim35.fasta`, `E_combined_trim35_parts.nex` |
| 7 | IQ-TREE 2 (`-m TESTONLY`) | Each of the four alignments | `*.iqtree` (best-fit model) |
| 8 | IQ-TREE 2 (`-p`, partitioned) | `E_combined_trim35.fasta`, `E_combined_trim35_parts.nex` | `E_trim35.treefile` |

## Commands

### Step 1: Foldseek 3Di conversion

Run `structureto3didescriptor` in Foldseek on the predicted structures (see the original notebook for the exact command used).

### Step 2: Structure-informed alignment

```bash  
famsa all_3di.fasta all_3di_famsa.fasta  
```

### Step 3: Trimming

```bash  
trimal -in all_3di_famsa.fasta -out all_3di_famsa_trim35.fasta -gt 0.35  
```

### Step 4: Project AA onto the 3Di alignment

```bash  
python aa_from_3di_alignment_nobiopy.py AA_unaligned.fasta all_3di_famsa.fasta AA_projected_all.fasta  
```

### Step 5: Apply the 3Di trimming mask to the AA alignment

```bash  
python build_mask_and_apply.py \
    --orig3di all_3di_famsa.fasta \
    --trim3di all_3di_famsa_trim35.fasta \
    --aaaln AA_projected_all.fasta \
    --outaa AA_projected_trim35.fasta  
```

### Step 6: Combine 3Di and AA, and write the partition file

Run this after the models in Step 7 have been inferred, so that the `.iqtree` report files are available.

```bash  
python aa_3di_comb_nobio.py \
    --di all_3di_famsa_trim35.fasta \
    --aa AA_projected_trim35.fasta \
    --out E_combined_trim35.fasta \
    --iqtree-dir ./  
```

### Step 7: Model selection (ModelFinder)

Run each alignment separately.

```bash  
# AA alignment  
iqtree2 -s all_AA_famsa.fasta -st AA -m TESTONLY \
    -mset Blosum62,Dayhoff,DCMut,JTT,JTTDCMut,LG,Poisson,Poisson+FQ,PMB,WAG,EX2,EX3,EHO,EX_EHO \
    -mfreq FU,F -mrate E,G,R -T AUTO --prefix all_AA_famsa  

# 3Di alignment (use the 3Di model file in the 3DI/ directory; do not use -st AA)  
iqtree2 -s all_3di_famsa.fasta -m TESTONLY -mset 3DI -mfreq FU,F -mrate E,G,R -T AUTO --prefix all_3di_famsa  
```

Repeat the AA command for `AA_famsa_trim35.fasta`, and the 3Di command for `all_3di_famsa_trim35.fasta`, using the `--prefix` matching each file.

### Step 8: Partitioned tree

```bash  
iqtree2 -s E_combined_trim35.fasta -p E_combined_trim35_parts.nex \
    -B 1000 --alrt 1000 -wpl -T AUTO --prefix E_trim35  
```

The `-wpl` option writes partition-wise log-likelihoods to the `.iqtree` report, which are used to compare models.

## Model selection results

| Alignment | Best-fit model (BIC) |
|---|---|
| `all_AA_famsa.fasta` | EX_EHO+FU+R8 |
| `AA_famsa_trim35.fasta` | EX_EHO+FU+R8 |
| `all_3di_famsa.fasta` | 3DI+F+R7 |
| `all_3di_famsa_trim35.fasta` | 3DI+F+R6 |

The complete model lists are available in the Zenodo repository of Mifsud et al. (2024).

## Results

The final tree is the partitioned 3Di + AA maximum-likelihood tree from `E_trim35.treefile`. The full-alignment analyses (`all_*`) were used as robustness checks.

![E protein phylogeny of SsFlalV1C](figures/E_protein_tree.png)

## Notes

- Use `--iqtree-dir` to point `aa_3di_comb_nobio.py` to the folder containing the `.iqtree` reports. The script reads the BIC-selected model from each report, or accepts models through `--di-model` and `--aa-model`.
- The models used for partitioning must match those in the model selection table.
- Sequence IDs must be identical across the 3Di and AA alignments. The combining script stops if they differ.

## Citation

If you use this workflow, please cite:

- Mifsud et al. (2024). [full reference to be added]
- Puente-Lelievre et al. (2023). [full reference to be added]
- Deorowicz et al. (2016). FAMSA: Fast and accurate multiple sequence alignment of large datasets. [full reference to be added]
- Nguyen et al. (2015). IQ-TREE: A fast and effective stochastic algorithm for estimating maximum-likelihood phylogenies. *Molecular Biology and Evolution*.
