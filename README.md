# mycovirus: Structure-guided phylogeny of the SsFlalV1 E protein

This repository contains the scripts and workflow used to reconstruct the phylogeny of the E protein of *Sclerotinia sclerotiorum* flavi-like virus 1 (lineage C), using structure-informed 3Di alignments and amino acid (AA) alignments combined in a partitioned maximum-likelihood analysis.

## Repository contents

| File | Description |
|---|---|
| `aa_from_3di_alignment_nobiopy.py` | Projects unaligned AA sequences onto a 3Di alignment, so AA and 3Di share the same alignment columns. |
| `build_mask_and_apply.py` | Infers the columns kept by trimAl from the full and trimmed 3Di alignments, and applies the same column mask to the AA alignment. |
| `aa_3di_comb_nobio.py` | Concatenates trimmed 3Di and AA alignments and writes an IQ-TREE NEXUS partition file. |
| `3DI/` | The 3Di substitution model file for IQ-TREE. Copy it into the working directory before running ModelFinder or tree inference. |
| `pdbs.rar` | Archive of predicted SsFlalV1C E protein structures and structures from Mifsud et al. (2024). Extract it to `pdbs/` before Step 1. |

The scripts require Python 3 and do not need Biopython.

## Methods overview

1. **Structure to 3Di.** Predicted full-length SsFlalV1C glycoprotein structures were converted to 3Di sequences with `structureto3didescriptor` in Foldseek. The per-structure outputs were merged into a single table, from which 3Di and AA FASTA files were extracted.
2. **Structure-informed MSA.** The 3Di sequences were aligned with a modified FAMSA (Deorowicz et al. 2016; Puente-Lelievre et al. 2023). Each 3Di character represents the structural state of one residue, so the alignment reflects structural homology.
3. **Trimming.** The 3Di MSA was trimmed with trimAl at a gap threshold of 35% (`-gt 0.35`), following Mifsud et al. (2024) and Puente-Lelievre et al. (2023).
4. **AA mapping.** AA sequences were projected onto the 3Di alignment with `aa_from_3di_alignment_nobiopy.py`. The same trimming mask was then applied to the AA alignment with `build_mask_and_apply.py`. The AA alignment was not aligned independently. This yields four MSAs: full 3Di, trimmed 3Di, full AA, and trimmed AA.
5. **Model selection.** The best-fit model for each alignment was selected with ModelFinder (`-m TESTONLY`) in IQ-TREE 2 (Nguyen et al. 2015). The candidate set included standard AA models (Blosum62, Dayhoff, DCMut, JTT, JTTDCMut, LG, Poisson, PMB, WAG), the EX-series and EHO models, and the custom 3Di model, with `-mfreq FU,F` and `-mrate E,G,R`.
6. **Concatenation and partitioning.** The trimmed 3Di and AA alignments were concatenated into one dataset. Each partition was assigned its own best-fit model.
7. **Tree inference.** The partitioned tree was inferred in IQ-TREE 2 with 1000 ultrafast bootstrap replicates and 1000 SH-aLRT replicates.
8. **Model comparison.** Single-alignment trees were inferred separately for the 3Di and AA data. Partition-wise log-likelihoods (`-wpl`) were calculated to compare the combined partitioned model with the single-alignment models. The combined model fit significantly better, and single-alignment trees showed evidence of long-branch attraction (LBA), so the combined 3Di + AA partitioned tree was selected as the final result.

## Requirements

- Python 3.8 or later
- [Foldseek](https://github.com/steineggerlab/foldseek) (structure to 3Di conversion)
- [FAMSA](https://github.com/refresh-bio/FAMSA) (modified version used for 3Di alignment, see Methods)
- [trimAl](http://trimal.cgenomics.org/) (version 1.4 or later)
- [IQ-TREE 2](http://www.iqtree.org/) (version 2.0.7 or later)

## Workflow

Run the steps in order. File names must match the commands in each step.

| Step | What it does | Main output |
|---|---|---|
| 1 | Convert structures to 3Di (Foldseek) | `3di_dumps/*.dump` |
| 2 | Merge dumps (`cat`) | `all_3di.tsv` |
| 3 | Extract 3Di and AA FASTA (`awk`) | `all_3di.fasta`, `all_aa.fasta` |
| 4 | Align 3Di sequences (famsa3di) | `all_3di_famsa.fasta` |
| 5 | Trim 3Di alignment (trimAl, `-gt 0.35`) | `all_3di_famsa_trim35.fasta` |
| 6 | Project AA onto 3Di alignment | `all_AA_famsa.fasta` |
| 7 | Apply 3Di trimming mask to AA | `all_AA_famsa_trim35.fasta` |
| 8 | Select best-fit models (ModelFinder) | `model/*.iqtree` reports |
| 9 | Combine 3Di and AA, write partition file | `E_combined_trim35.fasta`, `E_combined_trim35_parts.nex` |
| 10 | Infer partitioned tree (IQ-TREE 2) | `E_partitions_trim35bb.treefile` |
| 11 | Infer single-alignment trees (optional, for comparison) | `all_*.treefile` |
| 12 | Per-partition log-likelihoods on fixed trees (optional) | `gongxian/*_wpl.*` |

## Commands

Placeholders in `<...>` are replaced with your own file names. The examples use the file names from this project.

### Step 1: Foldseek 3Di conversion

General usage:

```bash  
foldseek structureto3didescriptor <input.pdb> <output.dump>  
```

This project:

```bash  
mkdir -p 3di_dumps  

for f in pdbs/*.pdb; do  
  base=$(basename "$f" .pdb)  
  foldseek structureto3didescriptor "$f" "3di_dumps/${base}.dump"  
done  
```

### Steps 2 and 3: Merge and extract FASTA files

General usage:

```bash  
cat <dump_dir>/*.dump > <merged.tsv>  
awk -F'\t' '{print ">"$1; print $3}' <merged.tsv> > <out_3di.fasta>   # column 3: 3Di  
awk -F'\t' '{print ">"$1; print $2}' <merged.tsv> > <out_aa.fasta>    # column 2: AA  
```

This project:

```bash  
cat 3di_dumps/*.dump > all_3di.tsv  
awk -F'\t' '{print ">"$1; print $3}' all_3di.tsv > all_3di.fasta  
awk -F'\t' '{print ">"$1; print $2}' all_3di.tsv > all_aa.fasta  
```

### Step 4: Structure-informed alignment (famsa3di)

General usage:

```bash  
famsa3di -t <threads> <input.fasta> <output_aligned.fasta>  
```

This project:

```bash  
/biosoft/famsa-3di/FAMSA3di-2.2.2/famsa3di -t 8 all_3di.fasta all_3di_famsa.fasta  
```

### Step 5: Trimming (trimAl)

General usage:

```bash  
trimal -in <aligned.fasta> -out <trimmed.fasta> -gt <gap_threshold> -colnumbering  
```

This project (`-gt 0.35` keeps columns with at most 35% gaps):

```bash  
/biosoft/trimAI/trimAl_Linux_x86-64/trimal -in all_3di_famsa.fasta \
    -out all_3di_famsa_trim35.fasta -gt 0.35 -colnumbering  
```

### Step 6: Project AA onto the 3Di alignment

General usage:

```bash  
python aa_from_3di_alignment_nobiopy.py <aa_unaligned.fasta> <3di_alignment.fasta> <aa_projected.fasta> [--id-mode MODE] [--loose]  
```

- `--id-mode`: how sequence IDs are read from FASTA headers. The default matches the first token before a space.
- `--loose`: skips missing IDs and warns on length mismatches, instead of stopping.

This project:

```bash  
python aa_from_3di_alignment_nobiopy.py all_aa.fasta all_3di_famsa.fasta all_AA_famsa.fasta  
```

### Step 7: Apply the 3Di trimming mask to the AA alignment

General usage:

```bash  
python build_mask_and_apply.py --orig3di <3di_full.fasta> --trim3di <3di_trimmed.fasta> \
    --aaaln <aa_full.fasta> --outaa <aa_trimmed.fasta>  
```

This project:

```bash  
python build_mask_and_apply.py \
    --orig3di all_3di_famsa.fasta \
    --trim3di all_3di_famsa_trim35.fasta \
    --aaaln all_AA_famsa.fasta \
    --outaa all_AA_famsa_trim35.fasta  
```

### Step 8: Model selection (ModelFinder)

Copy the `3DI/` model file into the working directory before running the 3Di analyses.

General usage for an AA alignment:

```bash  
iqtree2 -s <aa_alignment.fasta> -st AA -m TESTONLY \
    -mset <model_list> -mfreq FU,F -mrate E,G,R -T <threads> --prefix <prefix>  
```

General usage for a 3Di alignment (do not use `-st AA`):

```bash  
iqtree2 -s <3di_alignment.fasta> -m TESTONLY \
    -mset <model_list> -mfreq FU,F -mrate E,G,R -T <threads> --prefix <prefix>  
```

This project (the model list is the same for all four alignments):

```bash  
# AA alignments  
iqtree2 -nt 16 -st AA -s all_AA_famsa.fasta -m TESTONLY \
    -mset Blosum62,Dayhoff,DCMut,JTT,JTTDCMut,LG,Poisson,PMB,WAG,EX2,EX3,EHO,EX_EHO,3DI \
    -mfreq FU,F -mrate E,G,R --prefix model/all_AA_famsa  

iqtree2 -nt 16 -st AA -s all_AA_famsa_trim35.fasta -m TESTONLY \
    -mset Blosum62,Dayhoff,DCMut,JTT,JTTDCMut,LG,Poisson,PMB,WAG,EX2,EX3,EHO,EX_EHO,3DI \
    -mfreq FU,F -mrate E,G,R --prefix model/all_AA_famsa_trim35  

# 3Di alignments  
iqtree2 -nt 16 -s all_3di_famsa.fasta -m TESTONLY \
    -mset Blosum62,Dayhoff,DCMut,JTT,JTTDCMut,LG,Poisson,PMB,WAG,EX2,EX3,EHO,EX_EHO,3DI \
    -mfreq FU,F -mrate E,G,R --prefix model/all_3di_famsa  

iqtree2 -nt 16 -s all_3di_famsa_trim35.fasta -m TESTONLY \
    -mset Blosum62,Dayhoff,DCMut,JTT,JTTDCMut,LG,Poisson,PMB,WAG,EX2,EX3,EHO,EX_EHO,3DI \
    -mfreq FU,F -mrate E,G,R --prefix model/all_3di_famsa_trim35  
```

Check the `.iqtree` report in `model/` for each run before continuing.

### Step 9: Combine 3Di and AA, and write the partition file

General usage:

```bash  
python aa_3di_comb_nobio.py --di <3di.fasta> --aa <aa.fasta> --out <combined.fasta> \
    [--iqtree-dir DIR] [--di-model MODEL] [--aa-model MODEL]  
```

- `--iqtree-dir`: folder containing the `.iqtree` reports from Step 8. The script reads the best-fit model from each report.
- `--di-model` and `--aa-model`: set the models directly, without reading reports.
- The script writes `<out>` and `<out without extension>_parts.nex`.

This project:

```bash  
python aa_3di_comb_nobio.py --di all_3di_famsa_trim35.fasta \
    --aa all_AA_famsa_trim35.fasta --out E_combined_trim35.fasta --iqtree-dir model/  

python aa_3di_comb_nobio.py --di all_3di_famsa.fasta \
    --aa all_AA_famsa.fasta --out E_combined_all.fas --iqtree-dir model/  
```

### Step 10: Partitioned tree

General usage:

```bash  
iqtree2 -s <combined.fasta> -p <parts.nex> -B 1000 --alrt 1000 -T AUTO --prefix <prefix>  
```

This project:

```bash  
iqtree2 -s E_combined_trim35.fasta -p E_combined_trim35_parts.nex \
    -B 1000 --alrt 1000 -T AUTO --prefix E_partitions_trim35bb  

iqtree2 -s E_combined_all.fas -p E_combined_all_parts.nex \
    -B 1000 --alrt 1000 -T AUTO --prefix E_combined_allbb  
```

The second run uses the untrimmed alignment as a robustness check.

### Step 11: Single-alignment trees (for comparison)

These runs use the models already selected in Step 8. Run them in the directory containing the `3DI/` model file. The `-st AA` flag is used only for AA alignments.

```bash  
nohup iqtree2 -s ../all_AA_famsa.fasta -st AA -m EX_EHO+FU+R8 -bb 1000 --alrt 1000 -T 18 --prefix all_AA_famsa > all_AA_famsa.log 2>&1 &  

nohup iqtree2 -s ../all_3di_famsa.fasta -m 3DI+F+R7 -bb 1000 --alrt 1000 -T 18 --prefix all_3di_famsa > all_3di_famsa.log 2>&1 &  

nohup iqtree2 -s ../all_AA_famsa_trim35.fasta -st AA -m EX_EHO+FU+R8 -bb 1000 --alrt 1000 -T 18 --prefix all_AA_famsa_trim35 > all_AA_famsa_trim35.log 2>&1 &  

nohup iqtree2 -s ../all_3di_famsa_trim35.fasta -m 3DI+F+R6 -bb 1000 --alrt 1000 -T 18 --prefix all_3di_famsa_trim35 > all_3di_famsa_trim35.log 2>&1 &  
```

### Step 12: Per-partition log-likelihoods on fixed trees

General usage (evaluates an alignment on an existing tree, without tree search):

```bash  
iqtree2 -s <alignment.fasta> -z <tree.treefile> -n 0 -wpl --prefix <prefix>  
```

This project:

```bash  
iqtree2 -nt 10 -s all_3di_famsa.fasta -z all_3di_famsa.treefile -n 0 -wpl \
    --prefix gongxian/all_3di_famsa_wpl  

iqtree2 -nt 10 -s all_3di_famsa_trim35.fasta -z all_3di_famsa_trim35.treefile -n 0 -wpl \
    --prefix gongxian/all_3di_famsa_trim35_wpl  

iqtree2 -nt 10 -s all_AA_famsa_trim35.fasta -z all_AA_famsa_trim35.treefile -n 0 -wpl \
    --prefix gongxian/all_AA_famsa_trim35_wpl  

iqtree2 -nt 10 -s all_AA_famsa.fasta -z all_AA_famsa.treefile -n 0 -wpl \
    --prefix gongxian/all_AA_famsa_wpl  
```

## Model selection results

| Alignment | Best-fit model (BIC) |
|---|---|
| `all_AA_famsa.fasta` | EX_EHO+FU+R8 |
| `all_AA_famsa_trim35.fasta` | EX_EHO+FU+R8 |
| `all_3di_famsa.fasta` | 3DI+F+R7 |
| `all_3di_famsa_trim35.fasta` | 3DI+F+R6 |

The complete model lists are available in the Zenodo repository of Mifsud et al. (2024).

## Results

The final six trees are finished  (all_AA_famsa_trim35.tree cost me 30+ hours)


## Notes

- Use `--iqtree-dir` to point `aa_3di_comb_nobio.py` to the folder containing the `.iqtree` reports. The script reads the BIC-selected model from each report, or accepts models through `--di-model` and `--aa-model`.
- The models used for partitioning must match those in the model selection table.
- Sequence IDs must be identical across the 3Di and AA alignments. The combining script stops if they differ.

## Citation

If you use this workflow, please cite:

- Mifsud, J. C. O., Lytras, S., Oliver, M. R., Toon, K., Costa, V. A., Holmes, E. C., and Grove, J. 2024. Mapping glycoprotein structure reveals Flaviviridae evolutionary history. *Nature* 633:695-703.
- Nguyen, L.-T., Schmidt, H. A., von Haeseler, A., and Minh, B. Q. 2015. IQ-TREE: a fast and effective stochastic algorithm for estimating maximum-likelihood phylogenies. *Mol Biol Evol* 32:268-274.
- Puente-Lelievre, C., Malik, A. J., Douglas, J., Ascher, D., Baker, M., Allison, J., Poole, A., Lundin, D., Fullmer, M., Bouckert, R., Steinegger, M., and Matzke, N. 2023. Tertiary-interaction characters enable fast, model-based structural phylogenetics beyond the twilight zone. *bioRxiv* 2023.12.12.571181.
- Deorowicz, S., Debudaj-Grabysz, A., and Gudyś, A. 2016. FAMSA: Fast and accurate multiple sequence alignment of huge protein families. *Sci Rep* 6:33964.
