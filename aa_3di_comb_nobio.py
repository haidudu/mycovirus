#!/usr/bin/env python3
"""
Combine trimmed 3Di and AA FASTA alignments into one FASTA file and
write an IQ-TREE NEXUS partition file (no Biopython required).

Usage:
    python aa_3di_comb_nobio.py --di <3di_trimmed.fasta> --aa <aa_trimmed.fasta> \
        --out <combined.fasta> [--iqtree-dir DIR] [--di-model MODEL] [--aa-model MODEL]
"""

import argparse
import os
import re
import sys


def parse_fasta(path):
    seqs = {}
    order = []
    sid = None
    with open(path, 'r', encoding='utf-8') as f:
        for line in f:
            if not line.strip():
                continue
            if line.startswith('>'):
                sid = line[1:].strip()
                if sid in seqs:
                    raise ValueError(f"Duplicate ID in {path}: {sid}")
                order.append(sid)
                seqs[sid] = []
            else:
                if sid is None:
                    raise ValueError(f"FASTA parse error in {path}: sequence before any header")
                seqs[sid].append(re.sub(r'\s+', '', line))
    # join
    for k in seqs:
        seqs[k] = ''.join(seqs[k])
    return order, seqs


def best_model_from_iqtree(iqtree_file):
    with open(iqtree_file, 'r', encoding='utf-8') as f:
        for line in f:
            if 'Best-fit model according to BIC:' in line:
                return line.split(':', 1)[1].strip()
    return None


def main():
    ap = argparse.ArgumentParser(
        description="Combine 3Di+AA MSAs and build IQ-TREE partitions (no Biopython needed)"
    )
    ap.add_argument("--di", required=True, help="3Di trimmed alignment (FASTA)")
    ap.add_argument("--aa", required=True, help="AA trimmed alignment (FASTA)")
    ap.add_argument("--out", required=True,
                    help="Output combined FASTA, e.g., E_combined_trim35.fasta")
    ap.add_argument("--iqtree-dir", default="./",
                    help="Directory containing .iqtree reports (must exist)")
    ap.add_argument("--di-model",
                    help="Override 3Di model string (e.g., 3DI+F+R6). If unset, read from .iqtree")
    ap.add_argument("--aa-model",
                    help="Override AA model string (e.g., EX_EHO+FU+R8). If unset, read from .iqtree")
    args = ap.parse_args()

    # Parse FASTAs
    order_aa, aa = parse_fasta(args.aa)
    order_di, di = parse_fasta(args.di)

    # ID consistency
    if set(aa.keys()) != set(di.keys()):
        only_aa = sorted(set(aa.keys()) - set(di.keys()))
        only_di = sorted(set(di.keys()) - set(aa.keys()))
        msg = []
        if only_aa:
            msg.append(f"IDs only in AA ({len(only_aa)}): {only_aa[:5]}{' ...' if len(only_aa) > 5 else ''}")
        if only_di:
            msg.append(f"IDs only in 3Di ({len(only_di)}): {only_di[:5]}{' ...' if len(only_di) > 5 else ''}")
        sys.exit("ERROR: 3Di and AA ID sets differ.\n" + "\n".join(msg))

    # Combine (follow AA order)
    with open(args.out, 'w', encoding='utf-8') as out:
        for sid in order_aa:
            out.write(f">{sid}\n{di[sid]}{aa[sid]}\n")

    # Lengths (assume at least one seq exists)
    any_sid = order_aa[0]
    len3di = len(di[any_sid])
    lenaa = len(aa[any_sid])

    # Find models
    di_model = args.di_model
    aa_model = args.aa_model

    iqdir = args.iqtree_dir
    if not iqdir.endswith(os.sep):
        iqdir += os.sep

    if di_model is None:
        di_iqt = iqdir + os.path.basename(args.di) + ".iqtree"
        if not os.path.exists(di_iqt):
            sys.exit(f"ERROR: {di_iqt} not found. Provide --di-model or put the .iqtree here.")
        di_model = best_model_from_iqtree(di_iqt)
        if di_model is None:
            sys.exit(f"ERROR: Cannot find 'Best-fit model according to BIC:' in {di_iqt}. Provide --di-model.")

    if aa_model is None:
        aa_iqt = iqdir + os.path.basename(args.aa) + ".iqtree"
        if not os.path.exists(aa_iqt):
            sys.exit(f"ERROR: {aa_iqt} not found. Provide --aa-model or put the .iqtree here.")
        aa_model = best_model_from_iqtree(aa_iqt)
        if aa_model is None:
            sys.exit(f"ERROR: Cannot find 'Best-fit model according to BIC:' in {aa_iqt}. Provide --aa-model.")

    # Write partitions (derive name by stripping the real extension, e.g. .fas or .fasta)
    base = os.path.splitext(args.out)[0]
    nxs_path = base + "_parts.nex"
    if os.path.abspath(nxs_path) == os.path.abspath(args.out):
        sys.exit("ERROR: partition file would overwrite the combined FASTA. Check --out.")

    nxs = (
        "#nexus\nbegin sets;\n"
        f"\tcharset part1 = 1-{len3di};\n"
        f"\tcharset part2 = {len3di + 1}-{len3di + lenaa};\n"
        f"\tcharpartition mine = {di_model}:part1, {aa_model}:part2;\n"
        "end;\n"
    )
    with open(nxs_path, 'w', encoding='utf-8') as out:
        out.write(nxs)

    prefix = os.path.basename(base) + "_partitions"

    print(f"[OK] Combined FASTA: {args.out}")
    print(f"[OK] Partitions NEX: {nxs_path}")
    print("Run IQ-TREE as:\n  "
          f"iqtree2 -s {args.out} -p {nxs_path} -B 1000 --alrt 1000 -T AUTO --prefix {prefix}")


if __name__ == "__main__":
    main()