#!/usr/bin/env python3
"""
Project 3Di alignment gaps onto unaligned AA sequences (no Biopython required).

Each AA residue is placed in the column of the 3Di alignment that holds the
corresponding structural residue, so that AA and 3Di alignments share columns.

Usage:
    python aa_from_3di_alignment_nobiopy.py <aa.fasta> <3di_aligned.fasta> <out_aa_aligned.fasta> \
        [--id-mode token|full] [--loose]
"""

import sys
import argparse


def parse_fasta(path, id_mode="token"):
    """
    读取 FASTA，返回 (id, seq) 生成器。
    id_mode:
      - "token": 使用标题行第一个空格前的 token（与 Biopython SeqIO.id 一致）
      - "full":  使用整行标题（去掉 '>'）
    """
    with open(path, 'r') as f:
        sid, chunks = None, []
        for line in f:
            if not line:
                continue
            if line.startswith('>'):
                if sid is not None:
                    yield sid, ''.join(chunks).replace(' ', '').replace('\r', '')
                header = line[1:].strip()
                sid = header.split()[0] if id_mode == "token" else header
                chunks = []
            else:
                chunks.append(line.strip())
        if sid is not None:
            yield sid, ''.join(chunks).replace(' ', '').replace('\r', '')


def project_aa_to_3di(aa_fa, di_aln_fa, out_fa, id_mode="token", strict=True):
    # 读入未对齐的 AA
    aa = {}
    for sid, seq in parse_fasta(aa_fa, id_mode=id_mode):
        aa[sid] = seq

    missing = []
    n_ok = 0
    with open(out_fa, 'w') as out:
        for sid, di_aln in parse_fasta(di_aln_fa, id_mode=id_mode):
            if sid not in aa:
                missing.append(sid)
                if strict:
                    raise SystemExit(f"[ERROR] {sid} 不在 {aa_fa} 中。请确保 ID 完全一致（同一链命名）。")
                else:
                    continue
            aaseq = aa[sid]

            # 校验：3Di 非 gap 的数量应等于 AA 长度
            ungapped_len = sum(1 for c in di_aln if c != '-')
            if ungapped_len != len(aaseq):
                msg = (f"[ERROR] {sid} 长度不匹配：3Di 非 gap 列数={ungapped_len}, "
                       f"AA 长度={len(aaseq)}。检查是否链/ID不一致、结构断链或AA截取不同。")
                if strict:
                    raise SystemExit(msg)
                else:
                    print("[WARN]", msg, file=sys.stderr)

            # 映射
            i = 0
            alaa = []
            for c in di_aln:
                if c == '-':
                    alaa.append('-')
                else:
                    if i >= len(aaseq):
                        # 宽松模式下填充 X，避免崩溃
                        alaa.append('X')
                    else:
                        alaa.append(aaseq[i])
                    i += 1

            # 严格回转校验
            if strict and ''.join(alaa).replace('-', '') != aaseq:
                raise SystemExit(f"[ERROR] {sid} 回转校验失败：去除 gap 后的 AA 不等于原始 AA。")

            out.write(f">{sid}\n{''.join(alaa)}\n")
            n_ok += 1

    if missing:
        print(f"[WARN] 在 3Di 对齐中有 {len(missing)} 个 ID 未在 AA 中找到，例如：{missing[:5]}", file=sys.stderr)
    print(f"[INFO] 完成：输出 {n_ok} 条序列到 {out_fa}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description="将 3Di 对齐投影为 AA 对齐（不依赖 Biopython）")
    ap.add_argument("aa_fasta", help="未对齐 AA FASTA（来自 dump 第2列）")
    ap.add_argument("di_aln_fasta", help="已对齐 3Di FASTA（famsa3di 输出）")
    ap.add_argument("out_fasta", help="输出 AA 对齐 FASTA")
    ap.add_argument("--id-mode", choices=["token", "full"], default="token",
                    help="ID 解析方式：token=标题首个空格前（默认，与 SeqIO.id 一致）；full=整行标题")
    ap.add_argument("--loose", action="store_true", help="宽松模式：遇到不一致时尽量输出并给警告")
    args = ap.parse_args()
    project_aa_to_3di(args.aa_fasta, args.di_aln_fasta, args.out_fasta,
                      id_mode=args.id_mode, strict=not args.loose)


if __name__ == "__main__":
    main()