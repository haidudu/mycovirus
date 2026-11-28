#!/usr/bin/env python3
import sys, argparse

def parse_fasta(path, id_mode="token"):
    with open(path, 'r') as f:
        sid, chunks = None, []
        for line in f:
            if line.startswith('>'):
                if sid is not None:
                    yield sid, ''.join(chunks).replace(' ', '').replace('\r','')
                header = line[1:].strip()
                sid = header.split()[0] if id_mode=="token" else header
                chunks = []
            else:
                chunks.append(line.strip())
        if sid is not None:
            yield sid, ''.join(chunks).replace(' ', '').replace('\r','')

def read_alignment(path, id_mode="token"):
    ids, seqs = [], []
    L = None
    for sid, seq in parse_fasta(path, id_mode=id_mode):
        ids.append(sid); seqs.append(seq)
        if L is None:
            L = len(seq)
        elif len(seq) != L:
            raise SystemExit(f"[ERROR] {path} 中序列长度不一致：{sid} 长度={len(seq)}，预期={L}")
    if L is None:
        raise SystemExit(f"[ERROR] {path} 为空或格式不对")
    return ids, seqs  # 所有 seqs 等长

def reorder_by(ids_target, ids_from, seqs_from):
    pos = {i:k for k,i in enumerate(ids_from)}
    try:
        return [seqs_from[pos[i]] for i in ids_target]
    except KeyError as e:
        miss = [i for i in ids_target if i not in pos]
        raise SystemExit(f"[ERROR] ID 不一致：在修剪后对齐中缺少 {len(miss)} 个，例如 {miss[:5]}")

def columns_as_tuples(ids, seqs):
    L = len(seqs[0])
    # 返回每一列按ID顺序拼成的元组，便于逐列比对
    return [tuple(s[i] for s in seqs) for i in range(L)]

def infer_kept_indices(orig_fa, trim_fa, id_mode="token"):
    ids_o, seqs_o = read_alignment(orig_fa, id_mode=id_mode)
    ids_t, seqs_t = read_alignment(trim_fa, id_mode=id_mode)
    if set(ids_o) != set(ids_t):
        diff = list((set(ids_o)^set(ids_t)))[:5]
        raise SystemExit(f"[ERROR] 原始与修剪后 3Di 对齐 ID 集合不一致，差集示例：{diff}")

    seqs_t = reorder_by(ids_o, ids_t, seqs_t)
    cols_o = columns_as_tuples(ids_o, seqs_o)
    cols_t = columns_as_tuples(ids_o, seqs_t)

    kept, j = [], 0
    for i in range(len(cols_o)):
        if j >= len(cols_t):
            break
        if cols_o[i] == cols_t[j]:
            kept.append(i)
            j += 1
    if j != len(cols_t):
        raise SystemExit(f"[ERROR] 仅匹配到 {j}/{len(cols_t)} 列。请确认 trimmed 是从 orig 直接修剪得到的。")
    return kept  # 0-based 列索引

def apply_mask_to_alignment(in_fa, kept_idx, out_fa, id_mode="token"):
    ids, seqs = read_alignment(in_fa, id_mode=id_mode)
    with open(out_fa, 'w') as w:
        for sid, s in zip(ids, seqs):
            t = ''.join(s[i] for i in kept_idx)
            w.write(f">{sid}\n{t}\n")

def main():
    ap = argparse.ArgumentParser(description="从 3Di 原始/修剪对齐推断列遮罩，并应用到 AA 对齐")
    ap.add_argument("--orig3di", required=True, help="原始 3Di 对齐（未修剪）")
    ap.add_argument("--trim3di", required=True, help="修剪后的 3Di 对齐")
    ap.add_argument("--aaaln", required=True, help="AA 完整对齐（由原始 3Di 投影得到）")
    ap.add_argument("--outaa", required=True, help="输出 AA 修剪后对齐")
    ap.add_argument("--id-mode", choices=["token","full"], default="token",
                    help="ID 解析方式：token=取标题首个空格前（默认）；full=整行标题")
    args = ap.parse_args()

    kept = infer_kept_indices(args.orig3di, args.trim3di, id_mode=args.id_mode)
    print(f"[INFO] 保留列数：{len(kept)}", file=sys.stderr)
    apply_mask_to_alignment(args.aaaln, kept, args.outaa, id_mode=args.id_mode)
    print(f"[INFO] 已将同样的列应用到 {args.outaa}", file=sys.stderr)

if __name__ == "__main__":
    main()
