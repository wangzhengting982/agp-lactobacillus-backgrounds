"""Rebuild the publication values in supplementary Tables S1–S3 from the analysis outputs."""
import argparse
import csv
from pathlib import Path


def read(folder, name):
    with (folder / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(folder, name, rows):
    with (folder / (name + ".tsv")).open("w", encoding="utf-8", newline="") as stream:
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


def qvalue(value):
    value = float(value)
    return "<0.0001" if value < 0.0001 else f"{value:.3g}"


def build(data, output):
    output.mkdir(parents=True, exist_ok=True)
    rows = [["目标属", "全部阳性样本数", "训练集样本数/人数", "测试集样本数/人数",
             "测试集阳性样本数", "分类AUROC", "回归R²"]]
    for r in read(data, "genus_models.tsv"):
        rows.append([r["target"], r["target_present"], f"{r['n_train']}/{r['persons_train']}",
                     f"{r['n_test']}/{r['persons_test']}", r["test_events"],
                     f"{float(r['AUROC']):.3f}", f"{float(r['R2']):.3f}"])
    write(output, "Table_S1", rows)

    tests = read(data, "screening_tests.tsv")
    rows = [["目标属与候选特征（微生物类内名次）", "候选种与原特征读数匹配比例",
             "属–种共现q值训练／测试", "测试集物种追溯¹"]]
    # The two manuscript contrasts. Counts, fractions, ranks and q values come from the screen.
    contrasts = [
        ("Ligilactobacillus", "Acidaminococcus intestini", "Ligilactobacillus ruminis",
         "联合乳杆菌属 ×氨基酸球菌属", "肠道氨基酸球菌", "瘤胃乳杆菌"),
        ("Lactobacillus", "Lacticaseibacillus rhamnosus", "Lactobacillus iners",
         "乳杆菌属 ×乳酪杆菌属", "鼠李糖乳酪杆菌", "惰性乳杆菌"),
    ]
    for genus, candidate, species, label, candidate_cn, target_cn in contrasts:
        subset = [r for r in tests if r["target_genus"] == genus and r["candidate"] == candidate]
        (train,) = [r for r in subset if r["level"] == "genus_species" and r["subset"] == "train"]
        (hold,) = [r for r in subset if r["level"] == "genus_species" and r["subset"] == "hold"]
        (trace,) = [r for r in subset if r["level"] == "species_species" and r["subset"] == "hold"
                    and r["target_species"] == species and r["feature"] == hold["feature"]]
        rows.append([f"{label}（{hold['rank']}）",
                     f"{candidate_cn}{100 * float(hold['candidate_read_fraction']):.1f}%",
                     f"{qvalue(train['q_pr'])}／{qvalue(hold['q_pr'])}",
                     f"{target_cn}{trace['both']}/{hold['both']}人"])
    write(output, "Table_S2", rows)

    estimates = {r["model"]: r for r in read(data, "agp_pair.tsv")}
    r = estimates["base"]
    both, target, candidate, neither = (int(r[k]) for k in ("both", "target_only", "candidate_only", "neither"))
    rows = [["A　两种菌的存在状态（每人一份样本）"],
            ["瘤胃乳杆菌", "肠道氨基酸球菌存在", "肠道氨基酸球菌不存在", "合计"],
            ["存在", f"{both:,}", f"{target:,}", f"{both+target:,}"],
            ["不存在", f"{candidate:,}", f"{neither:,}", f"{candidate+neither:,}"],
            ["合计", f"{both+candidate:,}", f"{target+neither:,}", f"{int(r['n']):,}"],
            ["B　瘤胃乳杆菌存在的调整比值比"], ["模型", "人数", "调整OR", "95% CI"]]
    for model, label in [("base", "基础调整"), ("food", "进一步调整膳食")]:
        r = estimates[model]
        rows.append([label, f"{int(r['n']):,}", f"{float(r['OR']):.2f}",
                     f"{float(r['lo']):.2f}–{float(r['hi']):.2f}"])
    (r,) = read(data, "agp_correlations.tsv")
    rows.extend([["C　共同存在者中两菌相对丰度的秩相关"], ["分析对象", "人数", "Spearman ρ", "P值"],
                 ["两菌共同存在者", r["N"], f"{float(r['rho']):.2f}",
                  "<0.001" if float(r["P"]) < .001 else f"{float(r['P']):.3f}"]])
    write(output, "Table_S3", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    build(args.data, args.output)
