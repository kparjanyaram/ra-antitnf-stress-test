"""Figure 1 of the manuscript: pipeline and leakage controls. Run from the repo root."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BOXES = {  # name: (x, y, text, colour)
    "data": (5, 9.2, "4 public GEO cohorts (214 patients, 100 responders)\nPBMC RNA-seq | whole-blood RNA-seq | 2 blood microarrays", "#dbe9f6"),
    "parse": (5, 7.6, "Checksum-verified download, label mapping, gene symbols\n10,581 genes shared by all cohorts", "#dbe9f6"),
    "feat": (5, 6.0, "Per-sample scores: pathways and cell markers\nLeakage control: each sample is scored on its own", "#fde8c8"),
    "cv": (1.75, 3.9, "PBMC models\nnested CV (5x10 outer, 3 inner)\npermutation test\n\nLeakage control: imputation,\nscaling and tuning refit\ninside each training fold", "#fde8c8"),
    "transfer": (5, 3.9, "Transfer tests\nPBMC to whole blood\nsub-cohort to sub-cohort\nleave one cohort out", "#dcefdc"),
    "fixed": (8.25, 3.9, "Fixed-direction tests\n(no training, post hoc)\nserostatus subset | NLR proxy\n39-gene signature vs\n1,000 random gene sets", "#dcefdc"),
    "out": (5, 1.5, "AUC with bootstrap 95% CI, calibration, decision curve, power analysis", "#eeeeee"),
}
ARROWS = [("data", "parse"), ("parse", "feat"), ("feat", "cv"), ("feat", "transfer"), ("feat", "fixed"),
          ("cv", "out"), ("transfer", "out"), ("fixed", "out")]

fig, ax = plt.subplots(figsize=(10, 8))
ax.set(xlim=(0, 10), ylim=(0.8, 10)); ax.axis("off")
art = {k: ax.text(x, y, s, ha="center", va="center", fontsize=9.5, zorder=3,
                  bbox=dict(boxstyle="round,pad=0.6", fc=c, ec="#444444")) for k, (x, y, s, c) in BOXES.items()}
fig.canvas.draw()
ext = {k: a.get_bbox_patch().get_window_extent().transformed(ax.transData.inverted()) for k, a in art.items()}
for a, b in ARROWS:
    tail = (min(max(BOXES[b][0], ext[a].x0 + .3), ext[a].x1 - .3), ext[a].y0)
    head = (min(max(BOXES[a][0], ext[b].x0 + .3), ext[b].x1 - .3), ext[b].y1)
    ax.annotate("", head, tail, arrowprops=dict(arrowstyle="-|>", color="#444444", lw=1.3))
fig.savefig("results/figure1_pipeline.png", dpi=200, bbox_inches="tight")
