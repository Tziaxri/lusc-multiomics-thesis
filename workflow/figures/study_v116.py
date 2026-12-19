"""Original vector diagrams of the biological questions and executed workflow."""
import numpy as np
from matplotlib.patches import Ellipse, Polygon
from artwork import INK, GREY, PALE, LINE, BLUE, RED, TEAL, VIOLET, GOLD


def tissue(book):
    p = book.start("tissue", 69)
    p.head(1, 4, "a", "Two sections of bulk tissue")
    p.head(79, 4, "b", "Three measurements per specimen")
    p.line(76, 1, 76, 66)
    # Geometrical cartoons only. No fitted cell counts or fractions.
    def cell(x, y, kind):
        if kind == 0:
            p.board.add_patch(Ellipse((x, y), 10, 4.5, angle=15, fc="#cde4f2", ec=BLUE, lw=.7))
            p.dot(x, y, BLUE, 1.1)
        if kind == 1:
            xy = [(x+4.6*np.cos(a), y+4.0*np.sin(a)) for a in np.arange(6)*np.pi/3]
            p.board.add_patch(Polygon(xy, ec=RED, fc="#fbe1d2", lw=.65))
            p.dot(x+.4, y-.3, RED, 1.9)
        if kind == 2:
            p.dot(x, y, "#dcefe9", 2.4, ec=TEAL, lw=.65)
            p.dot(x-.3, y, TEAL, 1.55)
    for x, name in [(18, "Adjacent lung"), (55, "Tumour")]:
        p.label(x, 12, name, 8.3, INK, True, "center")
    for x, y in [(10, 21), (22, 21), (31, 26), (24, 34), (11, 34), (7, 28), (18, 42), (28, 42)]:
        cell(x, y, 0)
    for x, y in [(17, 26), (8, 41), (31, 18), (39, 38), (61, 43), (71, 20)]:
        cell(x, y, 2)
    for i in range(3):
        for j in range(3):
            cell(46 + i*8.6 + j%2*4.3, 21+j*7.9, 1)
    cell(49, 44, 0)
    p.label(1.7, 51, "Illustrative cell types", 7.9, GREY, True)
    p.keyline(3, 57, "Alveolar", BLUE, "_")
    p.keyline(23, 57, "Malignant", RED, "h")
    p.keyline(46, 57, "Immune", TEAL, "o")
    p.label(1.7, 64.5, "A marker can fall when its source cells are rarer.", 8.1)
    for i, (name, value, color) in enumerate([
            ("Messenger RNA", "Transcript abundance", BLUE),
            ("DNA methylation", "Signal fraction at a CpG", GOLD),
            ("MicroRNA", "Hairpin-level abundance", VIOLET)]):
        y = 16 + 17*i
        p.label(108, y-2, name, 8.6, INK, True)
        p.label(108, y+3, value, 7.8, GREY)
        if i == 0:
            for j in range(3):
                x = np.linspace(81, 103-j*1.7, 60)
                p.board.plot(x, y+(j-1)*3+.6*np.cos(x*1.3), color=color, lw=1.1)
        if i == 1:
            p.line(81, y+.6, 103, y+.6, color, 1)
            p.line(81, y+2.6, 103, y+2.6, color, 1)
            for x in (83, 89, 95, 101):
                p.line(x, y, x, y-2.6, color)
                p.dot(x, y-3.1, color if x != 95 else "white", 1.1, ec=color, lw=.8)
        if i == 2:
            t = np.linspace(-np.pi/2, np.pi/2, 45)
            p.board.plot([81, 96, *(98+3*np.cos(t)), 96, 81],
                         [y-1.6, y-1.6, *(y+3*np.sin(t)), y+1.6, y+1.6], color=color, lw=1.1)
            for x in range(83, 97, 2):
                p.line(x, y-1.6, x, y+1.6, color, .65)
    p.label(79, 64.5, "Each assay averages over a mixture of cells.", 8.1)
    p.save("Cell mixtures and the three molecular assays",
           "An illustrative adjacent section contains more alveolar cells than a tumour section. "
           "RNA, methylation and microRNA readouts combine contributions from multiple cell types.")


def mechanism(book):
    p = book.start("mechanism", 77)
    p.head(1, 4, "a", "Basal turnover")
    p.head(80, 4, "b", "Stabilisation and transcription")
    p.line(76, 1, 76, 52)
    # Protein interactions, not residue coordinates.
    p.label(2, 12, "CUL3–RBX1 ubiquitin ligase", 8.3, INK, True)
    p.line(8, 17, 44, 17, INK, 3)
    p.line(18, 17, 18, 21, INK, 1.3)
    p.line(42, 17, 42, 21, INK, 1.3)
    for i, x in enumerate([18, 42]):
        p.board.add_patch(Ellipse((x, 24), 17, 8, ec=BLUE, fc="#e6f4fb", lw=1))
        p.label(x, 24, "KEAP1", 7.6, BLUE, True, "center")
        p.line(x, 28, x, 31.7, GREY)
        p.label(x, 37.2, ["DLG", "ETGE"][i], 7.4, GREY, False, "center")
    p.line(4, 32, 54, 32, RED, 2.6)
    p.label(57, 32, "NRF2", 8.2, RED, True)
    for j in range(3):
        p.dot(30, 30-2.8*j, GOLD, 1.3)
    p.label(30, 21, "Ub", 7.3, GOLD, True, "center")
    p.arrow(30, 34, 30, 41)
    p.label(30, 46, "Proteasomal degradation", 8.4, INK, True, "center")
    p.label(80, 12, "Reduced NRF2 turnover", 8.3, INK, True)
    p.label(80, 17.4, "Stress or impaired complex function", 8.0, GREY)
    p.arrow(115, 21, 115, 25.8)
    p.rect(80, 27, 73, 24)
    p.label(83, 31.2, "Nucleus", 7.5, GREY)
    p.line(84, 40, 149, 40, GREY, .9)
    p.line(84, 41.3, 149, 41.3, GREY, .9)
    p.line(100, 40.7, 131, 40.7, TEAL, 2.8)
    for x, name, col in [(108, "NRF2", RED), (123, "sMaf", BLUE)]:
        p.board.add_patch(Ellipse((x, 35), 16, 8, ec=col, fc="white", lw=1))
        p.label(x, 35, name, 7.7, col, True, "center")
    p.arrow(133, 36, 148, 36, TEAL)
    p.label(116.5, 46.5, "Antioxidant response element", 7.9, INK, False, "center")
    p.line(1, 55, 154, 55)
    p.head(1, 60, "c", "Measurements in this study")
    p.label(1.4, 67, "DNA", 8.3, RED, True)
    p.label(13, 67, "Qualifying mutation or copy change", 8.1)
    p.label(80, 67, "RNA", 8.3, BLUE, True)
    p.label(92, 67, "Mean standardised target expression", 8.1)
    p.label(1.4, 73, "Protein turnover, binding to DNA and metabolic flux were not measured.", 8.0, GREY)
    p.save("NRF2 turnover and the measurements used here",
           "KEAP1 binds NRF2 through DLG and ETGE motifs and recruits a ligase for degradation. "
           "When stabilised, NRF2 can bind DNA with a small Maf partner. DNA calls and expression are indirect readouts.")


def design(book):
    p = book.start("design", 82)
    flow = book.table("cohort/flow.tsv").set_index("key").n
    p.label(1, 4, "Question", 8.2, GREY, True)
    p.label(48, 4, "Material and comparison", 8.2, GREY, True)
    p.label(109, 4, "Evidence", 8.2, GREY, True)
    for i, (a, b, c, u, v, col) in enumerate([
            ("Tissue change", "Same person", "Tumour and adjacent lung",
             f"{flow.paired_rna} RNA, {flow.paired_methylation} CpG, {flow.paired_mirna} miRNA pairs", "Paired differences\nand pathway scores", BLUE),
            ("Tumour variation", "Across people", f"{flow.eligible} eligible tumours",
             f"{flow.three_view} with all three views", "Shared factors and\nmissing-view checks", TEAL),
            ("DNA association", "Across groups", f"{flow.dna} tumours with both DNA assays",
             "Altered versus reference", "Mean differences before\nand after adjustment", RED),
            ("Prediction", "Held-out people", f"{flow.prediction} complete labelled tumours",
             "Three views versus RNA alone", "Paired changes in\ndiscrimination", VIOLET),
            ("Prognosis", "Time since diagnosis", f"{flow.os} with overall survival",
             f"{flow.os_factors} in adjusted factor models", "Hazard ratios and\nmodel diagnostics", GOLD)]):
        y = 14.5+14.7*i
        p.line(1, y-7.3, 154, y-7.3)
        p.rect(1, y-4.8, 1.1, 9.6, col)
        p.label(4, y-2.3, a, 8.5, INK, True)
        p.label(4, y+2.4, b, 7.9, GREY)
        p.label(48, y-2.3, c, 8.1, INK, True)
        p.label(48, y+2.4, u, 7.9, GREY)
        p.label(109, y, v, 7.9, linespacing=1.32)
    p.save("Questions and analysis populations",
           "Each biological question has its own sample set. Paired tissue comparisons, factor analysis, "
           "DNA association, held-out classification and prognosis have distinct units of inference.")


def cohort(book):
    p = book.start("cohort", 111)
    f = book.table("cohort/flow.tsv").set_index("key")
    n = f.n
    d = book.table("cohort/overlap.tsv").query("eligible > 0").sort_values("eligible", ascending=False)
    if d.eligible.sum() != n.eligible or d.dna.sum() != n.dna or d.altered.sum() != f.altered.dna:
        raise ValueError("Inconsistent sample intersections")
    p.head(1, 4, "a", "Eligibility and DNA coverage")
    for i, (x, y, count, label, sub, color) in enumerate([
            (1, 10, n.union, "Primary tumours", "At least one assay", INK),
            (54, 10, n.eligible, "Eligible", "All have RNA", TEAL),
            (107, 10, n.dna, "Both DNA assays", f"{int(f.altered.dna)} altered", RED)]):
        p.rect(x, y, 46, 21, PALE)
        p.rect(x, y, 46, .8, color)
        p.label(x+2, y+5, str(count), 13, color, True)
        p.label(x+2, y+11.5, label, 8.4, INK, True)
        p.label(x+2, y+16.8, sub, 7.9, GREY)
        if i:
            p.arrow(x-6, y+10, x-1, y+10)
    p.label(1, 36, f"{n.neoadjuvant} excluded for prior treatment", 7.9, GREY)
    p.label(76, 36, f"{n.dna_missing} lack one or both DNA assays", 7.9, GREY)
    p.head(1, 46, "b", "Exact intersections among eligible patients")
    for x, text in zip([9, 24, 39, 114, 131.5, 147],
                       ["RNA", "CpG", "miRNA", "Eligible", "Labelled", "Altered"]):
        p.label(x, 54, text, 7.8, INK, True, "center")
    p.label(51, 54, "Patients", 7.7, GREY)
    for i, row in enumerate(d.itertuples()):
        y = 61.5 + 7.3*i
        xs = [9, 24, 39]
        vals = [row.rna, row.methylation, row.mirna]
        p.line(xs[0], y, max(x for x, v in zip(xs, vals) if v), y, INK, 1.3)
        for x, v in zip(xs, vals):
            p.dot(x, y, INK if v else "white", 1.25, ec=INK if v else LINE, lw=.85, zorder=3)
        x = 51
        for count, colour in [(row.altered, RED), (row.dna-row.altered, TEAL),
                              (row.eligible-row.dna, "#c2cfda")]:
            if count < 0:
                raise ValueError("Invalid nested DNA counts")
            width = 51*count/d.eligible.max()
            if count:
                p.rect(x, y-2, width, 4, colour)
            x += width
        for x, num, c in zip([114, 131.5, 147], [row.eligible, row.dna, row.altered], [INK, INK, RED]):
            p.label(x, y, str(num), 8.5, c, True, "center")
    p.line(1, 88, 154, 88)
    p.keyline(3, 93, "Assay present", INK)
    p.keyline(40, 93, "DNA altered", RED, "s")
    p.keyline(75, 93, "DNA reference", TEAL, "s")
    p.keyline(114, 93, "Unlabelled", "#c2cfda", "s")
    p.label(1, 100.5, f"Three views and DNA calls identify the {n.prediction} benchmark patients in the first row.", 8.4, INK, True)
    p.label(1, 106, f"{n.three_view_unlabelled} complete cases lack a label and {n.labelled_incomplete} labelled cases lack a view.", 8.1, GREY)
    p.save("Cohort flow and molecular overlap",
           f"After {n.neoadjuvant} exclusions, {n.eligible} tumours remain. Of {n.three_view} with all molecular views, "
           f"{n.prediction} have a DNA label and {int(f.altered.prediction)} qualify as altered. "
           "Each bar partitions patients by altered, reference and unknown status.",
           d.assign(reference=d.dna-d.altered, unlabelled=d.eligible-d.dna)[
               ["eligible", "dna", "altered", "reference", "unlabelled"]].to_dict("list"))


def workflow(book):
    f = book.table("cohort/flow.tsv").set_index("key").n
    p = book.start("workflow", 130)
    p.label(1, 4, "Stage", 8.3, GREY, True)
    p.label(40, 4, "Inputs", 8.3, GREY, True)
    p.label(93, 4, "Operation and output", 8.3, GREY, True)
    rows = [
        ("Identification", f"TCGA benchmark matrices\n{f.union} primary tumours", "Check codes, join participants, exclude\nprior therapy and retain adjacent tissue", BLUE),
        ("Alignment", "Frozen clinical and DNA data,\nhistorical subtype labels", "Rebuild expression centroids and purity\njoins, define the three-gene DNA label", BLUE),
        ("Paired models", "RNA and miRNA abundance,\nselected methylation panel", "Filter, transform and fit paired limma\nmodels with assay-specific correction", TEAL),
        ("Interpretation", "Paired ranks, molecular views,\ngene sets and signed weights", "Test gene sets, score footprints and\ncheck cis and predicted target pairs", TEAL),
        ("Integration", "Frozen MOFA2 scores, weights,\nseed alignments and raw views", "Rebuild scaled inputs, verify reconstruction\nand relate factors to DNA and covariates", VIOLET),
        ("Outcomes", "Clinical endpoints, stage,\npatient and molecular variables", "Estimate hazards and check time trends,\ninfluence and multiplicity", TEAL),
        ("Classification", f"Frozen splits and predictions\nfor {f.prediction} labelled tumours", "Audit nested folds, recompute metrics,\nrefit seeded elastic nets and compare", VIOLET),
        ("Synthesis", "Verified tables, contrasts\nand model diagnostics", "Trace figures and numerical results to\nsources and state limits of inference", INK)]
    for i, (name, data, operation, col) in enumerate(rows):
        y = 15.3+13.8*i
        p.line(9, y-6.8, 154, y-6.8)
        if i < len(rows)-1:
            p.arrow(4, y+3.4, 4, y+10.2, LINE, .9)
        p.dot(4, y, col, 2.8)
        p.label(4, y, str(i+1), 7.5, "white", True, "center")
        p.label(9, y, name, 8.1, col, True)
        p.label(40, y, data, 7.75, linespacing=1.34)
        p.label(93, y, operation, 7.75, linespacing=1.34)
    p.line(1, 119, 154, 119)
    p.keyline(3, 125, "Source checks", BLUE)
    p.keyline(34, 125, "Recomputed analyses", TEAL)
    p.keyline(76, 125, "Checks of archived models and sensitivity analyses", VIOLET)
    p.save("From source matrices to verified results",
           "Eight computational stages connect patient checks and molecular contrasts to frozen model "
           "verification, endpoint analysis, held-out classification and export of verified results.")


def factor_design(book):
    fit = book.table("mofa_fit_summary.tsv").set_index("quantity").value.to_dict()
    over = book.table("cohort/overlap.tsv").query("eligible > 0").sort_values("eligible", ascending=False)
    p = book.start("factor-design", 92)
    p.head(1, 4, "a", "Observed tumour measurements")
    p.head(84, 4, "b", "Joint reconstruction")
    p.line(79, 2, 79, 60)
    p.label(1, 12, "People", 7.6, GREY)
    for i, (key, name, color, fk) in enumerate([("rna", "RNA", BLUE, "mRNA"),
                                               ("methylation", "CpG", GOLD, "methylation"),
                                               ("mirna", "miRNA", VIOLET, "miRNA")]):
        x = 14+20.5*i
        p.label(x+9.5, 12, name, 8.1, color, True, "center")
        p.label(x+9.5, 17, f"{int(fit['features_'+fk]):,}", 8.1, INK, False, "center")
        for j, r in enumerate(over.itertuples()):
            y = 21+8.8*j
            if i == 0:
                p.label(10, y+3.6, str(r.eligible), 8.2, INK, True, "right")
            ok = getattr(r, key)
            p.rect(x, y, 19, 7.6, color if ok else PALE)
            if not ok:
                p.label(x+9.5, y+3.6, "–", 8.5, GREY, False, "center")
        p.label(x+9.5, 59, f"n = {fit['n_'+fk]}", 7.7, color, True, "center")
    k = fit["active_factors_best"]
    p.label(84, 13, "One score matrix for all patients", 8.2, INK, True)
    p.rect(85, 19, 13.5, 27, "#dce9ef")
    p.label(91.75, 32, "Z", 11.5, INK, True, "center")
    p.label(103, 32, "×", 11, GREY, False, "center")
    for j, (name, color) in enumerate(zip(["RNA", "CpG", "miRNA"], [BLUE, GOLD, VIOLET])):
        p.rect(108, 19 + 10*j, 43, 7.4, color)
        p.label(129.5, 22.7+10*j, f"{name} weights, transposed", 7.6, "white", True, "center")
    p.label(84, 52.3, f"{fit['n_samples']} patients × {k} factors", 8.2, INK, True)
    p.label(84, 58.2, "One set of loadings per assay", 8.0, GREY)
    p.line(1, 64, 154, 64)
    p.head(1, 70, "c", "Identifying a factor across starts")
    for i, (x, a, b) in enumerate([(1, f"{fit['seeds']} initialisations", "Compare final ELBO"),
                                    (51, f"Retain seed {fit['best_seed']}", "Match scores by |r|"),
                                    (101, "Check recurrence", "Count matches above 0.85")]):
        p.label(x+1, 78, a, 8.5, INK, True)
        p.label(x+1, 84, b, 7.9, GREY)
        if i < 2:
            p.arrow(x+39, 81, x+47, 81)
    p.save("Missing assays, shared scores and factor matching",
           f"Rows show exact assay intersections. Absent views are left missing. A common {fit['n_samples']} by {k} "
           "score matrix combines with a separate set of loadings for each assay.")


def validation_design(book):
    ff = book.table("bench_data/folds.tsv")
    size = ff[ff.set == "test"].groupby(["repeat", "outer_fold"]).size()
    p = book.start("validation-design", 106)
    p.head(1, 4, "a", f"{ff.patient.nunique()} patients in {ff.repeat.nunique()} repeats of {ff.outer_fold.nunique()} outer folds")
    p.label(1, 12, "One outer split", 8.0, GREY)
    for j in range(5):
        x = 34 + j*24
        p.rect(x, 8, 23.3, 8, BLUE if j < 4 else RED)
        p.label(x+11.65, 12, "Training" if j < 4 else "Test", 7.9, "white", True, "center")
    p.label(34, 21, f"Use {ff.loc[ff.set == 'train', 'inner_fold'].nunique()} inner folds for model selection", 8.1, BLUE, True)
    p.label(119, 21, f"Hold out {size.min()}–{size.max()}", 8.1, RED, True)
    p.arrow(60, 24, 60, 28.5)
    p.rect(1, 30, 128, 12, PALE)
    p.label(3, 36, "Training patients only", 8.1, INK, True)
    p.label(40, 33.6, "Rank features by variance and estimate means and scales.", 7.9)
    p.label(40, 38.3, "Apply these choices to validation patients in the same split.", 7.9)
    p.line(142, 25, 153, 25, RED, .85)
    p.arrow(153, 25, 153, 85, RED, .85)
    p.arrow(35, 43, 35, 48)
    p.arrow(110, 43, 110, 48)
    p.head(1, 52, "b", "Elastic net")
    p.head(76, 52, "c", "MOGONET")
    p.line(71, 49, 71, 84)
    for j, (name, col) in enumerate(zip(["RNA", "CpG", "miRNA"], [BLUE, GOLD, VIOLET])):
        x = 2+j*21
        p.rect(x, 58, 20, 6, col)
        p.label(x+10, 61, name, 7.6, "white", True, "center")
        x = 77+j*25
        p.rect(x, 58, 24, 6, col)
        p.label(x+12, 61, name+" graph", 7.5, "white", True, "center")
    p.label(2, 69, "Concatenate the selected features.", 8.0)
    p.label(2, 75, "Tune penalty and mixing by AUROC.", 8.0)
    p.label(2, 81, "Repeat with RNA alone.", 8.0, BLUE, True)
    p.label(77, 69, "Multiply sigmoid-transformed logits.", 8.0)
    p.label(77, 75, "Tune graph density by balanced accuracy.", 8.0)
    p.label(77, 81, "Also score each test patient alone.", 8.0, TEAL, True)
    p.line(1, 86, 154, 86)
    p.head(1, 92, "d", "Refit on the outer training set and score the same held-out patients")
    p.label(1.3, 100, f"Pair the {len(size)} test-fold differences. Each person contributes {ff.repeat.nunique()} test predictions per model.", 8.3)
    p.save("Nested comparisons on identical outer folds",
           "The test fold is held out during screening, scaling and model selection. Elastic nets concatenate "
           "features. Graph networks fuse outputs. Scores on identical test folds are paired for comparison.")
