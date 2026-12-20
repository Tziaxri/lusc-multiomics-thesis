"""Regression checks for the publication graphics on small synthetic data."""
from hashlib import sha256
import gzip
import json
from pathlib import Path
import sys
from types import SimpleNamespace
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from scipy.stats import t as student

ROOT = Path(__file__).resolve().parents[1]
for folder in [ROOT / "src", ROOT / "workflow/figures"]:
    sys.path.insert(0, str(folder))
from lusc.figstyle import PRINT_PROFILES, journal_style
from publication import canvas as canv
from publication.planning import cross_edges, split_counts, intersections
from publication.prediction import alteration_order, checked_scores, recheck_interval
from publication.molecular import effect_groups, running_enrichment
from prepare_publication import mean_levels, centred_features
from verify_publication import check_paths, file_checks, check_profile, verify_release, NATIVE, STUDY
from publication.synthesis import tumour_rows


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def test_no_assay_or_factor_lost_between_adjacent_groups():
    order = [339, 368, 369]
    data = np.arange(13*494, dtype=float).reshape(13, 494)
    groups = canv.column_groups(494, order)
    assert [int(r-l) for _, l, r, _ in groups] == [339, 29, 1, 125]
    assert [l for _, l, _, _ in groups] == [0, 341, 372, 375]
    fig, (a, b) = plt.subplots(2)
    canv.block_mesh(a, data, order)
    state = np.r_[np.ones(339), np.zeros(29), 1, np.zeros(125)]
    runs = canv.state_strip(b, state, order, ["white", "black"])
    assert runs == [(0, 339, 1), (341, 29, 0), (372, 1, 1), (375, 125, 0)]
    assert a.get_xlim() == b.get_xlim() == (0, 500)
    np.testing.assert_array_equal(np.column_stack([m.get_array() for m in a.collections]), data)
    np.testing.assert_array_equal(a.collections[2].get_array().ravel(), data[:, 368])
    assert np.all(a.collections[2].get_coordinates()[0, :, 0] == [372, 373])


def test_adjacent_states_coalesce_but_missing_is_neither_binary_class():
    _, ax = plt.subplots()
    runs = canv.state_strip(ax, [1, 1, 1, np.nan, 0, np.nan, np.nan], [2], ["black", "white"])
    assert runs == [(0, 2, 1), (4, 1, 1), (5, 1, 2), (6, 1, 0), (7, 2, 2)]
    assert sum(patch.get_width() for patch in ax.patches) == 7
    assert ax.patches[2].get_facecolor() == mpl.colors.to_rgba(canv.VOID)
    with pytest.raises(ValueError):
        canv.state_strip(ax, [-1], [], ["black", "white"])
    with pytest.raises(ValueError):
        canv.block_mesh(ax, np.ones(2), [])


@pytest.mark.parametrize("cuts", [[0], [4], [-1], [1, 1], [2, 1], [1.5]])
def test_group_cuts_are_distinct_internal_integers(cuts):
    with pytest.raises(ValueError):
        canv.column_groups(4, cuts)


def test_same_patient_order_on_related_panels():
    pat = pd.DataFrame(dict(subtype=["Classical"]*5+["Basal"], nrf2_altered=[0, 1, 1, 0, np.nan, 1],
                            ESTIMATE=[.5, .2, .4, .5, .95, .7]), index=list("ebcadf"))
    assert canv.subtype_sort(pat).index.tolist() == list("cbaedf")
    assert canv.subtype_sort(pat.iloc[::-1]).index.tolist() == list("cbaedf")
    with pytest.raises(ValueError):
        canv.subtype_sort(pd.concat([pat, pat.iloc[:1]]))
    with pytest.raises(ValueError):
        canv.subtype_sort(pat.assign(subtype="undefined"))


def test_upset_exclusive_rows_include_no_dna_observations():
    d = pd.DataFrame(dict(eligible=True, has_rna=True, has_methylation=[1, 1, 1, 1, 0], has_mirna=True,
                          dna=[1, 1, 1, 0, 0], altered=[1, 0, 0, np.nan, np.nan]))
    x = intersections(d)
    assert x.people.to_list() == [3, 1, 1] and x.positives.sum() == 1
    assert x.loc[x.dna == 0, "people"].sum() == 2


def test_transform_preserves_sign_ranking_and_extremes():
    vals = np.array([-15., -14.9, -1, 0., 1, 14.9, 15.])
    z = canv.colour_asinh(vals, 15, 2)
    np.testing.assert_allclose(z, -z[::-1])
    assert z[0] == -1 and z[-1] == 1 and np.all(np.diff(z) > 0)
    for bound, step in [(14, 2), (15, 0), (np.inf, 1)]:
        with pytest.raises(ValueError):
            canv.colour_asinh(vals, bound, step)


def test_offsets_are_bounded_and_do_not_change_y_or_the_random_state():
    original = np.r_[np.ones(7), 2., 2., 9.]
    y = original.copy()
    offsets = canv.spread(y, .23)
    np.testing.assert_array_equal(original, y)
    np.testing.assert_array_equal(offsets, canv.spread(y, .23))
    assert np.max(np.abs(offsets)) <= .23 and len(set(offsets[:7])) == 7
    with pytest.raises(ValueError):
        canv.spread([np.nan])


def test_up_and_down_include_change_boundary_exclude_q_boundary():
    neutral, low, high = effect_groups(np.array([-1., 1., 1., .99]), np.array([.04, .01, .05, .01]), 1.)
    assert low[0].tolist() == [True, False, False, False]
    assert high[0].tolist() == [False, True, False, False]
    assert neutral[0].tolist() == [False, False, True, True]
    with pytest.raises(ValueError):
        effect_groups(np.array([1.]), np.array([0.]), .5)


def test_fgsea_vertices_against_full_running_sum():
    stats = np.array([4., 3., 1., -.25, -2., -3.])
    hits = np.array([1, 2, 5])
    x, y = running_enrichment(stats, hits)
    steps = np.full(len(stats), -1. / (len(stats) - len(hits)))
    steps[hits-1] = np.abs(stats[hits-1])/np.abs(stats[hits-1]).sum()
    assert x.tolist() == [0, 0, 1, 1, 2, 4, 5, 7]
    np.testing.assert_allclose(y, np.r_[0., steps.cumsum(), 0.][x], atol=1e-14)
    for bad in ([], [0], [1, 1], [1.9], [2, 1], [7]):
        with pytest.raises(ValueError):
            running_enrichment(stats, bad)
    with pytest.raises(ValueError):
        running_enrichment(stats[::-1], hits)


def test_oncoprint_carries_both_mutation_classes_and_copy_events():
    d = pd.DataFrame({"nrf2_altered": [1, 1, 0], "subtype": ["Basal", "Classical", "Basal"]})
    for g in ("NFE2L2", "KEAP1", "CUL3"):
        d[g+"_mut"] = ""
        d[g+"_alt"] = 0
        d[g+"_cna"] = ""
    d.loc[0, ["NFE2L2_alt", "NFE2L2_mut", "NFE2L2_cna"]] = [1, "Missense_Mutation;In_Frame_Del", "AMP"]
    d.loc[1, ["KEAP1_alt", "KEAP1_cna"]] = [1, "DEL"]
    audits = pd.DataFrame(dict(symbol="NFE2L2", patients=1, qualifies=True,
                               mutationType=["Missense_Mutation", "In_Frame_Del"]))
    order, totals = alteration_order(d, audits)
    assert order.index.tolist() == [0, 1]
    assert order.iloc[0].NFE2L2_type == ("Missense", "In-frame deletion")
    assert totals["NFE2L2"] == dict(affected=1, both=1, multi_class=1)
    assert totals["KEAP1"] == dict(affected=1, both=0, multi_class=0)
    with pytest.raises(ValueError):
        alteration_order(d.assign(KEAP1_cna="AMP"), audits)


def test_mofa_means_exclude_whole_missing_views_and_align_patients(tmp_path):
    z = np.array([[-1., -1], [1., 1], [-1., -1], [1., 1]])
    m = z.copy()
    m[2:, :] = np.nan
    ids = list("abcd")
    tracks = pd.DataFrame(index=list("cadb"))
    dimensions = pd.DataFrame(dict(n_people=[4, 2, 4], n_features=2), index=["mRNA", "methylation", "miRNA"])
    source = tmp_path / "levels.npz"
    np.savez(source, samples=ids, mRNA=z, methylation=m, miRNA=-z)
    recovered = mean_levels(source, tracks, dimensions)
    assert recovered.index.to_list() == list("cadb")
    np.testing.assert_equal(recovered.methylation.to_numpy(), np.array([np.nan, -1, np.nan, 1.]))
    assert recovered.miRNA.to_list() == [1, 1, -1, -1]
    with pytest.raises(ValueError):
        mean_levels(source, tracks.iloc[:3], dimensions)
    m[2, 0] = 0.
    np.savez(source, samples=ids, mRNA=z, methylation=m, miRNA=-z)
    with pytest.raises(ValueError, match="coverage"):
        mean_levels(source, tracks, dimensions)


def test_gene_centres_and_reference_subtypes_must_agree():
    ids = list("abcd")
    profiles = pd.DataFrame([[32, 32, 2, 2], [4, 4, 4, 4], [2, 3, 31, 30], [2, 3, 4, 3]],
                            columns=ids)
    symbols = ["x", "constant", "y", "x"]
    panel = pd.DataFrame(dict(positive=[1., -1.], negative=[-1., 1.]), index=["x", "y"])
    calls = pd.Series(["positive", "positive", "negative", "negative"], index=ids)
    c = centred_features(profiles, symbols, panel, calls[::-1])
    assert c.shape == (2, 4)
    np.testing.assert_allclose(c.median(axis=1), 0, atol=1e-15)
    with pytest.raises(ValueError, match="subtypes"):
        centred_features(profiles, symbols, panel, calls[::-1].set_axis(ids))


def test_mogonet_edge_support_and_training_only_feature_selection():
    data = pd.DataFrame({"rna": [-4., -3., -2., 2., 3., 4., 1., -1.],
                         "test_only": [1.]*6 + [1e5, -1e5]})
    tr, te = list(range(6)), [6, 7]
    adj, cutoff, n = cross_edges(data, tr, te, cap=2, k=1)
    assert n == 1 and np.isclose(cutoff, 0)
    np.testing.assert_array_equal(adj[0], [False]*3 + [True]*3)
    np.testing.assert_array_equal(adj[1], ~adj[0])
    data.loc[7, "rna"] = 1e4
    other, new_cut, _ = cross_edges(data, tr, te, cap=1, k=1)
    assert new_cut == cutoff
    np.testing.assert_array_equal(other[0], adj[0])
    with pytest.raises(ValueError):
        cross_edges(data, tr, [0, 7], cap=2, k=1)
    with pytest.raises(ValueError):
        cross_edges(data[["test_only"]], tr, te, cap=1, k=1)


@pytest.fixture()
def predictions():
    people = np.arange(329)
    y = pd.Series((people < 95).astype(int), index=people)
    folds = []
    for r in range(1, 6):
        for f in range(1, 6):
            held = (people + r) % 5 + 1 == f
            folds.append(pd.DataFrame(dict(patient=people, repeat=r, outer_fold=f, set=np.where(held, "test", "train"),
                                           inner_fold=np.where(held, 0, (people+f) % 3 + 1))))
    design = pd.concat(folds, ignore_index=True)
    test = design[design.set.eq("test")].copy()
    test["y"], test["p"] = y.loc[test.patient].to_numpy(), .5
    pred = pd.concat([test.assign(model=name) for name in ("left", "right")], ignore_index=True)
    return pred, design, y


def test_repeated_folds_match_each_patient_and_allow_tied_scores(predictions):
    pred, design, y = predictions
    sub = split_counts(design, y)
    assert len(sub) == 25 and set(sub["sum"]) == {19}
    s, truth = checked_scores(pred.iloc[::-1], ["left", "right"], design, y)
    assert s.shape == (1645, 2) and (s == .5).all().all()
    assert truth.sum() == 475


@pytest.mark.parametrize("defect", ["omitted", "duplicated", "joint_shift", "invalid_prob", "one_null_label",
                                    "inverted", "changed", "train_leak", "bad_inner", "missing_fold"])
def test_score_validation_rejects_misaligned_data(predictions, defect):
    pred, design, y = predictions
    if defect == "omitted":
        pred = pred.iloc[:-1]
    elif defect == "duplicated":
        pred = pd.concat([pred, pred.iloc[:1]])
    elif defect == "joint_shift":
        pred["outer_fold"] = pred.outer_fold % 5 + 1
    elif defect == "invalid_prob":
        pred.loc[0, "p"] = 1.1
    elif defect == "one_null_label":
        pred.loc[0, "y"] = np.nan
    elif defect == "inverted":
        pred["y"] = 1-pred.y
    elif defect == "changed":
        pred.loc[0, "y"] = 1-pred.loc[0, "y"]
    elif defect == "train_leak":
        design.loc[design.set.eq("test"), "inner_fold"] = 1
    elif defect == "bad_inner":
        design.loc[design.inner_fold.eq(1), "inner_fold"] = 3
    elif defect == "missing_fold":
        design = design[design.repeat < 5]
    with pytest.raises(ValueError):
        checked_scores(pred, ["left", "right"], design, y)


def test_paired_interval_is_corrected_for_test_training_ratio():
    v = np.linspace(-.04, .06, num=25)
    se = np.sqrt((1/25 + 1/4) * v.var(ddof=1))
    row = SimpleNamespace(n=25, ratio=.25, difference=.01, se=se,
                          lo=.01+student.ppf(.025, 24)*se, hi=.01+student.ppf(.975, 24)*se)
    recheck_interval(v, row)
    row.se = v.std(ddof=1)/np.sqrt(25)
    with pytest.raises(AssertionError):
        recheck_interval(v, row)
    with pytest.raises(ValueError):
        recheck_interval(v[:-1], row)


def test_reviewed_payloads_bind_uncompressed_contents(tmp_path):
    data = b"col\n1\n"
    expected = sha256(data).hexdigest()
    base = tmp_path / "input"
    base.mkdir()
    f = base / "values.tsv.gz"
    book = canv.Book(base, tmp_path / "out", locked={f.name: expected})
    for timestamp in [1, 2]:
        f.write_bytes(gzip.compress(data, mtime=timestamp))
        assert book.table(f.name).col.tolist() == [1]
    f.write_bytes(gzip.compress(data+b"2\n"))
    with pytest.raises(ValueError, match="digest mismatch"):
        book.table(f.name)
    with pytest.raises(ValueError, match="Invalid source"):
        book.source("../values.tsv.gz")
    with pytest.raises(ValueError, match="unconsumed"):
        book.finish()
    with pytest.raises(ValueError, match="source lock"):
        canv.Book(base, tmp_path / "unlocked")


def test_bounds_duplicate_keys_and_panel_order_are_errors(tmp_path):
    book = canv.Book(tmp_path, tmp_path / "scratch", draft=True)
    with pytest.raises(ValueError):
        book.start("../unsafe", 30)
    p = book.start("geometry", 36)
    with pytest.raises(ValueError):
        p.axes(150, 6, 30, 20)
    p.head(1, 3, "b", "Second panel without first")
    with pytest.raises(ValueError, match="panel order"):
        p.save("Geometry", "Ordering error")
    p = book.start("label", 36)
    p.label(154, 10, "This annotation extends past the artboard")
    p.label(10, 10, "Place 1")
    p.label(10, 10, "Place 2")
    p.save("Label", "Out of bounds")
    flags = book.records["label"]["layout_flags"]
    assert {v[0] for v in flags} == {"edge", "overlap"}
    with pytest.raises(ValueError):
        book.start("label", 36)
    with pytest.raises(ValueError):
        canv.Book(tmp_path, tmp_path / "scratch", draft=True)


@pytest.mark.parametrize("profile,width", [("thesis", 155), ("nature", 183), ("communications", 180),
                                           ("science", 184), ("bioinformatics", 178)])
def test_exports_are_editable_and_style_is_local(tmp_path, profile, width):
    assert PRINT_PROFILES[profile][0] == width
    before = mpl.rcParams["svg.hashsalt"]
    base, out = tmp_path / "base", tmp_path / "out"
    with journal_style(profile):
        book = canv.Book(base, out, profile=profile, locked={"synthetic": "test"}, formats=["svg", "pdf"])
        p = book.start("local", 20)
        p.head(1, 5, "a", "One panel")
        p.label(25, 12, "Quality check", 7.5)
        p.save("Example", "A single panel")
        book.finish()
    assert mpl.rcParams["svg.hashsalt"] == before
    idx = json.loads((out / "figure_index.json").read_text())["local"]
    assert idx["width_mm"] == width and idx["panels"] == ["a One panel"]
    for file, value in idx["files"].items():
        file_checks(out / file, value, idx)
    svg = (out / "local.svg").read_text()
    assert "<text " in svg and (">A</text>" if profile == "science" else ">a</text>") in svg
    file = out / "local.pdf"
    file.write_bytes(b"this is not the expected PDF")
    with pytest.raises(ValueError):
        file_checks(file, idx["files"][file.name], idx)


def test_release_guard_rejects_overlaps_and_injected_file_references(tmp_path):
    inp = tmp_path / "analysis"
    chart = tmp_path / "chart.svg"
    (inp / "v113").mkdir(parents=True)
    (inp / "v113" / "patient_tracks.tsv").touch()
    build = tmp_path / "intermediates"
    check_paths(inp, tmp_path / "fresh", build, "")
    for dst in [inp, tmp_path, inp / "new", build / "new"]:
        with pytest.raises(ValueError):
            check_paths(inp, dst, build, "")
    chart.write_text('<svg><text>figure</text><image href="file:///absent"/></svg>')
    with pytest.raises(ValueError):
        file_checks(chart, sha256(chart.read_bytes()).hexdigest(), {})
    assert len(STUDY) == 31 and len(NATIVE) == 3 and not STUDY.intersection(NATIVE)


def test_overview_order_depends_on_expression_within_subtype_only():
    idx = np.arange(476)
    labels = pd.DataFrame(dict(profiled=True, NFE2L2_alt=idx % 2, KEAP1_alt=0,
                               CUL3_alt=0, nrf2_altered=idx % 2), index=idx)
    score = pd.DataFrame(dict(nrf2=idx % 2, score=(idx % 17)/17.,
                              subtype=np.array(list(canv.SUB))[idx % 4]), index=idx)
    z = pd.DataFrame(np.tile(score.score.to_numpy()[:, None], (1, 19)), index=idx)
    tables = {"nrf2_labels.tsv": labels, "nrf2_target_score.tsv": score, "nrf2_target_z.tsv": z}
    book = SimpleNamespace(table=lambda k, **kw: tables[k].iloc[::-1])
    order = tumour_rows(book).index
    assert list(order[:2]) == [16, 84]
    labels["NFE2L2_alt"] = labels["nrf2_altered"] = score["nrf2"] = 1 - idx % 2
    assert tumour_rows(book).index.equals(order)
    z.iloc[0, 0] = 50
    with pytest.raises(AssertionError):
        tumour_rows(book)
    z.iloc[0, 0] = 0
    labels.loc[1, "KEAP1_alt"] = 1
    with pytest.raises(ValueError, match="DNA definition"):
        tumour_rows(book)


def test_exports_cannot_substitute_linked_directories_or_indexes(tmp_path):
    source = tmp_path / "source"
    source.mkdir()
    folder = tmp_path / "substitute"
    folder.symlink_to(source, target_is_directory=True)
    with pytest.raises(ValueError, match="regular release"):
        verify_release(folder, "overview")
    with pytest.raises(ValueError, match="regular directory"):
        check_profile(folder, "thesis")
    index = tmp_path / "extra.json"
    index.write_text("{}")
    (source / "figure_index.json").symlink_to(index)
    with pytest.raises(ValueError, match="regular index"):
        check_profile(source, "thesis", overview=True)


def test_eps_must_embed_truetype_and_exclude_local_file_paths(tmp_path):
    out = tmp_path / "overview.eps"
    base = "%!PS-Adobe-3.0 EPSF-3.0\n"
    for payload in [base, base + "/FontType 42 def\n%%Title: file:///local\n"]:
        out.write_text(payload)
        with pytest.raises(ValueError, match="EPS"):
            file_checks(out, sha256(out.read_bytes()).hexdigest(), {})
    with journal_style("bioinformatics"):
        book = canv.Book(tmp_path / "src", tmp_path / "fig", profile="bioinformatics",
                         locked={"synthetic": "test"}, formats=["eps"])
        p = book.start("overview", 15)
        p.label(15, 6, "Effect in percentage points")
        p.save("Example", "Independent vector example")
        book.finish()
    rec = book.records["overview"]
    file_checks(book.out / out.name, rec["files"][out.name], rec)


def test_overview_cli_does_not_allow_eps_for_translucent_figures(monkeypatch, tmp_path, capsys):
    import render_publication
    for extra, message in [(["--only", "markers", "--formats", "eps"], "only nrf2-summary"),
                           (["--draft", "--formats", "eps"], "draft uses PNG"),
                           (["--only", "unknown"], "Unknown plot names")]:
        monkeypatch.setattr(sys, "argv", ["render_publication.py", str(tmp_path / "in"), "--out",
                                         str(tmp_path / "out"), *extra])
        with pytest.raises(SystemExit) as error:
            render_publication.main()
        assert error.value.code == 2 and message in capsys.readouterr().err
        assert not (tmp_path / "out").exists()


def test_communications_leaders_follow_the_one_point_rule(tmp_path):
    with journal_style("communications"):
        book = canv.Book(tmp_path / "input", tmp_path / "out", profile="communications", draft=True)
        page = book.start("leaders", 60)
        ax = page.axes(10, 10, 100, 40)
        note = ax.annotate("Gene", xy=(.3, .4), xytext=(.2, .8),
                           arrowprops=dict(arrowstyle="-", linewidth=.62))
        assert note.arrow_patch.get_linewidth() == .62
        page._finalise()
        assert note.arrow_patch.get_linewidth() == 1.
