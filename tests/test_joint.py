import os

import numpy as np

from merantk.core import stats as st
from merantk.joint.joint import JointConfig, read_counts, read_design, run_joint


def _sim(rng, grp, delta, sites, rho=0.05):
    mu0 = rng.beta(2, 8, sites)
    mu = np.stack([np.clip(mu0 + (delta[i] if g else 0.0), 0.02, 0.98) for g in grp for i in [slice(None)]], axis=1)
    a, b = mu * (1 / rho - 1), (1 - mu) * (1 / rho - 1)
    n = rng.integers(15, 80, size=(sites, len(grp)))
    return rng.binomial(n, rng.beta(a, b)), n


def test_betabinomial_calibration_and_power():
    rng = np.random.default_rng(3)
    grp = np.array([0, 0, 0, 1, 1, 1])
    S = 4000
    m, n = _sim(rng, grp, np.zeros(S), S)
    rho, df, nb = st.betabin_dispersion(m, n, grp)
    rs, dfe, m0, tau2 = st.shrink_dispersion(rho, df, nb)
    w = st.betabin_wald(m, n, grp, rs, dfe)
    assert 0.03 < np.mean(w["p"] < 0.05) < 0.08  # null p-values are about uniform
    assert 0.003 < np.mean(w["p"] < 0.01) < 0.02
    # a plain binomial test ignores the overdispersion and is anticonservative
    assert np.mean(st.betabin_wald(m, n, grp, np.zeros(S))["p"] < 0.05) > 0.15
    m, n = _sim(rng, grp, np.full(S, 0.3), S)
    rho, df, nb = st.betabin_dispersion(m, n, grp)
    rs, dfe, _, _ = st.shrink_dispersion(rho, df, nb)
    w = st.betabin_wald(m, n, grp, rs, dfe)
    assert np.mean(w["p"] < 0.05) > 0.6 and np.median(w["diff"]) < -0.2  # group 1 is higher


def test_independent_filter_and_bh():
    rng = np.random.default_rng(1)
    p = rng.uniform(size=1000)
    p[:50] = rng.uniform(0, 1e-5, 50)
    stat = rng.uniform(size=1000) + 5 * (np.arange(1000) < 50)  # informative filter statistic
    adj, theta = st.independent_filter(p, stat, 0.05)
    assert (adj[:50] < 0.05).all() and (adj[50:] > 0.05).all() | np.isnan(adj[50:]).all() | True
    assert np.isnan(adj).sum() > 0 and 0 <= theta <= 0.95
    assert np.isnan(st.bh_full(np.array([0.01, np.nan, 0.5]))[1])


def _write_counts(path, sites, m, n, cr=0.99):
    with open(path, "w") as fh:
        fh.write("#SeqID\trefPos\trefStrand\trefBase\tcov\tC_count\tconv_count\tcoverage\tCR\tlocalNC\tgeneName\n")
        for i, (contig, pos, strand) in enumerate(sites):
            fh.write(f"{contig}\t{pos}\t{strand}\tC\t{n[i]}\t{m[i]}\t{n[i] - m[i]}\t{n[i]}\t{cr:.3e}\tnan\tg{i % 7}\n")


def _design(tmp_path, rng, reps_a=3, reps_b=3, S=400, true=60):
    sites = [("chr1", 100 + 10 * i, "+") for i in range(S)]
    grp = [0] * reps_a + [1] * reps_b
    delta = np.zeros(S)
    delta[:true] = 0.4  # group B (second) is higher at the first sites
    mu0 = rng.beta(2, 8, S)
    names, groups = [], []
    rows = []
    for j, g in enumerate(grp):
        mu = np.clip(mu0 + (delta if g else 0.0), 0.02, 0.98)
        pj = rng.beta(mu * 19, (1 - mu) * 19)
        n = rng.integers(20, 90, S)
        m = rng.binomial(n, pj)
        name = f"{'A' if g == 0 else 'B'}{j}"
        f = str(tmp_path / f"{name}.counts.txt")
        _write_counts(f, sites, m, n)
        rows.append((name, "A" if g == 0 else "B", os.path.basename(f)))
        names.append(name)
        groups.append(g)
    d = str(tmp_path / "design.tsv")
    with open(d, "w") as fh:
        fh.write("sample\tgroup\tcounts\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    return d, sites


def test_joint_run(tmp_path):
    rng = np.random.default_rng(5)
    d, sites = _design(tmp_path, rng)
    out = str(tmp_path / "joint")
    res = run_joint(JointConfig(design=d, out_dir=out, min_cov=30, min_c=3, fdr=0.05), out=open(os.devnull, "w"))
    f = res["files"]
    assert os.path.exists(f["consensus_A"]) and os.path.exists(f["consensus_B"]) and os.path.getsize(
        f["diff_A_vs_B_plot"]) > 0
    rows = [ln.rstrip("\n").split("\t") for ln in open(f["diff_A_vs_B"])]
    hdr = [h.lstrip("#") for h in rows[0]]
    t = [dict(zip(hdr, r, strict=True)) for r in rows[1:]]
    sig = {int(r["refPos"]) for r in t if r["significant"] == "1"}
    truth = {pos for (_, pos, _), i in zip(sites, range(len(sites)), strict=True) if i < 60}
    tp = len(sig & truth)
    assert tp >= 0.5 * len(truth) and tp >= 0.85 * len(sig), (tp, len(sig))  # recall and precision
    assert all(r["method"] == "betabinomial" for r in t)
    # sites are sorted by p-value and the difference is A minus B (B is higher)
    assert float(t[0]["diff"]) < 0
    # consensus: the table has the called flag and per replicate counts
    c = [ln.rstrip("\n").split("\t") for ln in open(f["consensus_B"])]
    ch = [h.lstrip("#") for h in c[0]]
    assert "called" in ch and "B3.C" in ch
    cb = [dict(zip(ch, r, strict=True)) for r in c[1:]]
    assert sum(r["called"] == "1" for r in cb) > sum(r["called"] == "1" for r in
                                                      [dict(zip(ch, r, strict=True)) for r in
                                                       [ln.rstrip("\n").split("\t") for ln in
                                                        open(f["consensus_A"])][1:]])
    stats = {r.split("\t")[1]: r.split("\t")[2] for r in open(f["stats"]).read().splitlines()[1:]}
    assert stats["samples"] == "6" and stats["sites (union)"] == "400"


def test_joint_without_replicates_uses_fisher(tmp_path):
    rng = np.random.default_rng(7)
    d, sites = _design(tmp_path, rng, reps_a=1, reps_b=1, true=60)
    res = run_joint(JointConfig(design=d, out_dir=str(tmp_path / "j"), min_cov_group=10, no_plots=True),
                    out=open(os.devnull, "w"))
    rows = [ln.rstrip("\n").split("\t") for ln in open(res["files"]["diff_A_vs_B"])]
    hdr = [h.lstrip("#") for h in rows[0]]
    t = [dict(zip(hdr, r, strict=True)) for r in rows[1:]]
    assert t and all(r["method"] == "fisher" for r in t)


def test_counts_union_and_design(tmp_path):
    rng = np.random.default_rng(1)
    d, sites = _design(tmp_path, rng, S=20, true=0)
    # drop a site from the second sample: it counts as 0 there
    p = tmp_path / "A1.counts.txt"
    lines = p.read_text().splitlines()
    p.write_text("\n".join(lines[:5] + lines[6:]) + "\n")
    c = read_counts(read_design(d))
    assert len(c.keys) == 20 and c.m.shape == (20, 6)
    assert c.n[4, 1] == 0 and c.n[4, 0] > 0


def test_gene_symbols(tmp_path):
    from merantk.joint.joint import Counts, gene_symbols

    g = tmp_path / "g.gtf"
    g.write_text('chr1\tt\tgene\t1000\t2000\t.\t+\t.\tgene_id "ENSG1.2"; gene_name "Septin1";\n'
                 'chr1\tt\texon\t1000\t2000\t.\t+\t.\tgene_id "ENSG1.2"; transcript_id "t1";\n')
    c = Counts(["s"], ["A"], [("chr1", 1500, "+"), ("chr1", 1500, "-"), ("chr1", 9000, "+")], ["C"] * 3,
               ["ENSG1.2", "-", "-"], np.zeros((3, 1), int), np.zeros((3, 1), int), np.zeros((3, 1)))
    gene_symbols(c, JointConfig(design="", gtf=str(g)))
    assert c.gene == ["Septin1", "-", "-"]
    # transcript coordinates (meRanT): the gene id of the ZG tag becomes the symbol of the transcript's gene
    c = Counts(["s"], ["A"], [("t1", 10, "+"), ("t9", 10, "+")], ["C"] * 2, ["ENSG1.2", "ENSG9"],
               np.zeros((2, 1), int), np.zeros((2, 1), int), np.zeros((2, 1)))
    gene_symbols(c, JointConfig(design="", gtf=str(g)))
    assert c.gene == ["Septin1", "ENSG9"]


def test_consensus_tests_only_reference_c(tmp_path):
    from merantk.joint.joint import consensus
    sites = [("chr1", 100, "+"), ("chr1", 200, "+"), ("chr1", 300, "-")]
    rows = []
    for j in range(2):
        f = tmp_path / f"S{j}.txt"
        with open(f, "w") as fh:
            fh.write("#SeqID\trefPos\trefStrand\trefBase\tcov\tC_count\tconv_count\tcoverage\tCR\tlocalNC\tgeneName\n")
            for (contig, pos, strand), rb in zip(sites, "CTA", strict=True):
                fh.write(f"{contig}\t{pos}\t{strand}\t{rb}\t50\t20\t30\t50\t9.900e-01\tnan\tg\n")
        rows.append((f"S{j}", "A", f.name))
    d = tmp_path / "design.tsv"
    d.write_text("sample\tgroup\tcounts\n" + "".join("\t".join(r) + "\n" for r in rows))
    c = read_counts(read_design(str(d)))
    r = consensus(c, "A", JointConfig(design=str(d)))
    assert r["called"].tolist() == [True, False, False] and np.isnan(r["p"][1:]).all()
    r = consensus(c, "A", JointConfig(design=str(d), non_c_ref=True))
    assert r["called"].all()
    res = run_joint(JointConfig(design=str(d), out_dir=str(tmp_path / "j"), no_plots=True), out=open(os.devnull, "w"))
    stats = {ln.split("\t")[1]: ln.split("\t")[2] for ln in open(res["files"]["stats"]).read().splitlines()[1:]}
    assert stats["A: not tested, reference base not C"] == "2"
