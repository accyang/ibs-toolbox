"""Tests of the Python version of the toolbox.

    python -I tests/test_ibs.py                 the cases shared with the MATLAB version and a few properties
    python -I tests/test_ibs.py EXAMPLE_FOLDER  also the outputs of the original toolbox (File Exchange 46691, v1.2.0)
                                                on its own examples (reference/reference_fex120.mat; needs scipy)

The stored outputs of the original toolbox were made on a computer whose system encoding is Big5. Elsewhere the
example files that are not UTF-8 are read differently, and those comparisons are expected to differ.
The exit status is 0 if every check passes.
"""
import contextlib
import hashlib
import io
import json
import math
import os
import shutil
import sys
import tempfile
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "python"))
import ibs  # noqa: E402

TOL = 1e-12
state = {"pass": 0, "fail": 0, "worst": 0.0, "skip": 0, "noplot": 0}


def check(label, ok, diff=None):
    if diff is not None:
        state["worst"] = max(state["worst"], diff)
    state["pass" if ok else "fail"] += 1
    if not ok:
        print("  FAILED:", label)


def near(a, b):
    a, b = np.atleast_1d(np.asarray(a, float)).ravel(), np.atleast_1d(np.asarray(b, float)).ravel()
    if a.shape != b.shape:
        return False, float("inf")
    d = float(np.max(np.abs(a - b))) if a.size else 0.0
    return d <= TOL, d


def sha(s):
    return hashlib.sha256(s.encode("utf-16-le", "surrogatepass")).hexdigest()


def units(s):
    """UTF-16 code units of a string, or of every string of a list. The toolbox counts symbols in these units, as
    MATLAB does, and reading JSON joins two units of a pair into one character: both sides are compared as units."""
    if isinstance(s, str):
        return s.encode("utf-16-le", "surrogatepass")
    return [units(x) for x in s]


def table_equal(w, e):
    ok, d = near(w.prob, e["prob"])
    return units(w.words) == units(e["words"]) and ok and w.rank.tolist() == e["rank"], d


def one_case(c, label, tmp, bmp):
    fn = c["fn"]
    if c.get("seed") is not None:
        ibs.rng(c["seed"])
    if fn == "binmapping":
        check(label, ibs.binmapping(c["signal"]) == c["expected"])
    elif fn == "wrf":
        check(label, *table_equal(ibs.wrf(c["seq"], c["m"], c["random_rank"]), c["expected"]))
    elif fn == "ibs_symbolicseq":
        if c["expected"] == "error":
            try:
                ibs.ibs_symbolicseq(c["a"], c["b"], c["m"], c["random_rank"])
                check(label, False)
            except ValueError:
                check(label, True)
        else:
            check(label, *near(ibs.ibs_symbolicseq(c["a"], c["b"], c["m"], c["random_rank"]), c["expected"]))
    elif fn == "ibs_numeric":
        check(label, *near(ibs.ibs(np.array(c["wrf1"]), np.array(c["wrf2"])), c["expected"]))
    elif fn == "shuffle":
        s = ibs.shuffle(c["x"], c["c"])
        check(label, s.tolist() == c["expected"] if c["kind"] == "numeric" else units(s) == units(c["expected"]))
    elif fn == "lang_type":
        check(label, ibs.lang_type(c["text"]) == c["expected"])
    elif fn == "text_preprocessing":
        check(label, units(ibs.text_preprocessing(c["text"], c["lang_id"])) == units(c["expected"]))
    elif fn == "text_preprocessing_bmp":
        out = ibs.text_preprocessing(bmp, c["lang_id"])
        check(label, len(out) == c["expected_n"] and sha("\n".join(out) if isinstance(out, list) else out) == c["expected_sha"])
    elif fn == "checkfiletype":
        check(label, ibs.checkfiletype(os.path.join(tmp, c["file"])) == c["expected"])
    elif fn == "readsignal":
        seq, lang = ibs.readsignal(os.path.join(tmp, c["file"]), c["type"], c["encoding"])
        check(label, units(seq) == units(c["expected"]) and lang == c["expected_lang"])
    elif fn == "ibs_distancematrix":
        call = lambda: ibs.ibs_distancematrix(os.path.join(tmp, *c["pattern"].split("/")), c["type"],  # noqa: E731
                                              c["lengthlimit"], c["m"], c["random_rank"], verbose=False)
        if c["expected"] == "error":
            try:
                call()
                check(label + " " + c["pattern"], False)
            except ValueError:
                check(label + " " + c["pattern"], True)
        else:
            dm, sname = call()
            ok, d = near(dm, c["expected"])
            check(label + " " + c["pattern"], ok and sname == c["expected_sname"], d)
    elif fn == "nonrandomness":
        nr, sname = ibs.nonrandomness(os.path.join(tmp, *c["pattern"].split("/")), c["type"], c["m"], c["ensemble"], verbose=False)
        ok, d = near(nr, c["expected"])
        check(label + " " + c["pattern"], ok and sname == c["expected_sname"], d)
    elif fn == "wrf2csv":
        csv = os.path.join(tmp, "w.csv")
        ibs.wrf2csv(csv, ibs.wrf(c["seq"], c["m"], 0))
        check(label, open(csv, encoding="utf-8", newline="").read() == c["expected"])
    elif fn in ("plot", "plot_numeric"):
        try:
            import matplotlib
        except ImportError:
            state["noplot"] += 1
            return
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        if fn == "plot":
            wa, wb = ibs.wrf(c["a"], c["m"]), ibs.wrf(c["b"], c["m"])
        else:
            wa, wb = np.array(c["wrf1"]), np.array(c["wrf2"])
        fig = plt.figure()
        try:
            sw, r1, r2 = ibs.plot_rankcomparisonmap(wa, wb, c["maxrank"], c["labels"])
            texts = ["%s|%d|%d" % (t.get_text().replace(chr(92) + "$", "$"), t.get_position()[0], t.get_position()[1])
                     for t in plt.gca().texts]
        finally:
            plt.close(fig)
        same_words = units(sw) == units(c["expected_sw"]) if fn == "plot" else list(sw) == c["expected_sw"]
        check(label, same_words and r1.tolist() == c["expected_r1"] and r2.tolist() == c["expected_r2"]
              and units(ibs._sort_words(texts)) == units(c["expected_texts"]))
    elif fn == "printed":
        pattern, buffer = os.path.join(tmp, *c["pattern"].split("/")), io.StringIO()
        with contextlib.redirect_stdout(buffer):
            if c["call"] == "ibs_distancematrix":
                ibs.ibs_distancematrix(pattern, c["type"], c["lengthlimit"], c["m"], c["random_rank"])
            else:
                ibs.nonrandomness(pattern, c["type"], c["m"], c["ensemble"])
        check(f"{label} {c['call']} {c['pattern']}", buffer.getvalue() == c["expected"])
    else:
        check(label + " (unknown case)", False)


def shared_cases():
    with open(os.path.join(HERE, "reference", "cross_vectors.json"), encoding="ascii") as fh:
        J = json.load(fh)
    tmp = tempfile.mkdtemp(prefix="ibs_test_")
    try:
        for f in J["files"]:
            path = os.path.join(tmp, *f["name"].split("/"))
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with open(path, "wb") as fh:
                fh.write(bytes(f["bytes"]))
        bmp = "".join(chr(c) for c in list(range(1, 0xD800)) + list(range(0xE000, 0x10000)))
        for k, c in enumerate(J["cases"], 1):
            if c.get("platform") == "windows" and os.name != "nt":
                state["skip"] += 1
                continue
            try:
                one_case(c, f"case {k} {c['fn']}", tmp, bmp)
            except Exception as err:    # a case that raises is a failed check
                check(f"case {k} {c['fn']} raised {type(err).__name__}: {err}", False)
    finally:
        shutil.rmtree(tmp)


def properties():
    a = ["A", "A", "A", "B", "B", "C"]
    b = ["B", "B", "B", "A", "C", "C"]
    h = lambda p: -p * math.log(p)  # noqa: E731
    f = {"A": h(1 / 2) + h(1 / 6), "B": h(1 / 3) + h(1 / 2), "C": h(1 / 6) + h(1 / 3)}
    by_hand = (2 * f["A"] + 1 * f["B"] + 1 * f["C"]) / sum(f.values()) / 3
    check("a distance worked out by hand", *near(ibs.ibs_symbolicseq(a, b, 1), by_hand))
    gen = np.random.default_rng(7)
    x = "".join(gen.choice(list("01"), 600).tolist())
    y = "".join(gen.choice(list("01"), 500, p=[0.65, 0.35]).tolist())
    for m in (1, 4, 8):
        w1, w2 = ibs.wrf(x, m), ibs.wrf(y, m)
        check(f"symmetry, m {m}", ibs.ibs(w1, w2) == ibs.ibs(w2, w1))
        check(f"zero distance to itself, m {m}", ibs.ibs(w1, w1) == 0.0)
        check(f"ranks are 1..n, m {m}", sorted(w1.rank.tolist()) == list(range(1, len(w1) + 1)))
        check(f"probabilities sum to 1, m {m}", *near(w1.prob.sum(), 1.0))
    t = gen.choice(["THE", "OF", "AND", "TO", "A"], 300).tolist()
    check("word order does not matter for m = 1", list(ibs.wrf(t, 1)) == list(ibs.wrf(t[::-1], 1)))
    check("None keeps the default", ibs.ibs_symbolicseq(x, y, 8, None) == ibs.ibs_symbolicseq(x, y, 8)
          and list(ibs.wrf(x, 4, None)) == list(ibs.wrf(x, 4)))
    ibs.rng(12)
    d1 = ibs.ibs_symbolicseq(x, y, 8, 5)
    ibs.rng(12)
    check("the same seed gives the same result", ibs.ibs_symbolicseq(x, y, 8, 5) == d1)
    check("a seed can be passed to the call", ibs.ibs_symbolicseq(x, y, 8, 5, rng=12) == d1)
    ibs.rng(0)
    first = ibs._STREAM.random_sample()
    check("seed 0 is MATLAB's default stream", *near(first, 0.81472368639317894))
    ibs.rng(1)
    check("seed 1 gives MATLAB's first number", *near(ibs._STREAM.random_sample(), 0.417022004702574))
    ibs.rng(7)
    check("randperm as in MATLAB", (ibs._randperm(10, ibs._STREAM) + 1).tolist() == [8, 1, 9, 3, 10, 7, 6, 4, 2, 5])
    probe = bytes([65, 136, 116, 101, 45, 133, 45, 251, 225, 67, 164, 64, 68, 198, 161, 69, 249, 214, 70, 128, 71, 255, 72, 154, 160, 103, 164])
    expected = [65, 62263, 101, 45, 65533, 45, 57628, 67, 19968, 68, 63153, 69, 30849, 70, 128, 71, 63736, 72, 65533, 103, 65533]
    check("Big5 bytes without a character are read as MATLAB reads them", [ord(ch) for ch in ibs._decode(probe, "Big5")] == expected)
    halves = ([55357], [56832], [55357, 56832], [97, 55357, 98], [56832, 55357], [55357, 55357, 56832])
    written = ("EFBFBD", "EFBFBD", "F09F9880", "61EFBFBD62", "EFBFBDEFBFBD", "EFBFBDF09F9880")
    check("half a surrogate pair is written as MATLAB writes it",
          [ibs._paired("".join(map(chr, h))).encode("utf-8").hex().upper() for h in halves] == list(written))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        try:
            ibs._decode(b"caf\xe9", "auto", "x.txt")
            check("a file that is not UTF-8 gives a warning", False)
        except UserWarning:
            check("a file that is not UTF-8 gives a warning", True)


def original_toolbox(ex):
    from scipy.io import loadmat
    R = loadmat(os.path.join(HERE, "reference", "reference_fex120.mat"), squeeze_me=True)
    strs = lambda v: [str(s) for s in np.atleast_1d(v)]  # noqa: E731
    ints = lambda v: np.atleast_1d(v).astype(int).tolist()  # noqa: E731
    for key, folder, pat in (("heartrate", "heartrate", "*.txt"), ("x16texts", "16 texts demo", "*.txt"), ("ctext", "ctext", "*.txt"),
                             ("etext", "etext", "*.txt"), ("mtDNA", "mtDNA", "*.fasta")):
        pattern = os.path.join(ex, folder, pat)
        dm, sname = ibs.ibs_distancematrix(pattern, verbose=False)
        check(f"{folder}: distance matrix, defaults", *near(dm, R[f"dm_{key}"]))
        check(f"{folder}: names", sname == strs(R[f"sname_{key}"]))
        files = ibs._dir(pattern)
        typ = [ibs.checkfiletype(f) for f in files]
        seqs = [ibs.readsignal(f, t) for f, t in zip(files, typ)]
        check(f"{folder}: file types", typ == ints(R[f"type_{key}"]))
        check(f"{folder}: language types", [s[1] for s in seqs] == ints(R[f"lang_{key}"]))
        check(f"{folder}: numbers of symbols", [len(s[0]) for s in seqs] == ints(R[f"nsym_{key}"]))
        check(f"{folder}: symbolic sequences", [sha("\n".join(s[0]) if isinstance(s[0], list) else s[0]) for s in seqs] == strs(R[f"seqhash_{key}"]))
        if typ[0] == 1:
            check(f"{folder}: decoded texts", [sha(ibs._readtext(f)) for f in files] == strs(R[f"rawhash_{key}"]))
    H = os.path.join(ex, "heartrate", "*.txt")
    check("heartrate m=6", *near(ibs.ibs_distancematrix(H, 0, 0, 6, 0, verbose=False)[0], R["dm_heartrate_m6"]))
    check("heartrate lengthlimit 3000", *near(ibs.ibs_distancematrix(H, 0, 3000, 8, 0, verbose=False)[0], R["dm_heartrate_len3000"]))
    ibs.rng(123)
    check("heartrate m=10, 3 random ranks", *near(ibs.ibs_distancematrix(H, 0, 0, 10, 3, verbose=False)[0], R["dm_heartrate_m10_rr3"]))
    s1, _ = ibs.readsignal(os.path.join(ex, "heartrate", "Y01_NN.txt"))
    s2, _ = ibs.readsignal(os.path.join(ex, "heartrate", "CHF01_NN.txt"))
    for tag, s in (("Y01", s1), ("CHF01", s2)):
        w = ibs.wrf(s, 8, 0)
        check(f"wrf {tag} m=8", w.words == strs(R[f"wrf_{tag}_m8_words"]) and near(w.prob, R[f"wrf_{tag}_m8_p"])[0]
              and w.rank.tolist() == ints(R[f"wrf_{tag}_m8_rank"]))
    check("ibs Y01-CHF01 m=6", *near(ibs.ibs(ibs.wrf(s1, 6), ibs.wrf(s2, 6)), R["d_Y01_CHF01_m6"]))
    check("ibs Y01-CHF01 m=8", *near(ibs.ibs(ibs.wrf(s1, 8), ibs.wrf(s2, 8)), R["d_Y01_CHF01_m8"]))
    ibs.rng(5)
    w = ibs.wrf(s1, 10, 1)
    check("wrf Y01 m=10 random ranks", w.words == strs(R["wrf_Y01_m10_rr_words"]) and w.rank.tolist() == ints(R["wrf_Y01_m10_rr_rank"]))
    ibs.rng(77)
    check("ibs_symbolicseq m=10, 7 random", *near(ibs.ibs_symbolicseq(s1, s2, 10, 7), R["d_Y01_CHF01_m10_rr7"]))
    ibs.rng(99)
    check("nonrandomness heartrate", *near(ibs.nonrandomness(H, 0, 8, 10, verbose=False)[0], R["nr_heartrate_m8_e10"]))
    csv = os.path.join(tempfile.gettempdir(), "ibs_test_wrf.csv")
    ibs.wrf2csv(csv, ibs.wrf(s1, 8))
    check("wrf2csv Y01 m=8", open(csv, encoding="utf-8", newline="").read() == str(R["csv_Y01_m8"]))
    os.remove(csv)
    E = os.path.join(ex, "etext")
    tok, lang = ibs.readsignal(os.path.join(E, "Macbeth.txt"))
    check("Macbeth words", (len(tok), lang, tok[:40]) == (int(R["macbeth_ntok"]), int(R["macbeth_lang"]), strs(R["macbeth_head"])))
    w = ibs.wrf(tok, 1)
    check("wrf Macbeth", w.words == strs(R["wrf_macbeth_words"]) and near(w.prob, R["wrf_macbeth_p"])[0] and w.rank.tolist() == ints(R["wrf_macbeth_rank"]))
    check("etext m=2, lengthlimit 15000", *near(ibs.ibs_distancematrix(os.path.join(E, "*.txt"), 1, 15000, 2, 0, verbose=False)[0], R["dm_etext_m2_len15000"]))
    ibs.rng(31)
    check("etext lengthlimit 5000, 4 random", *near(ibs.ibs_distancematrix(os.path.join(E, "*.txt"), 1, 5000, 1, 4, verbose=False)[0], R["dm_etext_len5000_rr4"]))
    C = os.path.join(ex, "ctext")
    seq, lang = ibs.readsignal(os.path.join(C, "Seg1-10.txt"))
    check("Seg1-10 characters", (len(seq), lang, [ord(ch) for ch in seq[:40]]) == (int(R["seg1_nsym"]), int(R["seg1_lang"]), ints(R["seg1_head"])))
    w = ibs.wrf(seq, 1)
    check("wrf Seg1-10", w.words == strs(R["wrf_seg1_words"]) and w.rank.tolist() == ints(R["wrf_seg1_rank"]))
    check("ctext m=2, lengthlimit 20000", *near(ibs.ibs_distancematrix(os.path.join(C, "*.txt"), 1, 20000, 2, 0, verbose=False)[0], R["dm_ctext_m2_len20000"]))
    ibs.rng(3)
    check("nonrandomness Seg1-10", *near(ibs.nonrandomness(os.path.join(C, "Seg1-10.txt"), 1, 2, 3, verbose=False)[0], R["nr_ctext_seg1_m2_e3"]))
    D = os.path.join(ex, "mtDNA")
    seq, _ = ibs.readsignal(os.path.join(D, "Human.fasta"))
    check("Human.fasta", (len(seq), seq[:60]) == (int(R["human_nsym"]), str(R["human_head"])))
    w = ibs.wrf(seq, 3)
    check("wrf Human m=3", w.words == strs(R["wrf_human_m3_words"]) and w.rank.tolist() == ints(R["wrf_human_m3_rank"]))
    check("mtDNA m=5", *near(ibs.ibs_distancematrix(os.path.join(D, "*.fasta"), 2, 0, 5, 0, verbose=False)[0], R["dm_mtDNA_m5"]))
    ibs.rng(11)
    check("nonrandomness mtDNA", *near(ibs.nonrandomness(os.path.join(D, "*.fasta"), 2, 3, 5, verbose=False)[0], R["nr_mtDNA_m3_e5"]))


def main() -> int:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    parts = [("shared cases", shared_cases), ("properties", properties)]
    if len(sys.argv) > 1:
        parts.append(("original toolbox (File Exchange v1.2.0) outputs", lambda: original_toolbox(sys.argv[1])))
    for name, part in parts:
        before = dict(state)
        state["worst"] = 0.0
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            part()
        print(f"{name}: {state['pass'] - before['pass']} passed, {state['fail'] - before['fail']} failed; "
              f"largest numerical difference {state['worst']:.2e}")
    if state["noplot"]:
        print(f"{state['noplot']} cases of the rank map were not run: matplotlib is not installed")
    if state["skip"]:
        print(f"{state['skip']} cases for Windows were not run on this system")
    print(f"{state['pass']} of {state['pass'] + state['fail']} checks passed")
    return 1 if state["fail"] else 0


if __name__ == "__main__":
    sys.exit(main())
