"""Test cases shared by the two versions (tests/reference/cross_vectors.json).

The answers are computed here with the Python version; tests/test_ibs.m checks that the MATLAB version returns the
same, and tests/test_ibs.py that the Python version still does. Inputs are fixed (their own random generator, seed
20261225); the toolbox's random stream is seeded per case (rng in MATLAB, ibs.rng in Python).

The cases marked platform "windows" (which file names a search term matches) are made only when this script runs on
Windows, and the tests run them only there.

Usage: python -I tests/make_cross_vectors.py
"""
import json
import os
import shutil
import sys
import tempfile
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "python"))
import ibs  # noqa: E402

gen = np.random.default_rng(20261225)
cases = []


def add(fn, **kw):
    cases.append({"fn": fn, **kw})


def table(w):
    return {"words": w.words, "prob": w.prob.tolist(), "rank": w.rank.tolist()}


def u(*codes):
    return "".join(chr(c) for c in codes)


# ---- binmapping
for x in ([1, 2, 2, 1, 3, 3, 0], [5], [1.5, -2, 1e3, 1e3, 7], gen.integers(0, 5, 200).tolist(),
          gen.normal(size=60).round(3).tolist()):
    add("binmapping", signal=x, expected=ibs.binmapping(x))

# ---- sequences
cjk = u(0x5929, 0x5730, 0x7384, 0x9EC3, 0x5B87, 0x5B99, 0x6D2A, 0x8352, 0x65E5, 0x6708, 0x76C8, 0x6603, 0x5929, 0x5730,
        0x65E5, 0x6708, 0x5929, 0x7384)
seqs = {
    "binary": "".join(gen.choice(list("01"), 400).tolist()),
    "binary_b": "".join(gen.choice(list("01"), 350, p=[0.7, 0.3]).tolist()),
    "dna": "".join(gen.choice(list("ACGT"), 300).tolist()),
    "dna_b": "".join(gen.choice(list("ACGT"), 280, p=[0.4, 0.1, 0.1, 0.4]).tolist()),
    "cjk": cjk * 3 + cjk[::-1],
    "cjk_b": cjk[3:] * 2 + cjk[:7],
    "astral": "a" + u(0x1F600) + "b" + u(0x1F600) + "a" + u(0x20000) + "b" + u(0xFF01) + u(0xE000) + "ab",
    "tokens": ["THE", "CAT", "SAT", "ON", "THE", "MAT", "THE", "END", "A", u(0xC9), u(0xC9) + "COLE", "Z", "AB", "A"],
    "tokens_b": ["A", "CAT", "AND", "THE", "DOG", "SAT", "ON", "A", "MAT", u(0xC9), "THE", "THE"],
}
vocab = ["THE", "OF", "AND", "TO", "A", "IN", "THAT", "IS", "WAS", "HE", "FOR", "IT", "WITH", "AS", "HIS", u(0xC9) + "T" + u(0xC9),
         "STRA" + u(0xDF) + "E", "Z" + u(0x1F600), "AB", "ABC"]
seqs["tokens_long"] = gen.choice(vocab, 500, p=np.arange(len(vocab), 0, -1) / np.arange(len(vocab), 0, -1).sum()).tolist()
seqs["tokens_long_b"] = gen.choice(vocab[::-1], 450).tolist()
for name, seq in seqs.items():
    for m in ((1, 2, 3, 5, 8) if name.startswith("binary") else (1, 2, 3)):
        add("wrf", name=name, seq=seq, m=m, random_rank=0, expected=table(ibs.wrf(seq, m, 0)))
for k, (name, m) in enumerate((("binary", 8), ("dna", 3), ("tokens_long", 1), ("tokens_long", 2), ("cjk", 1))):
    ibs.rng(100 + k)
    add("wrf", name=name, seq=seqs[name], m=m, random_rank=1, seed=100 + k, expected=table(ibs.wrf(seqs[name], m, 1)))

# ---- ibs and ibs_symbolicseq
pairs = (("binary", "binary_b", (1, 3, 8)), ("dna", "dna_b", (1, 3, 4)), ("cjk", "cjk_b", (1, 2)),
         ("tokens", "tokens_b", (1, 2)), ("tokens_long", "tokens_long_b", (1, 2, 3)))
for a, b, ms in pairs:
    for m in ms:
        add("ibs_symbolicseq", a=seqs[a], b=seqs[b], m=m, random_rank=0, expected=ibs.ibs_symbolicseq(seqs[a], seqs[b], m, 0))
for k, (a, b, m, K) in enumerate((("binary", "binary_b", 8, 4), ("tokens_long", "tokens_long_b", 1, 3), ("dna", "dna_b", 4, 2))):
    ibs.rng(200 + k)
    add("ibs_symbolicseq", a=seqs[a], b=seqs[b], m=m, random_rank=K, seed=200 + k,
        expected=ibs.ibs_symbolicseq(seqs[a], seqs[b], m, K))
small = ((["X", "Y", "Y", "Q"], ["Y", "R", "S"], "one shared word"), (["X", "Y", "Y", "Q", "X", "X"], ["Y", "X", "S"], "two shared words"),
         ("ABAB", "ABBA", "strings, m 1"))
for a, b, label in small:
    add("ibs_symbolicseq", a=a, b=b, m=1, random_rank=0, label=label, expected=ibs.ibs_symbolicseq(a, b, 1, 0))
add("ibs_symbolicseq", a=["X", "Y"], b=["P", "Q"], m=1, random_rank=0, label="no shared word", expected="error")
t1 = np.array([[1, 0.5, 1], [2, 0.3, 2], [3, 0.2, 3], [7, 0.0, 4]])
t2 = np.array([[2, 0.6, 1], [3, 0.3, 2], [4, 0.1, 3], [7, 0.0, 4]])
add("ibs_numeric", wrf1=t1.tolist(), wrf2=t2.tolist(), expected=ibs.ibs(t1, t2))

# ---- shuffle
x = gen.integers(0, 100, 12).tolist()
ibs.rng(301); add("shuffle", x=x, c=3, seed=301, kind="numeric", expected=ibs.shuffle(x, 3).tolist())
ibs.rng(302); add("shuffle", x="ABCDEFGHIJ", c=2, seed=302, kind="char", expected=ibs.shuffle("ABCDEFGHIJ", 2))
ibs.rng(303); add("shuffle", x=seqs["tokens"], c=2, seed=303, kind="cell", expected=ibs.shuffle(seqs["tokens"], 2))

# ---- language type and text preprocessing
texts = {
    "english": "Hello, World! It's 2026: the caf" + u(0xE9) + " in Stra" + u(0xDF) + "e -- na" + u(0xEF) + "ve " + u(0xFF) + " x_y\tz\r\nEnd.",
    "chinese": u(0x7B2C, 0x4E00, 0x56DE, 0x3000, 0x7504, 0x58EB, 0x96B1) + ", abc 123 " + u(0x5922, 0x5E7B, 0x8B58, 0x901A, 0x9748, 0x3002),
    "greek": u(0x391, 0x3B2, 0x3B3) + " abc " + u(0x416, 0x436) + " " + u(0x1F80) + " " + u(0x253) + u(0x23F) + u(0x131) + u(0x17F) + u(0xB5),
    "punctuation": ",.;! 123 --",
    "astral": "ab" + u(0x1F600) + "cd " + u(0x20000) + u(0x4E2D) + " ef",
}
for name, text in texts.items():
    add("lang_type", name=name, text=text, expected=ibs.lang_type(text))
    for lang in (0, 1, 3):
        add("text_preprocessing", name=name, text=text, lang_id=lang, expected=ibs.text_preprocessing(text, lang))
bmp = "".join(chr(c) for c in list(range(1, 0xD800)) + list(range(0xE000, 0x10000)))
tok = ibs.text_preprocessing(bmp, 0)
import hashlib  # noqa: E402


def sha(s):
    return hashlib.sha256(s.encode("utf-16-le", "surrogatepass")).hexdigest()


add("text_preprocessing_bmp", lang_id=0, expected_n=len(tok), expected_sha=sha("\n".join(tok)))
for lang in (1, 3):
    out = ibs.text_preprocessing(bmp, lang)
    add("text_preprocessing_bmp", lang_id=lang, expected_n=len(out), expected_sha=sha(out))

# ---- files
tmp = tempfile.mkdtemp(prefix="ibs_cross_")
files = {}


def put(name, data):
    files[name] = list(data)
    path = os.path.join(tmp, *name.split("/"))
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as fh:
        fh.write(bytes(data))
    return path


def series(n, lo=600, hi=1000, sep="\n"):
    return (sep.join(str(v) for v in gen.integers(lo, hi, n).tolist()) + sep).encode("ascii")


en = "The quick brown fox -- it's na" + u(0xEF) + "ve! Caf" + u(0xE9) + " d" + u(0xE9) + "j" + u(0xE0) + " vu; the fox, the DOG.\r\nSecond line: the end?\r\n"
zh = u(0x7B2C, 0x4E00, 0x56DE, 0x3000, 0x7504, 0x58EB, 0x96B1, 0x5922, 0x5E7B, 0x8B58, 0x901A, 0x9748, 0xFF0C, 0x8CC8, 0x96E8, 0x6751) + "\r\n" + cjk * 2 + "\r\n"
big5 = zh.encode("cp950") + bytes([0x41, 0xFB, 0xE1, 0x42, 0xC6, 0xA1, 0x43, 0x88, 0x74, 0x85, 0x2D, 0x9A, 0xA0, 0x67, 0xF9, 0xD6, 0x80, 0xFF, 0xA4, 0x40, 0xA4])
single = {
    "s_lf.txt": series(120), "s_crlf.txt": series(90, sep="\r\n"),
    "s_float.txt": b"0.812\r\n8.25e-1\n.79\n1D0\n0.8\n0.801\n0.8\n-0.5\n+0.9\n",
    "s_two_columns.txt": b"% time, value\n1, 880\n2, 875\n3; 890\n4\t890\n5 860\n6,900\n",
    "t_utf8.txt": en.encode("utf-8"), "t_utf8_bom.txt": b"\xef\xbb\xbf" + en.encode("utf-8"),
    "t_utf16le.txt": b"\xff\xfe" + zh.encode("utf-16-le"), "t_utf16be.txt": b"\xfe\xff" + zh.encode("utf-16-be"),
    "t_tab_first_line.txt": b"word\tanother word\nmore words here\n",
    "t_blank_lines_first.txt": b"\r\n\r\n  \r\n12 monkeys\r\n",
    "g_seq.fa": b"junk before\n>head one\nACgt\n  TT aa \n\nGGGG\n>second\nCC\n",
    "g_seq.txt": b">only one\r\nACGTTGCA\r\nNNACGT\r\n",
    "b_binary.dat": bytes([0, 1, 2, 65, 66, 10, 67]), "b_empty.txt": b"",
}
for name, data in single.items():
    path = put(name, data)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        typ = ibs.checkfiletype(path)
        add("checkfiletype", file=name, expected=typ)
        if typ != 9:
            seq, lang = ibs.readsignal(path)
            add("readsignal", file=name, type=None, encoding="auto", expected=seq, expected_lang=lang)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for name, typ, enc in (("s_two_columns.txt", 0, "auto"), ("t_utf8.txt", 3, "auto"), ("g_seq.txt", 2, "auto"),
                           ("t_utf16le.txt", 1, "UTF-16LE"), ("t_utf8_bom.txt", 1, "UTF-8")):
        seq, lang = ibs.readsignal(os.path.join(tmp, name), typ, enc)
        add("readsignal", file=name, type=typ, encoding=enc, expected=seq, expected_lang=lang)
    for name, data, enc in (("e_big5.txt", big5, "Big5"), ("e_cp950.txt", big5, "cp950"), ("e_1252.txt", bytes(range(32, 256)) + b" abc", "windows-1252"),
                            ("e_latin1.txt", bytes(range(32, 256)) + b" abc", "ISO-8859-1")):
        path = put(name, data)
        for typ in (1, 3):
            seq, lang = ibs.readsignal(path, typ, enc)
            add("readsignal", file=name, type=typ, encoding=enc, expected=seq, expected_lang=lang)

# ---- sets of files: distance matrix and non-randomness
for name in ("b.txt", "A.txt", "a_b.txt", "ab.txt", "Z.txt"):
    put("set1/" + name, series(300, 0, 6))
words = ["the", "of", "and", "a", "to", "in", "is", "you", "that", "it", "he", "was", "for", "on", "are", "caf" + u(0xE9)]
for k, name in enumerate(("one.txt", "two.txt", "three.txt", "four.txt")):
    w = gen.choice(words, 400, p=np.roll(np.arange(len(words), 0, -1), k) / np.arange(len(words), 0, -1).sum()).tolist()
    put("set2/" + name, (" ".join(w) + ".\n").encode("utf-8"))
for k, name in enumerate(("x.fasta", "y.fasta", "z.fasta")):
    s = "".join(gen.choice(list("ACGT"), 600, p=np.roll([0.4, 0.3, 0.2, 0.1], k)).tolist())
    put("set3/" + name, (">seq %d\n" % k + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n").encode("ascii"))
calls = (("set1/*.txt", None, 0, None, 0, None), ("set1/*.txt", 0, 0, 4, 0, None), ("set1/*.txt", 0, 100, 3, 0, None),
         ("set1/*.txt", 0, 0, 6, 3, 401), ("set1/?.txt", None, 0, 5, 0, None), ("set2/*.txt", None, 0, None, 0, None),
         ("set2/*.txt", 1, 150, 2, 0, None), ("set2/*.txt", 1, 0, 1, 2, 402), ("set3/*.fasta", None, 0, None, 0, None),
         ("set3/*.fasta", 2, 0, 5, 0, None), ("set3/*.fasta", 9, 0, 2, 0, None))
for pattern, typ, limit, m, rr, seed in calls:
    if seed is not None:
        ibs.rng(seed)
    dm, sname = ibs.ibs_distancematrix(os.path.join(tmp, *pattern.split("/")), typ, limit, m, rr, verbose=False)
    add("ibs_distancematrix", pattern=pattern, type=typ, lengthlimit=limit, m=m, random_rank=rr, seed=seed,
        expected=dm.tolist(), expected_sname=sname)
for pattern, typ, m, ens, seed in (("set1/*.txt", 0, 4, 5, 501), ("set1/*.txt", None, None, 3, 502), ("set3/*.fasta", 2, 3, 4, 503),
                                   ("set2/*.txt", 1, 2, 3, 504)):
    ibs.rng(seed)
    nr, sname = ibs.nonrandomness(os.path.join(tmp, *pattern.split("/")), typ, m, ens, verbose=False)
    add("nonrandomness", pattern=pattern, type=typ, m=m, ensemble=ens, seed=seed, expected=nr.tolist(), expected_sname=sname)

# ---- wrf2csv
w = ibs.wrf(["A", "B", "A", cjk[0], "C", "A", "B", 'Q"R'], 1)
csv = os.path.join(tmp, "w.csv")
ibs.wrf2csv(csv, w)
add("wrf2csv", seq=["A", "B", "A", cjk[0], "C", "A", "B", 'Q"R'], m=1, expected=open(csv, encoding="utf-8", newline="").read())
w1 = ibs.wrf(["ONLY"], 1)
ibs.wrf2csv(csv, w1)
add("wrf2csv", seq=["ONLY"], m=1, expected=open(csv, encoding="utf-8", newline="").read())
# ---- added 2026-12-25, after the cases above (which keep their numbers and values)
# words outside the BMP in a CSV file: a pair is written as one character, half a pair as U+FFFD
for m in (1, 2):
    ibs.wrf2csv(csv, ibs.wrf(seqs["astral"], m))
    add("wrf2csv", seq=seqs["astral"], m=m, expected=open(csv, encoding="utf-8", newline="").read())

# search terms: a folder with square brackets, a folder as the term, text outside the BMP cut by lengthlimit
for name in ("p.txt", "q.txt", "r.txt"):
    put("set[5] x/" + name, series(120, 0, 9))
for name in ("p.d.txt", "q.txt", "r.dat"):
    put("set6.d/" + name, series(120, 0, 9))
put("set7/u1.txt", ("abc" + u(0x1F600) + "bca" * 5 + u(0x20000) + "cab").encode("utf-8"))
put("set7/u2.txt", ("cb" + u(0x1F600) + "a" + u(0x1F600) + "abcbc" * 3 + u(0x20000) + "a").encode("utf-8"))
put("set7/u3.txt", ("bca" + u(0x20000) + "abcabc" + u(0x1F600) * 2 + "cabcab").encode("utf-8"))
for name, typ in (("set7/u1.txt", 3), ("set7/u1.txt", 1), ("set7/u3.txt", 3)):
    seq, lang = ibs.readsignal(os.path.join(tmp, *name.split("/")), typ)
    add("readsignal", file=name, type=typ, encoding="auto", expected=seq, expected_lang=lang)
calls = (("set[5] x/*.txt", None, 0, 3, 0), ("set[5] x", 0, 0, 3, 0), ("set6.d", 0, 0, 3, 0), ("set6.d/*.txt", 0, 0, 3, 0),
         ("set7/*.txt", 3, 0, 1, 0), ("set7/*.txt", 3, 4, 1, 0), ("set7/*.txt", 3, 20, 2, 0), ("set7", 3, 21, 3, 0))
for pattern, typ, limit, m, rr in calls:
    dm, sname = ibs.ibs_distancematrix(os.path.join(tmp, *pattern.split("/")), typ, limit, m, rr, verbose=False)
    add("ibs_distancematrix", pattern=pattern, type=typ, lengthlimit=limit, m=m, random_rank=rr, seed=None,
        expected=dm.tolist(), expected_sname=sname)

# calls that must raise an error: a wildcard in the folder, no file, one file, lengthlimit beyond a sequence
for pattern, typ, limit, m in (("set*/b.txt", 0, 0, 3), ("set1/*.none", None, 0, None), ("set1/Z.txt", 0, 0, 3),
                               ("set1/*.txt", 0, 100000, 3), ("set7/*.txt", 3, 22, 1)):
    try:
        ibs.ibs_distancematrix(os.path.join(tmp, *pattern.split("/")), typ, limit, m, 0, verbose=False)
    except ValueError:
        add("ibs_distancematrix", pattern=pattern, type=typ, lengthlimit=limit, m=m, random_rank=0, seed=None, expected="error")
    else:
        raise SystemExit("an error was expected: " + pattern)

# which names a search term matches on Windows (the rules of MATLAB's dir there); made and run on Windows only
for name in ("a", "a.txt", "B.TXT", ".hidden.txt", "c.txtx", "noext", "e[1].txt", "ab.txt", "d.txt.bak", "a b.txt"):
    put("set4/" + name, series(40, 0, 9))
if os.name == "nt":
    terms = ("*.txt", "*.TXT", "*.*", "*", "a?.txt", "?.txt", "??.txt", "?", "a*.*", "a.*", "noext.*", "e[*.txt", "*.txt*",
             "*t", "A.TXT", "*.tx", "*.txt.*", "*b*")
    for k, name in enumerate(terms):
        ibs.rng(600 + k)
        nr, sname = ibs.nonrandomness(os.path.join(tmp, "set4", name), 0, 2, 2, verbose=False)
        add("nonrandomness", pattern="set4/" + name, type=0, m=2, ensemble=2, seed=600 + k, platform="windows",
            expected=nr.tolist(), expected_sname=sname)
    ibs.rng(650)
    nr, sname = ibs.nonrandomness(os.path.join(tmp, "set4"), 0, 2, 2, verbose=False)
    add("nonrandomness", pattern="set4", type=0, m=2, ensemble=2, seed=650, platform="windows", expected=nr.tolist(),
        expected_sname=sname)
# FASTA sequences are turned into upper case (added 2026-12-25, at the user's decision)
mixed = b">mixed case\nacgtnACGTN\n" + bytes([0xB5, 0xE9, 0xFF, 0x9A, 0xDF, 0x41]) + b"\nryRY\n"
put("g_lower.fasta", mixed)
for typ in (2, None):
    seq, lang = ibs.readsignal(os.path.join(tmp, "g_lower.fasta"), typ)
    add("readsignal", file="g_lower.fasta", type=typ, encoding="auto", expected=seq, expected_lang=lang)
strand = "".join(gen.choice(list("ACGT"), 400).tolist())
other = "".join(gen.choice(list("ACGT"), 400, p=[0.1, 0.4, 0.4, 0.1]).tolist())
put("set8/low.fasta", (">lower\n" + strand.lower() + "\n").encode("ascii"))
put("set8/up.fasta", (">upper\n" + strand + "\n").encode("ascii"))
put("set8/other.fasta", (">other\n" + other[:200] + other[200:].lower() + "\n").encode("ascii"))
dm, sname = ibs.ibs_distancematrix(os.path.join(tmp, "set8", "*.fasta"), 2, 0, 3, 0, verbose=False)
assert dm[sname.index("low"), sname.index("up")] == 0 and dm.max() > 0
add("ibs_distancematrix", pattern="set8/*.fasta", type=2, lengthlimit=0, m=3, random_rank=0, seed=None,
    expected=dm.tolist(), expected_sname=sname)
ibs.rng(801)
nr, sname = ibs.nonrandomness(os.path.join(tmp, "set8", "*.fasta"), 2, 3, 3, verbose=False)
add("nonrandomness", pattern="set8/*.fasta", type=2, m=3, ensemble=3, seed=801, expected=nr.tolist(), expected_sname=sname)

# what the two set functions print (settings and progress)
import contextlib  # noqa: E402
import io  # noqa: E402


def printed(call):
    buffer = io.StringIO()
    with contextlib.redirect_stdout(buffer):
        call()
    return buffer.getvalue()


for pattern, typ, limit, m, rr, seed in (("set1/*.txt", None, 0, None, 0, None), ("set2/*.txt", 1, 0, 2, 3, 701),
                                         ("set3/*.fasta", 9, 0, 2, 0, None), ("set[5] x", 0, 50, 3, 1, 705)):
    if seed is not None:
        ibs.rng(seed)
    full = os.path.join(tmp, *pattern.split("/"))
    add("printed", call="ibs_distancematrix", pattern=pattern, type=typ, lengthlimit=limit, m=m, random_rank=rr, seed=seed,
        expected=printed(lambda: ibs.ibs_distancematrix(full, typ, limit, m, rr)))
for pattern, typ, m, ens, seed in (("set1/*.txt", 0, 4, 2, 702), ("set3/*.fasta", None, None, 2, 703), ("set1/*.tx", 0, 2, 2, 704),
                                   ("set2/*.txt", None, None, 1, 706)):
    ibs.rng(seed)
    full = os.path.join(tmp, *pattern.split("/"))
    add("printed", call="nonrandomness", pattern=pattern, type=typ, m=m, ensemble=ens, seed=seed,
        expected=printed(lambda: ibs.nonrandomness(full, typ, m, ens)))
# the rank comparison map: the shared words, their ranks, and the words written on the map
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def drawn(wa, wb, maxrank, labels):
    fig = plt.figure()
    sw, r1, r2 = ibs.plot_rankcomparisonmap(wa, wb, maxrank, labels)
    texts = ["%s|%d|%d" % (t.get_text().replace(chr(92) + "$", "$"), t.get_position()[0], t.get_position()[1]) for t in plt.gca().texts]
    plt.close(fig)
    return {"expected_sw": sw, "expected_r1": r1.tolist(), "expected_r2": r2.tolist(), "expected_texts": ibs._sort_words(texts)}


for a, b, m, maxrank, labels in (("tokens_long", "tokens_long_b", 1, 0, 1), ("tokens_long", "tokens_long_b", 1, 10, 1),
                                 ("tokens_long", "tokens_long_b", 2, 0, 0), ("cjk", "cjk_b", 1, 0, None),
                                 ("binary", "binary_b", 4, 8, 1), ("dna", "dna_b", 2, 0, 1)):
    add("plot", a=seqs[a], b=seqs[b], m=m, maxrank=maxrank, labels=labels,
        **drawn(ibs.wrf(seqs[a], m), ibs.wrf(seqs[b], m), maxrank, labels))
add("plot_numeric", wrf1=t1.tolist(), wrf2=t2.tolist(), maxrank=0, labels=1, **drawn(t1, t2, 0, 1))
shutil.rmtree(tmp)

out = os.path.join(HERE, "reference", "cross_vectors.json")
with open(out, "w", encoding="ascii", newline="\n") as fh:
    json.dump({"made_by": "tests/make_cross_vectors.py", "ibs_version": ibs.__version__,
               "files": [{"name": k, "bytes": v} for k, v in files.items()], "cases": cases}, fh,
              ensure_ascii=True, allow_nan=False)
kinds = {}
for c in cases:
    kinds[c["fn"]] = kinds.get(c["fn"], 0) + 1
print(f"{len(cases)} cases, {len(files)} files, {os.path.getsize(out) / 1024:.0f} KB:", kinds)
