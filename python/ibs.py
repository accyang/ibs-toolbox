"""Information-based similarity (IBS) toolbox, Python version.

A port of the MATLAB "Information-based Similarity Toolbox" by Albert C. Yang (MATLAB Central File Exchange 46691,
version 1.2.0, 22 May 2014). Function names, argument order, defaults and numerical results follow that toolbox, and
the MATLAB version of this release (../matlab) gives the same numbers.

    readsignal            read a time series, a written text or a FASTA sequence as a symbolic sequence
    wrf                   word rank-order frequency table of a symbolic sequence
    ibs                   information-based similarity index (a distance) between two tables
    ibs_symbolicseq       the index between two symbolic sequences
    ibs_distancematrix    pairwise distance matrix of a set of files
    nonrandomness         non-randomness index of each file (distance to shuffled surrogates)
    plot_rankcomparisonmap, wrf2csv, binmapping, text_preprocessing, lang_type, checkfiletype, shuffle, rng

The distance between two sequences S1 and S2 (Yang et al. 2003; toolbox manual, section 3.2):

    D(S1, S2) = (1 / N12) * sum over the N12 shared words of |R1(w) - R2(w)| * F(w)
    F(w)      = [-p1(w) ln p1(w) - p2(w) ln p2(w)] / Z,  with Z making F sum to 1 over the shared words

R is the rank of a word in its own sequence (1 = most frequent; words of equal count keep ascending word order, or
are ordered at random when random_rank is set) and p its probability.

Random numbers: rng(seed) seeds the toolbox's stream with the Mersenne Twister, and gives the same numbers as MATLAB
after rng(seed, 'twister'). With the same seed, wrf(..., 1), ibs_symbolicseq(..., K), ibs_distancematrix(..., K),
shuffle and nonrandomness return the same values in both languages.

Requires numpy. matplotlib is needed only by plot_rankcomparisonmap.

References
  1. Yang AC, Hseu SS, Yien HW, Goldberger AL, Peng CK. Linguistic analysis of the human heartbeat using frequency
     and rank order statistics. Phys Rev Lett 2003; 90: 108103.
  2. Yang AC, Peng CK, Yien HW, Goldberger AL. Information categorization approach to literary authorship disputes.
     Physica A 2003; 329: 473-483.
  3. Yang AC, Goldberger AL, Peng CK. Genomic classification using an information-based similarity index:
     application to the SARS coronavirus. J Comput Biol 2005; 12(8): 1103-1116.
  4. Peng CK, Yang AC, Goldberger AL. Statistical physics approach to categorize biologic signals: from heart rate
     dynamics to DNA sequences. Chaos 2007; 17: 015115.

Email: accyang@nycu.edu.tw
Copyright (c) 2014-2026, National Yang Ming Chiao Tung University and Taipei Veterans General Hospital.
BSD 3-Clause licence: see LICENSE.
"""
from __future__ import annotations

import codecs as _codecs
import glob as _glob
import locale as _locale
import os as _os
import re as _re
import warnings as _warnings
from collections import Counter as _Counter

import numpy as np

__version__ = "2.0"
__all__ = ["WRF", "rng", "binmapping", "wrf", "ibs", "ibs_symbolicseq", "ibs_distancematrix", "nonrandomness",
           "readsignal", "checkfiletype", "lang_type", "text_preprocessing", "shuffle", "plot_rankcomparisonmap",
           "wrf2csv"]


# ---------------------------------------------------------------------------------------------------------------
# random numbers: the stream of MATLAB's rand after rng(seed, 'twister')
# ---------------------------------------------------------------------------------------------------------------
def _seeded(seed) -> np.random.RandomState:
    seed = int(seed)
    if not 0 <= seed < 2 ** 32:
        raise ValueError("seed must be an integer from 0 to 2^32 - 1")
    return np.random.RandomState(5489 if seed == 0 else seed)      # MATLAB's seed 0 is the generator's 5489


_STREAM = _seeded(0)                                               # MATLAB starts a session with rng(0, 'twister')


def rng(seed=0) -> None:
    """Seed the toolbox's random stream. rng(seed) here and rng(seed, 'twister') in MATLAB give the same numbers."""
    global _STREAM
    _STREAM = _seeded(seed)


def _stream(r) -> np.random.RandomState:
    """None: the toolbox's stream; an integer: a new stream with that seed; a RandomState: itself."""
    if r is None:
        return _STREAM
    if isinstance(r, np.random.RandomState):
        return r
    return _seeded(r)


def _randperm(n: int, stream: np.random.RandomState) -> np.ndarray:
    """MATLAB's randperm(n), zero-based: the order that sorts n uniform numbers."""
    return np.argsort(stream.random_sample(n), kind="stable")


# ---------------------------------------------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------------------------------------------
def _units(s: str) -> str:
    """The string as MATLAB holds it: one element per UTF-16 code unit (only differs outside the BMP)."""
    if not s or max(s) <= "\uffff":
        return s
    return "".join(map(chr, np.frombuffer(s.encode("utf-16-le", "surrogatepass"), dtype="<u2").tolist()))


def _sort_words(words) -> list:
    """Ascending order as MATLAB sorts character vectors: by UTF-16 code unit, a prefix before a longer word."""
    words = list(words)
    if not words or max(max(w) if w else "" for w in words) <= "\uffff":
        return sorted(words)
    return sorted(words, key=lambda w: w.encode("utf-16-be", "surrogatepass"))


def _simple_upper(s: str) -> str:
    """MATLAB's upper: one character for one character (a letter whose capital is two letters stays as it is)."""
    return "".join(u if len(u) == 1 else ch for ch, u in ((ch, ch.upper()) for ch in s))


def _vector(signal) -> np.ndarray:
    """A loaded signal as MATLAB indexes it: signal(1:length(signal)), column by column."""
    x = np.asarray(signal, dtype=float)
    if x.ndim <= 1:
        return x.ravel()
    return x.ravel(order="F")[:max(x.shape)] if x.size else x.ravel()


class WRF:
    """Word rank-order frequency table: one row per word, in ascending word order.

    words  the words (for a time series, binary words such as '01101001')
    prob   occurrences of each word divided by the total number of words
    rank   rank order, 1 for the most frequent word, up to the number of distinct words
    Iterating gives (word, prob, rank) rows, as the three columns of the MATLAB table.
    """
    __slots__ = ("words", "prob", "rank")

    def __init__(self, words, prob, rank):
        self.words = list(words)
        self.prob = np.asarray(prob, dtype=float)
        self.rank = np.asarray(rank)

    def __len__(self):
        return len(self.words)

    def __iter__(self):
        return iter(zip(self.words, self.prob.tolist(), self.rank.tolist()))

    def __getitem__(self, i):
        return self.words[i], float(self.prob[i]), self.rank[i].item()

    def __repr__(self):
        return f"WRF({len(self)} words)"


def _table(w):
    """(words or ids, prob, rank, is_numeric) from a WRF, a numeric n-by-3 array or rows of (word, prob, rank)."""
    if isinstance(w, WRF):
        return w.words, w.prob, np.asarray(w.rank, dtype=float), False
    if isinstance(w, np.ndarray) and w.dtype.kind in "fiu":
        a = np.asarray(w, dtype=float).reshape(-1, 3)
        return a[:, 0], a[:, 1], a[:, 2], True
    rows = list(w)
    words = [r[0] for r in rows]
    prob = np.array([r[1] for r in rows], dtype=float)
    rank = np.array([r[2] for r in rows], dtype=float)
    return words, prob, rank, bool(words) and not isinstance(words[0], str)


# ---------------------------------------------------------------------------------------------------------------
# the method
# ---------------------------------------------------------------------------------------------------------------
def binmapping(signal) -> str:
    """Map a one-dimensional time series to a binary symbolic sequence.

    binseq = binmapping(signal): element i of the result is '1' if signal[i + 1] > signal[i], else '0', so a series
    of n values gives a string of n - 1 characters.
    """
    x = _vector(signal)
    if x.size < 2:
        return ""
    return "".join(np.where(x[1:] > x[:-1], "1", "0").tolist())


def wrf(symbolicseq, m, random_rank=0, rng=None) -> WRF:
    """Word rank-order frequency table of a symbolic sequence.

    symbolicseq  a string (each character is a symbol: a binary sequence, a genetic sequence, Chinese text) or a
                 list of strings (each string is a symbol: the words of a text)
    m            word length: every run of m consecutive symbols, moving one symbol at a time, is a word.
                 Words of a list are its symbols joined by single spaces.
    random_rank  0 (default): words of equal count keep ascending word order;
                 1: they are ordered at random (the toolbox's stream; see rng)
    Returns a WRF table (words, prob, rank), in ascending word order.
    """
    m = int(m)
    counts: _Counter = _Counter()
    if isinstance(symbolicseq, str):
        seq = _units(symbolicseq)
        totalw = len(seq) - m + 1
        if totalw > 0:
            counts = _Counter(seq) if m == 1 else _Counter(seq[i:i + m] for i in range(totalw))
    else:
        seq = list(symbolicseq)
        totalw = len(seq) - m + 1
        if m == 1:
            counts = _Counter(seq)
        elif totalw > 0:
            counts = _Counter(" ".join(seq[i:i + m]) for i in range(totalw))
    words = _sort_words(counts)
    nw = len(words)
    occ = np.array([counts[w] for w in words], dtype=np.int64)
    key = -occ.astype(float)
    if random_rank and random_rank > 0:
        key = key - _stream(rng).random_sample(nw) / 10
    order = np.argsort(key, kind="stable")
    rank = np.empty(nw, dtype=np.int64)
    rank[order] = np.arange(1, nw + 1)
    prob = occ / totalw if nw else np.zeros(0)
    return WRF(words, prob, rank)


def _shared(w1, w2, numeric):
    """The words found in both tables, in ascending order, and their rows in each table (MATLAB: intersect)."""
    if numeric:
        sw, ia, ib = np.intersect1d(np.asarray(w1, dtype=float), np.asarray(w2, dtype=float), return_indices=True)
        return sw.tolist(), ia, ib
    pos2 = {}
    for k, w in enumerate(w2):
        pos2.setdefault(w, k)
    pos1 = {}
    for k, w in enumerate(w1):
        if w in pos2:
            pos1.setdefault(w, k)
    sw = _sort_words(pos1)
    return sw, np.array([pos1[w] for w in sw], dtype=np.int64), np.array([pos2[w] for w in sw], dtype=np.int64)


def ibs(wrf1, wrf2) -> float:
    """Information-based similarity index between two word rank-order frequency tables.

    d = ibs(wrf1, wrf2): the distance (dis-similarity) defined in the module's header. Only words present in both
    tables enter; each keeps the rank it has in its own table. The tables may be WRF objects, numeric n-by-3 arrays
    [word id, probability, rank] or rows of (word, probability, rank).
    """
    w1, p1, r1, num1 = _table(wrf1)
    w2, p2, r2, num2 = _table(wrf2)
    _, ia, ib = _shared(w1, w2, num1 or num2)
    n = len(ia)
    if n == 0:
        raise ValueError("No word was identified in word rank-order frequency table")
    rankdiff = np.abs(r1[ia] - r2[ib])
    with np.errstate(divide="ignore", invalid="ignore"):
        h1 = -p1[ia] * np.log(p1[ia])
        h2 = -p2[ib] * np.log(p2[ib])
        h1[np.isnan(h1)] = 0
        h2[np.isnan(h2)] = 0
        fshannon = h1 + h2
        return float(np.sum(rankdiff * fshannon) / np.sum(fshannon) / n)


def ibs_symbolicseq(symbolicseq1, symbolicseq2, m, random_rank=0, rng=None) -> float:
    """Information-based similarity index between two symbolic sequences.

    m            word length (see wrf)
    random_rank  0 (default): words of equal count keep ascending word order;
                 K > 0: the mean of K distances, each with words of equal count ordered at random
    """
    if not random_rank:
        return ibs(wrf(symbolicseq1, m, 0), wrf(symbolicseq2, m, 0))
    stream = _stream(rng)
    dm = np.zeros(int(random_rank))
    for i in range(int(random_rank)):
        wrf1 = wrf(symbolicseq1, m, 1, stream)
        wrf2 = wrf(symbolicseq2, m, 1, stream)
        dm[i] = ibs(wrf1, wrf2)
    return float(np.mean(dm))


def shuffle(x, c, rng=None):
    """c shuffled surrogates of a time series or a symbolic sequence.

    For a numeric x the result is an array with one surrogate per column (s[:, j]); for a string or a list it is a
    list of c strings or lists. Each surrogate is x in the order of MATLAB's randperm on the toolbox's stream.
    """
    stream = _stream(rng)
    c = int(c)
    if isinstance(x, str):
        u = _units(x)
        perms = [_randperm(len(u), stream) for _ in range(c)]
        return ["".join(u[k] for k in p.tolist()) for p in perms]
    if isinstance(x, (list, tuple)) and (not x or isinstance(x[0], str)):
        perms = [_randperm(len(x), stream) for _ in range(c)]
        return [[x[k] for k in p.tolist()] for p in perms]
    v = _vector(x)
    s = np.empty((v.size, c), dtype=float)
    for i in range(c):
        s[:, i] = v[_randperm(v.size, stream)]
    return s


# ---------------------------------------------------------------------------------------------------------------
# reading files
# ---------------------------------------------------------------------------------------------------------------
_NUMBER = _re.compile(r"[+-]?([0-9]+\.?[0-9]*([eEdD][+-]?[0-9]+)?|\.[0-9]+([eEdD][+-]?[0-9]+)?|[iI][nN][fF]|[nN][aA][nN])\Z")
_SEPARATORS = _re.compile(r"[ \t\v\f,;]+")
_LINES = _re.compile(r"\r\n|\n|\r")


def _codec(name: str) -> str:
    """The Python codec for an encoding name; '' for UTF-8. Big5 is Microsoft's code page 950, as in MATLAB."""
    key = (name or "").lower().replace("_", "-")
    if key in ("", "utf-8", "utf8", "cp65001", "us-ascii", "ascii", "ansi-x3.4-1968"):
        return ""
    found = _re.fullmatch(r"(?:ms|cp|windows-|x-windows-)(\d+)", key)
    if found:
        return "cp" + found.group(1)
    return {"big5": "cp950", "x-big5": "cp950", "csbig5": "cp950"}.get(key, key)


def _system_encoding() -> str:
    """The system's encoding as a Python codec name ('utf-8' when it is UTF-8 or unknown)."""
    try:
        name = _locale.getencoding() if hasattr(_locale, "getencoding") else _locale.getpreferredencoding(False)
    except Exception:
        name = ""
    return _codec(name) or "utf-8"


_NOCHAR = chr(0xFFFD)


def _cp950_error(err):
    """Bytes that code page 950 leaves without a character, decoded as Windows (and MATLAB's Big5) decodes them:
    user-defined pairs go to the private use area, 0x80 and 0xFF keep a code of their own, and a lead byte
    without a valid second byte is U+FFFD (taking a second byte of 0x80 to 0xA0 with it)."""
    raw, s = err.object, err.start
    b0 = raw[s]
    if b0 == 0x80:
        return "\x80", s + 1
    if b0 == 0xFF:
        return "\uf8f8", s + 1
    if 0x81 <= b0 <= 0xFE and s + 1 < len(raw):
        b1 = raw[s + 1]
        if 0x80 <= b1 <= 0xA0:
            return _NOCHAR, s + 2
        t = b1 - 0x40 if 0x40 <= b1 <= 0x7E else (b1 - 0xA1 + 63 if 0xA1 <= b1 <= 0xFE else -1)
        if t >= 0:
            if b0 >= 0xFA:
                return chr(0xE000 + (b0 - 0xFA) * 157 + t), s + 2
            if 0x8E <= b0 <= 0xA0:
                return chr(0xE311 + (b0 - 0x8E) * 157 + t), s + 2
            if b0 <= 0x8D:
                return chr(0xEEB8 + (b0 - 0x81) * 157 + t), s + 2
            if 0xC6 <= b0 <= 0xC8 and (b0 > 0xC6 or b1 >= 0xA1):
                return chr(0xF6B1 + (b0 - 0xC6) * 157 + t - 63), s + 2
            return "\ufffd", s + 2
    return "\ufffd", s + 1


_codecs.register_error("ibs_cp950", _cp950_error)
_codecs.register_error("ibs_keep", lambda err: (chr(err.object[err.start]), err.start + 1))


# code page 950 read in aligned pieces: runs of ordinary bytes and pairs, then one pair of the range C6A1-C8FE, which
# Windows keeps as user-defined characters (Python's table puts kana and other symbols there)
_BIG5_RUNS = _re.compile(
    rb"((?:[\x00-\x80\xff]|\xc6[\x40-\x7e]|[\x81-\xc5\xc9-\xfe][\x40-\x7e\xa1-\xfe]|[\x81-\xfe][\x80-\xa0]"
    rb"|[\x81-\xfe](?![\x40-\x7e\x80-\xfe]))*)(\xc6[\xa1-\xfe]|[\xc7\xc8][\x40-\x7e\xa1-\xfe])?")


def _big5(raw: bytes) -> str:
    """Decode Big5 (code page 950) as Windows and MATLAB do, also where the bytes are not valid text."""
    out = []
    for found in _BIG5_RUNS.finditer(raw):
        run, special = found.group(1), found.group(2)
        if run:
            out.append(run.decode("cp950", errors="ibs_cp950"))
        if special:
            b1 = special[1]
            t = b1 - 0x40 if b1 <= 0x7E else b1 - 0xA1 + 63
            out.append(chr(0xF6B1 + (special[0] - 0xC6) * 157 + t - 63))
    return "".join(out)


def _decode_as(raw: bytes, enc: str) -> str:
    if enc == "cp950":
        return _big5(raw)
    if enc == "cp1252":                     # the five bytes Windows-1252 leaves undefined keep their code
        return raw.decode("cp1252", errors="ibs_keep")
    return raw.decode(enc, errors="replace")


def _decode(raw: bytes, encoding="auto", name: str = "") -> str:
    """Decode the bytes of a text file.

    encoding 'auto' (the rule MATLAB applies): a byte-order mark decides (UTF-8, UTF-16, UTF-32); without one, the
    text is UTF-8 if the bytes are valid UTF-8, and otherwise it is read in the system's encoding, with a warning.
    Any other value is used as the encoding.
    """
    if encoding not in (None, "", "auto"):
        text = _decode_as(raw, _codec(encoding) or "utf-8")
        return text[1:] if text[:1] == "\ufeff" else text
    for bom, enc in ((b"\xff\xfe\x00\x00", "utf-32-le"), (b"\x00\x00\xfe\xff", "utf-32-be"),
                     (b"\xef\xbb\xbf", "utf-8"), (b"\xff\xfe", "utf-16-le"), (b"\xfe\xff", "utf-16-be")):
        if raw.startswith(bom):
            return raw[len(bom):].decode(enc, errors="replace")
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        pass
    enc = _system_encoding()
    _warnings.warn(f"{name or 'the file'} is not UTF-8: read in the system encoding ({enc}). Give the encoding to "
                   f"make the result the same on every computer.", stacklevel=3)
    return _decode_as(raw, enc)


def _readtext(filename, encoding="auto") -> str:
    with open(filename, "rb") as fh:
        return _decode(fh.read(), encoding, _os.path.basename(str(filename)))


def _numeric_line(line: str) -> bool:
    tokens = [t for t in _SEPARATORS.split(line) if t]
    return bool(tokens) and all(_NUMBER.match(t) for t in tokens)


def _load(filename) -> np.ndarray:
    """A numeric text file as MATLAB's load reads it: one row per line; spaces, tabs, commas or semicolons between
    the numbers; % starts a comment."""
    rows = []
    for line in _LINES.split(_readtext(filename, "windows-1252")):
        tokens = [t for t in _SEPARATORS.split(line.split("%", 1)[0]) if t]
        if tokens:
            rows.append([float(_re.sub(r"[dD]", "e", t)) for t in tokens])
    if len({len(r) for r in rows}) > 1:
        raise ValueError(f"{filename}: the lines do not all have the same number of values")
    return np.array(rows, dtype=float)


def _readfasta(filename) -> str:
    """The first sequence of a FASTA file, as fastaread returns it: the lines after the first '>' line, each trimmed
    and joined, up to the next '>' line or the first empty line."""
    lines = [ln.strip(" \t\v\f\r\n\x00") for ln in _LINES.split(_readtext(filename, "windows-1252"))]
    heads = [k for k, ln in enumerate(lines) if ln.startswith(">")]
    if not heads:
        raise ValueError(f"{filename} is not a FASTA file: no line begins with '>'")
    if len(heads) > 1:
        _warnings.warn(f"{_os.path.basename(str(filename))} holds {len(heads)} sequences; only the first is read",
                       stacklevel=3)
    parts = []
    for ln in lines[heads[0] + 1:heads[1] if len(heads) > 1 else len(lines)]:
        if not ln:
            break
        parts.append(ln)
    return "".join(parts).strip()


def checkfiletype(filename, encoding="auto") -> int:
    """Identify the type of a file from its first non-empty line.

    0  one-dimensional time series (the line holds numbers only)
    1  written text
    2  genetic sequence in FASTA format (the line begins with '>', or the extension is .fa or .fasta)
    9  binary or unknown (the line holds control characters, or the file is empty)
    """
    ext = _os.path.splitext(str(filename))[1].lower()
    with _warnings.catch_warnings():
        _warnings.simplefilter("ignore")
        text = _readtext(filename, encoding)
    found = _re.search(r"[^\r\n]+", text)
    tline = found.group(0) if found else None
    if tline is None or any(ord(ch) < 32 and ch != "\t" for ch in tline):
        return 9
    filetype = 1
    if _numeric_line(tline):
        filetype = 0
    if tline[0] == ">" or ext in (".fa", ".fasta"):
        filetype = 2
    return filetype


def lang_type(text) -> int:
    """Language type of a text: 0 alphabet-based (English and others), 1 character-based (Chinese, Japanese, Korean).

    The median character code decides: above 591 and up to 40959 is character-based.
    """
    codes = np.frombuffer(str(text).encode("utf-16-le", "surrogatepass"), dtype="<u2")
    langc = float(np.median(codes)) if codes.size else float("nan")
    return 1 if 591 < langc <= 40959 else 0


class _Table(dict):
    def __missing__(self, key):             # characters outside the BMP are never letters here
        return 32


_TABLES: dict = {}


def _keep_tables():
    """Translation tables of text_preprocessing: letters (codes 65-90, 97-122, 192-591) stay, the rest is a space."""
    if not _TABLES:
        def kept(c):
            return 65 <= c <= 90 or 97 <= c <= 122 or 192 <= c <= 591
        upper, plain = _Table(), _Table()
        for c in range(0x10000):
            u = ord(_simple_upper(chr(c)))
            upper[c] = u if kept(u) else 32
            plain[c] = c if kept(c) else 32
        _TABLES["upper"], _TABLES["plain"] = upper, plain
    return _TABLES


def text_preprocessing(text, lang_id):
    """Reduce a text to its words (alphabet-based languages) or its characters (character-based languages).

    lang_id 0  upper case; every character that is not a letter (codes 65-90, 97-122, 192-591) separates words.
               Returns the list of words.
    lang_id 1  only the characters with codes 19968 to 40959 (CJK ideographs) are kept. Returns a string.
    lang_id 3  every character that is not a letter is removed, case kept. Returns a string.
    """
    text = str(text)
    if lang_id == 0:
        return text.translate(_keep_tables()["upper"]).split()
    if lang_id == 1:
        return _re.sub("[^\u4e00-\u9fff]", "", text)
    if lang_id == 3:
        return text.translate(_keep_tables()["plain"]).replace(" ", "")
    raise ValueError("lang_id must be 0, 1 or 3")


def readsignal(filename, type=None, encoding="auto"):
    """Read a time series, a written text or a genetic sequence as a symbolic sequence.

    symbolicseq, lang_id = readsignal(filename, type)

    type      0 one-dimensional time series (numbers, one per line): returned as its binary sequence (binmapping)
              1 written text in any language: returned as a list of words (alphabet-based languages) or as a
                string of characters (Chinese, Japanese, Korean); see text_preprocessing
              2 genetic sequence in FASTA format: returned as a string, in upper case
              3 general text: returned as it is, each character a symbol
              9 or None: identified by checkfiletype
    encoding  of a text file: 'auto' (default; see _decode) or a name such as 'UTF-8', 'Big5', 'windows-1252'
    lang_id   for a written text, 0 alphabet-based or 1 character-based; otherwise 0
    """
    if not _os.path.isfile(str(filename)):
        raise ValueError("Please specify a valid filename")
    if type is None or type == 9:
        type = checkfiletype(filename, encoding)
    lang_id = 0
    if type == 0:
        return binmapping(_load(filename)), lang_id
    if type == 1:
        text = _readtext(filename, encoding)
        lang_id = lang_type(text)
        return text_preprocessing(text, lang_id), lang_id
    if type == 2:
        return _simple_upper(_readfasta(filename)), lang_id
    if type == 3:
        return _readtext(filename, encoding), lang_id
    raise ValueError(f"{filename}: binary or unknown file format")


_WINDOWS = _os.name == "nt"


def _name_pattern(name: str):
    """A file-name pattern as a regular expression: * is any run of characters, ? one character.

    On Windows the rules of MATLAB's dir there are followed: case is ignored; ? never stands for a dot, and may
    stand for nothing before a dot or at the end of the name; a pattern ending in .* also matches the names
    without that dot (so *.* is every file)."""
    tail = ""
    if _WINDOWS and name.endswith(".*"):
        name, tail = name[:-2], r"(?:\..*)?"
    out = []
    for part in _re.findall(r"\*+|\?+|[^*?]+", name):
        if part[0] == "*":
            out.append(".*")
        elif part[0] != "?":
            out.append(_re.escape(part))
        elif _WINDOWS:
            out.append(r"(?:[^.]{%d}|[^.]{0,%d}(?=\.|\Z))" % (len(part), len(part) - 1))
        else:
            out.append("." * len(part))
    return _re.compile("".join(out) + tail + r"\Z", _re.DOTALL | (_re.IGNORECASE if _WINDOWS else 0))


def _dir(signalfile):
    """Files matching a search term, in the order of MATLAB's dir: sorted by name, capitals before small letters.

    The term is a file-name pattern, with or without a folder before it ('*.txt', 'data/Y*.txt'), or a folder
    alone (all its files). Wildcards (* and ?) belong to the file name, not to the folder; every other character,
    square brackets included, stands for itself."""
    term = str(signalfile)
    if _os.path.isdir(term):
        folder, name = term, "*"
    else:
        folder, name = _os.path.split(term)
        if "*" in folder or "?" in folder:
            raise ValueError(f"A wildcard (* or ?) is allowed in the file name only, not in the folder: {term}")
    if "*" not in name and "?" not in name:
        found = [name] if _os.path.isfile(_os.path.join(folder, name)) else []
    else:
        match = _name_pattern(name).match
        try:
            with _os.scandir(folder or ".") as entries:
                found = [e.name for e in entries if match(e.name) and e.is_file()]
        except OSError:
            found = []
    return [_os.path.join(folder, n) for n in _sort_words(found)]


def _names(paths, signalfile):
    """The file names without the extension of the search term (MATLAB: strrep(name, ext, '')); a folder as the
    search term has no extension."""
    term = str(signalfile)
    base = "" if _os.path.isdir(term) else _os.path.basename(term)
    ext = base[base.rfind("."):] if "." in base else ""
    names = [_os.path.basename(p) for p in paths]
    return [n.replace(ext, "") for n in names] if ext else names


def _default_m(type) -> int:
    return {0: 8, 1: 1, 2: 3}.get(type, 1)


def _announce(nf, type, m):
    print(f"Identified a total of {nf} files")
    print({0: "The input file type is time series", 1: "The input file type is ordinary text file",
           2: "The input file type is genetic fasta file"}.get(type, "The input file is binary or unknown file format"))
    print(f"Using {m}-tuple (gram) word(s)")


def ibs_distancematrix(signalfile, type=None, lengthlimit=0, m=None, random_rank=0, rng=None, encoding="auto",
                       verbose=True):
    """Pairwise distance matrix (information-based similarity index) of a set of files.

    dm, sname = ibs_distancematrix(signalfile, type, lengthlimit, m, random_rank)

    signalfile   search term of the file names, such as '*.txt' or 'data/*.fasta'; a folder alone takes all
                 its files
    type         0 time series, 1 written text, 2 FASTA sequence, 9 identify each file; None (default): identified
                 from the first file
    lengthlimit  use only the first lengthlimit symbols of every sequence (default 0: the full length)
    m            word length (default 8 for time series, 1 for written text, 3 for genetic sequences)
    random_rank  0 (default) or the number of random orderings of equally frequent words to average over
    dm           the distance matrix (numpy array); sname: the file names without the extension of the search term
    verbose      False: print nothing (default True: the settings and the progress, as the MATLAB version prints them)
    """
    files = _dir(signalfile)
    if type is None:
        if not files:
            raise ValueError("No file was found")
        type = checkfiletype(files[0], encoding)
    if not lengthlimit:
        lengthlimit = 0
    if not random_rank:
        random_rank = 0
    if m is None:
        m = _default_m(type)
    nf = len(files)
    if nf < 2:
        raise ValueError("At least two files needed for distance matrix computation")
    sname = _names(files, signalfile)
    if verbose:
        _announce(nf, type, m)
        if random_rank == 0:
            print("Keep original rank order")
        else:
            print(f"Shuffled rank of the words with the same frequency ({int(random_rank)} times)")
    seqs = []
    for path in files:
        seq, _ = readsignal(path, type, encoding)
        if isinstance(seq, str):
            seq = _units(seq)               # the length is counted as MATLAB counts it
        if lengthlimit > 0:
            if lengthlimit > len(seq):
                raise ValueError(f"lengthlimit ({lengthlimit}) exceeds the length of "
                                 f"{_os.path.basename(path)} ({len(seq)})")
            seq = seq[:lengthlimit]
        seqs.append(seq)
    stream = _stream(rng)
    tables = [wrf(s, m, 0) for s in seqs] if random_rank == 0 else None
    dm = np.zeros((nf, nf))
    if verbose:
        print("Percent completed:", end="", flush=True)
    done = 0
    for i in range(nf):
        for j in range(i):
            if random_rank == 0:
                dm[i, j] = ibs(tables[i], tables[j])
            else:
                dm[i, j] = ibs_symbolicseq(seqs[i], seqs[j], m, random_rank, stream)
            dm[j, i] = dm[i, j]
        pct = 10 * ((10 * (i + 1) * i) // (nf * (nf - 1)))      # share of the pairs done, in steps of 10
        if verbose and pct > done:
            done = pct
            print(f" {done}", end="", flush=True)
    if verbose:
        print(flush=True)
    return dm, sname


def nonrandomness(signalfile, type=None, m=None, ensemble=100, rng=None, encoding="auto", verbose=True):
    """Non-randomness index of each file: the mean distance between a sequence and its shuffled surrogates.

    nr, sname = nonrandomness(signalfile, type, m, ensemble)

    signalfile  search term of the file names, such as '*.txt' or 'data/*.txt'; a folder alone takes all its
                files
    type        0 time series (the series is shuffled, then mapped to a binary sequence), 1 written text,
                2 FASTA sequence (the symbols are shuffled); None (default): identified from the first file
    m           word length (default 8 for time series, 1 for written text, 3 for genetic sequences)
    ensemble    number of shuffled surrogates (default 100)
    nr          the index of each file (numpy array); sname: the file names
    verbose     False: print nothing
    """
    files = _dir(signalfile)
    if type is None:
        if not files:
            raise ValueError("No file was found")
        type = checkfiletype(files[0], encoding)
    if m is None:
        m = _default_m(type)
    if ensemble is None:
        ensemble = 100
    ensemble = int(ensemble)
    nf = len(files)
    nr = np.zeros(nf)
    sname = _names(files, signalfile)
    if verbose:
        _announce(nf, type, m)
    stream = _stream(rng)
    if verbose:
        print("Percent completed:", end="", flush=True)
    done = 0
    for i, path in enumerate(files):
        symbolicseq1, _ = readsignal(path, type, encoding)
        if type == 0:
            s = shuffle(_load(path), ensemble, stream)
            surrogates = [binmapping(s[:, j]) for j in range(ensemble)]
        else:
            surrogates = shuffle(symbolicseq1, ensemble, stream)
        wrf1 = wrf(symbolicseq1, m, 0)
        nrm = np.zeros(ensemble)
        for j in range(ensemble):
            nrm[j] = ibs(wrf1, wrf(surrogates[j], m, 0))
        nr[i] = np.mean(nrm) if ensemble else np.nan
        pct = 10 * ((10 * (i + 1)) // nf)                       # share of the files done, in steps of 10
        if verbose and pct > done:
            done = pct
            print(f" {done}", end="", flush=True)
    if verbose:
        print(flush=True)
    return nr, sname


# ---------------------------------------------------------------------------------------------------------------
# output
# ---------------------------------------------------------------------------------------------------------------
_CJK_FONTS = ("Microsoft JhengHei", "Microsoft YaHei", "PingFang TC", "Heiti TC", "Noto Sans CJK TC", "Noto Sans CJK JP",
              "Noto Sans CJK SC", "Noto Sans TC", "SimHei", "Arial Unicode MS", "WenQuanYi Zen Hei")


def _installed(names) -> list:
    """Those of the font names that matplotlib finds on this computer, in the order given."""
    from matplotlib import font_manager
    have = {f.name for f in font_manager.fontManager.ttflist}
    return [n for n in names if n in have]


def plot_rankcomparisonmap(wrf1, wrf2, maxrank=0, labels=1):
    """Plot the rank of every shared word in the first table against its rank in the second.

    sw, r1, r2 = plot_rankcomparisonmap(wrf1, wrf2, maxrank, labels)
    maxrank  upper limit of both axes (default 0: all shared words)
    labels   1 (default): every shared word is written at its place on the map; 0: a circle is drawn instead
    Returns the shared words and their ranks in the two tables. Draws on the current axes; needs matplotlib.
    As in the MATLAB version, a word whose rank reaches the limit of the axes is not written.
    """
    import matplotlib.pyplot as plt

    w1, _, rank1, num1 = _table(wrf1)
    w2, _, rank2, num2 = _table(wrf2)
    sw, ia, ib = _shared(w1, w2, num1 or num2)
    r1, r2 = rank1[ia], rank2[ib]
    xmax = max(r1.max(), r2.max())
    if maxrank and 0 < maxrank < xmax:
        xmax = maxrank
    ax = plt.gca()
    if labels is None or labels:
        ax.plot(r1, r2, linestyle="none", marker="")
        words = [_num2str(w) if (num1 or num2) else _paired(w) for w in sw]
        font = {}
        if any(ord(ch) >= 0x2E80 for w in words for ch in w):       # Chinese, Japanese or Korean words need their font
            cjk = _installed(_CJK_FONTS)
            if cjk:
                font = {"fontfamily": cjk[0]}
        ax.tick_params(labelsize=14)
        for w, x, y in zip(words, r1.tolist(), r2.tolist()):
            if x < xmax and y < xmax:
                ax.text(x, y, w.replace("$", chr(92) + "$"), fontsize=14, ha="left", va="center", **font)
    else:
        ax.plot(r1, r2, "o", markerfacecolor="none")
    ax.axis([0, xmax, 0, xmax])
    ax.plot([0, xmax], [0, xmax], "-")
    return sw, r1, r2


def _num2str(x) -> str:
    """MATLAB's num2str for a real scalar."""
    x = float(x)
    if x == int(x):
        return "%d" % int(x)
    digits = min(max(int(np.floor(np.log10(abs(x)))) + 5, 5), 16)
    return ("%." + "%dg" % digits) % x


def _paired(s: str) -> str:
    """Text as MATLAB writes it to a UTF-8 file: surrogate pairs joined, an unpaired surrogate as U+FFFD."""
    return s.encode("utf-16-le", "surrogatepass").decode("utf-16-le", "replace")


def wrf2csv(filename, wrf) -> None:
    """Save a word rank-order frequency table as a CSV file (UTF-8): "word",probability,rank; in rank order."""
    words, prob, rank, _ = _table(wrf)
    order = np.argsort(rank, kind="stable")
    with open(filename, "w", encoding="utf-8", newline="\n") as fid:
        for k in order.tolist():
            fid.write(_paired('"%s",%s,%s\n' % (words[k], _num2str(prob[k]), _num2str(rank[k]))))
