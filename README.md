# Information-based similarity (IBS) toolbox for MATLAB and Python

| | |
|---|---|
| Version | 2.0, 25 December 2026 |
| From | Laboratory of Precision Psychiatry, National Yang Ming Chiao Tung University and Taipei Veterans General Hospital — <https://precisionpsychiatry.org/> |
| Source | <https://github.com/accyang/ibs-toolbox> |
| Web page | <https://precisionpsychiatry.org/tools/information-based-similarity/> |
| Earlier version | 1.2.0 of 22 May 2014, on [MATLAB Central File Exchange (46691)](https://www.mathworks.com/matlabcentral/fileexchange/46691-information-based-similarity-toolbox) |
| Licence | BSD 3-Clause ([LICENSE](LICENSE)) |
| Cite as | See [How to cite](#how-to-cite) |

The MATLAB functions are those of the Information-based Similarity Toolbox by Albert C. Yang
(MATLAB Central File Exchange 46691, version 1.2.0, 22 May 2014), with the changes listed in
[CHANGES.md](CHANGES.md). `python/ibs.py` is a port with the same function names, argument order and
defaults. The two versions return the same numbers, and both return what version 1.2.0 returns on
its own example files (see [Tests](#tests)).

The method measures the distance between two symbolic sequences from the rank order and the
frequency of their words. It has been applied to heartbeat interval series [1], written texts [2]
and genetic sequences [3]; reference 4 reviews it.

## What is here

| Path | Content |
|---|---|
| `matlab/` | the MATLAB functions; add this folder to the MATLAB path |
| `python/ibs.py` | the Python module, one file |
| `tests/` | tests of both versions |
| `example/` | the example files of version 1.2.0: heartbeat series, texts, genetic sequences ([example/README.md](example/README.md)) |
| `doc/IBS_Manual_V1.0.pdf` | the manual of version 1.2.0, with its tutorials |
| `CHANGES.md` | every change from File Exchange version 1.2.0, and open points |
| `LICENSE` | the BSD 3-Clause licence |
| `CITATION.cff` | the citation in machine-readable form |
| `pyproject.toml` | lets `pip` install the Python module |

The example files are those of version 1.2.0, byte for byte as the laboratory holds them. The
manual was written for that version; [The manual](#the-manual) lists where version 2.0 differs
from it. The examples below are run from the `example` folder.

## Requirements

- MATLAB. No toolbox is needed (version 1.2.0 needed the Bioinformatics Toolbox to read FASTA files
  and the Statistics Toolbox to draw the rank map). Run in R2026a on Windows 10 only.
- Python 3 with numpy. matplotlib is needed by `plot_rankcomparisonmap` only. Run with Python
  3.12.10 and numpy 2.4.6 on Windows 10 only.

## Install

**MATLAB.** Add the `matlab` folder to the path.

**Python.** Either copy `python/ibs.py` next to your script, or install the module from the
toolbox folder:

```bash
pip install .             # the module ibs, with numpy
pip install ".[plot]"     # also matplotlib, for plot_rankcomparisonmap
```

## Quick start

MATLAB:

```matlab
addpath('../matlab')                          % from the example folder

s1 = readsignal('heartrate/Y01_NN.txt');      % a series of heartbeat intervals as a binary sequence
s2 = readsignal('heartrate/CHF01_NN.txt');
w1 = wrf(s1, 8);  w2 = wrf(s2, 8);            % tables of the 8-symbol words
d  = ibs(w1, w2)                              % 0.314112052298231
d  = ibs_symbolicseq(s1, s2, 8)               % the same in one call

rng(1, 'twister')
d  = ibs_symbolicseq(s1, s2, 10, 20)          % mean over 20 random orders of tied words: 0.365417130066291

[dm, sname] = ibs_distancematrix('heartrate/*.txt');        % file type and word length by default
rng(1, 'twister')
[nr, sname] = nonrandomness('heartrate/*.txt', 0, 8, 20);   % nr(1) is 0.143034684698402

[tok, lang] = readsignal('etext/Macbeth.txt');              % 18700 words
w = wrf(tok, 1);                                            % 3197 distinct words
wrf2csv('WRF_Macbeth.csv', w)                               % first line: "THE",0.039091,1
```

Python:

```python
import sys
sys.path.insert(0, "../python")               # from the example folder; not needed after pip install
import ibs

s1, _ = ibs.readsignal("heartrate/Y01_NN.txt")
s2, _ = ibs.readsignal("heartrate/CHF01_NN.txt")
w1, w2 = ibs.wrf(s1, 8), ibs.wrf(s2, 8)
d = ibs.ibs(w1, w2)                           # 0.314112052298231
d = ibs.ibs_symbolicseq(s1, s2, 8)

ibs.rng(1)
d = ibs.ibs_symbolicseq(s1, s2, 10, 20)       # 0.365417130066291

dm, sname = ibs.ibs_distancematrix("heartrate/*.txt")
ibs.rng(1)
nr, sname = ibs.nonrandomness("heartrate/*.txt", 0, 8, 20)  # nr[0] is 0.143034684698402

tok, lang = ibs.readsignal("etext/Macbeth.txt")
w = ibs.wrf(tok, 1)
ibs.wrf2csv("WRF_Macbeth.csv", w)
```

The numbers in the comments were printed by both versions.

## The distance

A sequence is cut into words of m consecutive symbols, moving one symbol at a time. Each distinct
word gets its probability p (its count divided by the number of words) and its rank R (1 for the
most frequent). For two sequences,

    D(S1, S2) = (1 / N) * sum over the N shared words of |R1(w) - R2(w)| * F(w)
    F(w)      = [-p1(w) ln p1(w) - p2(w) ln p2(w)] / Z

where Z makes F sum to 1 over the shared words. Only words found in both sequences enter, and each
keeps the rank it has in its own sequence.

Words with the same count need an order. By default they are ranked in ascending word order (by
character code). With `random_rank` they are ranked at random: `wrf(seq, m, 1)` draws one random
order, and `ibs_symbolicseq(s1, s2, m, K)` or `ibs_distancematrix(..., K)` return the mean of K
distances, each from a new random order.

The non-randomness index of a sequence is its mean distance to `ensemble` shuffled copies of
itself.

## Functions

The names and the order of the arguments are the same in both languages. The optional arguments
(`type`, `lengthlimit`, `m` of the two set functions, `random_rank`, `ensemble`, `encoding`,
`maxrank`, `labels`) may be left out from the right, or given as `[]` in MATLAB and `None` in Python to keep
the default.

| Function | What it does |
|---|---|
| `readsignal(filename, type, encoding)` | reads a file as a symbolic sequence; returns the sequence and the language type |
| `binmapping(signal)` | binary sequence of a series: `1` where a value is larger than the one before, else `0` |
| `wrf(symbolicseq, m, random_rank)` | word rank-order frequency table |
| `ibs(wrf1, wrf2)` | distance between two tables |
| `ibs_symbolicseq(seq1, seq2, m, random_rank)` | distance between two sequences |
| `ibs_distancematrix(signalfile, type, lengthlimit, m, random_rank, encoding)` | distance matrix of a set of files, and their names |
| `nonrandomness(signalfile, type, m, ensemble, encoding)` | non-randomness index of each file, and their names |
| `plot_rankcomparisonmap(wrf1, wrf2, maxrank, labels)` | rank map: every shared word written at its rank in the first table against its rank in the second (`labels` 0: circles); returns the shared words and their ranks |
| `wrf2csv(filename, wrf)` | saves a table as `"word",probability,rank`, in rank order, UTF-8 |
| `text_preprocessing(text, lang_id)` | words (alphabet text) or characters (Chinese text) of a text |
| `lang_type(text)` | 0 alphabet text, 1 character text |
| `checkfiletype(filename, encoding)` | 0 series, 1 text, 2 FASTA, 9 binary or unknown |
| `shuffle(x, c)` | c shuffled copies of a series or a sequence |

File types: 0 a series of numbers, one per line; 1 written text; 2 a genetic sequence in FASTA
format, turned into upper case; 3 text taken as it is, every character a symbol (`readsignal` only); 9 or left out,
identified from the file. Default word length m: 8 for series, 1 for text, 3 for genetic
sequences. `lengthlimit` uses the first so many symbols of every sequence (0: all).

## Differences in use between the two languages

| | MATLAB | Python |
|---|---|---|
| sequence of characters | character vector | `str` |
| sequence of words | cell array of character vectors | `list` of `str` |
| table from `wrf` | n-by-3 cell array: word, probability, rank | `WRF` object with `.words`, `.prob`, `.rank`; iterating gives (word, probability, rank) rows |
| `readsignal` | `[seq, lang] = readsignal(...)` | `seq, lang = ibs.readsignal(...)`, always both |
| `shuffle` | one copy per column | series: array with one copy per column; sequence: list of c copies |
| random numbers | MATLAB's global stream | the module's stream, or the keyword `rng=` |
| printed settings and progress | always | `verbose=False` turns them off |
| errors | `error` | `ValueError` |
| warnings | `ibs:encoding`, `ibs:fasta` | `UserWarning` |
| fonts of the rank map | tick labels in Calibri | the default font of matplotlib; a font with Chinese characters for words that need one |

`ibs` also takes numeric tables with the columns word number, probability and rank, in both
languages.

## The same random numbers in both

Results that use random numbers are the same in both versions when both start from the same
seed: `rng(seed, 'twister')` in MATLAB, `ibs.rng(seed)` in Python. This holds for `wrf` with
`random_rank` 1, for `ibs_symbolicseq` and `ibs_distancematrix` with `random_rank` above 0, for
`shuffle` and for `nonrandomness`.

- The MATLAB functions draw from MATLAB's global stream, so any other call of `rand` in between
  changes what follows. The Python functions draw from a stream of the module.
- A new Python session starts from seed 0, which is also the state of a new MATLAB session.
- A Python function also takes `rng=`: an integer (a new stream with that seed, for this call) or a
  `numpy.random.RandomState`.

## Text files and their encoding

Both versions decode a text file by one rule (`encoding` left out, or `'auto'`):

1. a byte-order mark decides (UTF-8, UTF-16, UTF-32);
2. without one, the file is UTF-8 if its bytes are valid UTF-8;
3. otherwise it is read in the system's encoding, and a warning says so.

Steps 2 and 3 are what MATLAB's `fileread` does in R2026a, so a file is read as version 1.2.0 reads
it on the same computer. Step 3 depends on the computer. To get the same result everywhere, name
the encoding:

```matlab
seq = readsignal('etext/Bonduca.txt', 1, 'windows-1252');
[dm, sname] = ibs_distancematrix('etext/*.txt', 1, 15000, 1, 0, 'windows-1252');
```

```python
seq, lang = ibs.readsignal("etext/Bonduca.txt", 1, "windows-1252")
dm, sname = ibs.ibs_distancematrix("etext/*.txt", 1, 15000, 1, 0, encoding="windows-1252")
```

The English plays among the examples of version 1.2.0 show what is at stake. Four of them spell
"Scæna" with a Latin-1 letter. On a computer whose system encoding is Big5, the byte of that
letter and the letter after it are read as one Chinese character, and SCÆNA becomes the two words SC
and A. Between the two readings, the distances over the first 15,000 words of the eleven plays
differ by up to 0.002 (1.2%).

Decoding was compared between the two languages byte by byte for Big5 (Microsoft's code page 950,
all 32,768 two-byte combinations, also those that are not characters) and for Windows-1252 (all 256
bytes). For other encodings the two languages use their own tables: valid text should come out the
same, but this was not tested.

Series (type 0) and FASTA files (type 2) are read as plain bytes; `encoding` does not apply to
them.

## Search terms for sets of files

`ibs_distancematrix` and `nonrandomness` take a search term:

- a file-name pattern such as `'*.txt'`, with or without a folder before it (`'data/Y*.txt'`), or
- a folder alone, for all its files.

`*` stands for any run of characters and `?` for one character. They belong to the file name, not
to the folder. The files are taken in the order of their names by character code (capitals before
small letters). The second output holds the names without the extension of the search term.

Which names a pattern matches follows MATLAB's `dir`, and the Python version imitates it. On
Windows this means: case is ignored (`*.txt` finds `B.TXT`), names that begin with a dot are
included, a pattern ending in `.*` also matches names without that dot (`*.*` is every file), and
`?` may stand for nothing before a dot. Square brackets have no special meaning. The imitation was
checked against MATLAB on Windows only (19 search terms in the tests). On other systems the Python
version takes `*` and `?` plainly and compares case as written.

## Characters outside the Basic Multilingual Plane

MATLAB holds text as UTF-16 code units, so a character outside the Basic Multilingual Plane (rare
Chinese characters of CJK Extension B and beyond, emoji) counts as two symbols. The Python version
counts the same way, to give the same numbers: in `wrf`, in `lengthlimit` and in `shuffle` such a
character is two symbols. Written text read as type 1 is not affected, because only the characters
with codes 19968 to 40959 are kept.

## The manual

`doc/IBS_Manual_V1.0.pdf` is the manual of version 1.2.0 (V1.0, 20 May 2014). Its tutorials use
the files in `example/`. One sentence was changed for this release: on page 3 the manual named the
GNU General Public License; it now names the BSD 3-Clause licence, the licence of this toolbox.
Everything else is as it was written in 2014, so read it with these differences in mind:

- **Installation.** Add the `matlab` folder to the path, not the toolbox with all its subfolders.
- **Folders.** A folder may stand before the file-name pattern (`'example/heartrate/*.txt'`); the
  current folder need not be changed.
- **Examples on page 32.** The two calls of `ibs_distancematrix` leave out `lengthlimit`. For
  6-symbol words write `ibs_distancematrix('*.txt',0,0,6,0)`, and for 3-symbol words with 100
  random orders `ibs_distancematrix('*.txt',0,0,3,100)`.
- **Trees.** Pass `squareform(dm)` to `linkage` (next section). `seqneighjoin` and `view`, which
  draw the phylogenetic trees of the tutorials, belong to the Bioinformatics Toolbox; the functions
  of this toolbox no longer need it.
- **Rank map.** `plot_rankcomparisonmap` now writes the words. The circles of the manual's figures
  are drawn with `labels` set to 0.
- **Genetic sequences** are turned into upper case.
- **Acknowledgements.** `isunicode.m` and `textscanu.m` are no longer part of the toolbox;
  `shuffle.m` is (see [Licence and credit](#licence-and-credit)).

Other changes are in [CHANGES.md](CHANGES.md).

## Trees

The distance matrix can be passed to any clustering routine.

```matlab
z = linkage(squareform(dm), 'average');       % Statistics and Machine Learning Toolbox
dendrogram(z, 0, 'Labels', sname, 'Orientation', 'left')
```

```python
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform
z = linkage(squareform(dm), "average")
dendrogram(z, labels=sname, orientation="left")
```

The tutorial in the manual of version 1.2.0 calls `linkage(dm, 'complete')` with the square
matrix. MATLAB then takes every row of the matrix as a data point and clusters the rows by their
Euclidean distances, which is not clustering by the IBS distances. On the ten heartbeat examples
the two calls give different merge heights, and the division into four clusters differs (the
division into two is the same). `squareform(dm)` passes the distances themselves.

## Tests

```
python tests/test_ibs.py                shared cases and properties
python tests/test_ibs.py example        also the outputs of version 1.2.0 on the example files (needs scipy)
```

```matlab
cd tests
test_ibs                      % shared cases
test_ibs('../example')        % also the outputs of version 1.2.0 on the example files
```

- `tests/reference/cross_vectors.json` holds 206 cases with their inputs (53 small files stored as
  bytes) and the answers of the Python version. Both test scripts run them, so the MATLAB test
  compares MATLAB with Python. `tests/make_cross_vectors.py` makes the file.
- `tests/reference/reference_fex120.mat` holds 79 outputs of the published code of version 1.2.0
  on its own example folder, the files now in `example/` (heartbeat series, 16 texts, Chinese
  texts, English plays, mitochondrial DNA): distance matrices, tables, sequences as fingerprints, and seeded random
  results. `tests/make_reference_fex120.m` makes the file from a copy of version 1.2.0.
- Seven of the cases draw the rank map and compare the words written on it; the Python test
  needs matplotlib for them.
- The Python test also checks properties: a distance worked out by hand, symmetry, zero distance
  of a sequence to itself, MATLAB's first random numbers.

Results on 25 December 2026 (Windows 10, system encoding Big5):

| | checks passed | largest numerical difference |
|---|---|---|
| Python 3.12.10, shared cases | 206 of 206 | 0 (its own answers) |
| Python, properties | 23 of 23 | 1.1e-16 |
| Python against version 1.2.0 | 56 of 56 | 5.3e-15 |
| MATLAB R2026a, shared cases (against Python) | 206 of 206 | 5.6e-16 |
| MATLAB against version 1.2.0 | 53 of 53 | 0 |

Both tests were also run on deliberately broken copies of the code (9 for Python, 11 for MATLAB:
tie order, number of shared words, weights, random order, decoding, file order and others). Every
broken copy failed.

On 26 December 2026 both tests were run again on the same computer, from the unpacked release
archive, with the same counts. Version 2.0 was also compared with the author's local copy of the
earlier MATLAB code on the five example sets: no value differed (CHANGES.md, "What was checked").

The stored outputs of version 1.2.0 were made on a computer whose system encoding is Big5. On a
computer with another system encoding, the comparisons that read the example texts that are not
UTF-8 are expected to differ.

## Limits kept from version 1.2.0

These rules are those of version 1.2.0 and were not changed.

- Written text is either alphabet text or character text, decided by the median character code.
  Alphabet text keeps the letters with codes 65 to 90, 97 to 122 and 192 to 591 (the Latin
  alphabet with accents). Character text keeps the codes 19968 to 40959 (Chinese characters). So
  Greek or Russian text comes out empty, as does Korean in Hangul, and Japanese keeps its kanji
  only.
- In alphabet text, digits and apostrophes separate words: "It's 2026" gives IT and S.
- A series file with several columns: the first column is used.
- A FASTA file: the first sequence is read (a warning tells when there are more).
- A word that holds a double quote is written to the CSV file as it is.
- A `lengthlimit` larger than a sequence is an error.

## The C program on PhysioNet

PhysioNet distributes a C program for heartbeat series, `ibs.c` (Information-Based Similarity
1.0.0). As read from its source (it was not run here), it follows another convention: all 2^m
possible words enter with their ranks, and the sum is divided by 2^m - 1, while the toolbox takes
the words found in both series and divides by their number. The two give different numbers for the
same data. This toolbox does not implement the convention of the C program.

The two conventions are also those of the two documents. The tutorial published with the C program
(Yang, Goldberger and Peng, 2004) writes the distance for binary words of length m as the sum over
all 2^m words, divided by 2^m - 1. The manual of version 1.2.0 (section 3.2) writes it as the sum
over the shared words, divided by their number, which is what the toolbox computes. When all 2^m
words occur in both series and get the same ranks, the toolbox's value is (2^m - 1)/2^m of the
other: 255/256 for m = 8. State which program you used when you report values.

## How to cite

Cite the paper for the kind of sequence you analyse, as the manual of version 1.2.0 asks, and name
the toolbox, its version and your settings (word length, random ranks) so that others can
reproduce your analysis.

- Heartbeat intervals and other time series: reference 1.
- Written text: reference 2.
- Genetic sequences: reference 3.
- The method in general: reference 4.

The toolbox:

> Yang AC. Information-based similarity (IBS) toolbox for MATLAB and Python, version 2.0.
> Laboratory of Precision Psychiatry, National Yang Ming Chiao Tung University and Taipei Veterans
> General Hospital; 2026. https://precisionpsychiatry.org/tools/

A machine-readable citation is in [CITATION.cff](CITATION.cff).

## References

1. Yang AC, Hseu SS, Yien HW, Goldberger AL, Peng CK. Linguistic analysis of the human heartbeat
   using frequency and rank order statistics. Phys Rev Lett 2003; 90: 108103.
   [doi:10.1103/PhysRevLett.90.108103](https://doi.org/10.1103/PhysRevLett.90.108103)
2. Yang AC, Peng CK, Yien HW, Goldberger AL. Information categorization approach to literary
   authorship disputes. Physica A 2003; 329: 473-483.
   [doi:10.1016/S0378-4371(03)00622-8](https://doi.org/10.1016/S0378-4371(03)00622-8)
3. Yang AC, Goldberger AL, Peng CK. Genomic classification using an information-based similarity
   index: application to the SARS coronavirus. J Comput Biol 2005; 12(8): 1103-1116.
   [doi:10.1089/cmb.2005.12.1103](https://doi.org/10.1089/cmb.2005.12.1103)
4. Peng CK, Yang AC, Goldberger AL. Statistical physics approach to categorize biologic signals:
   from heart rate dynamics to DNA sequences. Chaos 2007; 17: 015115.
   [doi:10.1063/1.2716147](https://doi.org/10.1063/1.2716147)

Two later studies of the laboratory that used the index, found in PubMed on 26 December 2026 (the
list is not complete):

- Yang AC, Tsai SJ, Hong CJ, Wang C, Chen TJ, Liou YJ, Peng CK. Clustering heart rate dynamics is
  associated with β-adrenergic receptor polymorphisms: analysis by information-based similarity
  index. PLoS One 2011; 6(5): e19232.
  [doi:10.1371/journal.pone.0019232](https://doi.org/10.1371/journal.pone.0019232)
- Chen TY, Zhu JD, Tsai SJ, Yang AC. Exploring morphological similarity and randomness in
  Alzheimer's disease using adjacent grey matter voxel-based structural analysis. Alzheimers Res
  Ther 2024; 16(1): 88.
  [doi:10.1186/s13195-024-01448-1](https://doi.org/10.1186/s13195-024-01448-1)

## Licence and credit

Copyright 2014-2026 National Yang Ming Chiao Tung University and Taipei Veterans General Hospital.
The toolbox is released under the [BSD 3-Clause License](LICENSE): it may be used, changed and
redistributed, in source or binary form and for any purpose, provided that the copyright notice and
the licence text are kept. Version 1.2.0 was published on File Exchange under a BSD licence in the
author's name.

**Third-party code.** `matlab/shuffle.m` is by Alexandros Leontitsis (Chaotic Systems Toolbox,
File Exchange 1597). It was adapted in version 1.2.0 and is included with his permission, for which
the manual thanks him. The Python function `shuffle` was written for this toolbox.

**Example files.** Their sources are given in [example/README.md](example/README.md).

Contact: Albert C. Yang, accyang@nycu.edu.tw
