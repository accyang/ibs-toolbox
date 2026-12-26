# Changes from File Exchange version 1.2.0 to version 2.0

Version 2.0, 25 December 2026. The base is the code published on MATLAB Central File Exchange
(46691, version 1.2.0, 22 May 2014): the 15 files of `ibs/main`.

Two aims decided every change:

1. the same results as version 1.2.0 wherever version 1.2.0 gives a result;
2. the same results in MATLAB and in Python.

## Results that differ from version 1.2.0

On the example folder of version 1.2.0, every result compared is the same (see "What was
checked"). Results differ in the cases below. Each row except the last two was produced by running
the published code and version 2.0 side by side in R2026a.

| Case | Version 1.2.0 | Version 2.0 |
|---|---|---|
| two sequences share one or two words | the distance is divided by 3 | divided by the number of shared words |
| text file with a UTF-16 big-endian mark | read as little-endian: wrong characters | read correctly |
| text file with a byte-order mark and a tab in the text | error | read |
| Chinese text with a byte-order mark and lines of unequal length | can be taken for alphabet text and come out empty | read as Chinese |
| first line of a file holds a tab | classed as binary (type 9) | classed by its content |
| first line of a file is a MATLAB expression | evaluated by `str2num`: a function named there is called if it returns a value, and a line such as `pi` or `rand` makes the file a series | never evaluated; only numbers make a series |
| series file without an extension | `load` cannot read it | read |
| files in another folder | error: only the current folder worked | read (`'data/*.txt'`) |
| FASTA file with several sequences | a cell array in which every sequence counts as one symbol | the first sequence, with a warning |
| FASTA sequence with lower-case letters | the case is kept: `a` and `A` are different symbols, and a sequence shares no word with its own upper-case copy | turned into upper case |
| table of one or two words given to `wrf2csv` | error | written |
| `lengthlimit` beyond a sequence | index error | error naming the file |
| rank map | a circle for every shared word | the words themselves; circles with `labels` 0 |
| printed messages | | spelling corrected; progress as "Percent completed: 10 20 ... 100" |

A text file with a byte-order mark, no tab and lines of similar length is read the same by both.

## MATLAB, file by file

**Code unchanged:** `binmapping.m`, `lang_type.m`, `text_preprocessing.m`.

**`ibs.m`**
- `n = length(wrf1)` is now `n = size(wrf1,1)`. `length` of a table with one or two rows is 3, the
  number of its columns, so a distance over one or two shared words was divided by 3.

**`wrf.m`, `ibs_symbolicseq.m`**
- `random_rank` may be left out (default 0). Nothing else.

**`shuffle.m`**
- `s1 = randperm(n)` is now `[~,s1] = sort(rand(1,n))`. In R2026a the two give the same order and
  leave the generator in the same state (74 of 74 comparisons, n up to 1,000,000), so the
  surrogates are unchanged. Written this way, the Python version can draw the same order.

**`readsignal.m`**
- New optional third argument `encoding`.
- Text is decoded by the private function `readtextfile`, by the rule in the README. It replaces
  `fileread`, `isunicode` and `textscanu`. A file without a byte-order mark is read as before.
  Version 1.2.0 read a file with a mark line by line, padded the lines with spaces to the same
  length and took the language from the padded text; the spaces could outnumber the characters.
- FASTA files are read by the private function `readfasta`, not by `fastaread` of the
  Bioinformatics Toolbox. It returns the first sequence as `fastaread` does (the 17 mitochondrial
  examples give the same sequences).
- A FASTA sequence is turned into upper case, as in the author's local copy of 2020; the file on
  File Exchange kept the case (the author's decision of 25 December 2026). The 17 mitochondrial
  examples hold upper-case letters only, so their results are the same either way.
- Series are read with `load(filename,'-ascii')`, so the extension of the file no longer matters.
- An unknown type is an error.

**`checkfiletype.m`**
- New optional second argument `encoding`. The first non-empty line is taken from the decoded
  text.
- The line is tested for numbers by a pattern (private function `isnumericline`), not by
  `str2num`, which evaluates the line as a MATLAB expression.
- The test for control characters compared positions in the line with 9, 10 and 13 where it meant
  character codes. It now compares codes, so a tab no longer marks a text as binary.

**`ibs_distancematrix.m`, `nonrandomness.m`**
- New optional last argument `encoding`.
- The files are listed by the private function `listfiles`: the search term may hold a folder, a
  folder alone takes all its files, and the files are sorted by name. Version 1.2.0 opened the bare
  names, so it worked in the current folder only.
- `ibs_distancematrix` reads every file once, and with `random_rank` 0 it makes every table once.
  Version 1.2.0 read the second file of every pair again. The pairs are taken in the same order as
  before, so the random numbers are used in the same order.
- A `lengthlimit` beyond the length of a sequence is reported with the name of the file.
- Messages: "tupple" and "Shuffeled" corrected; the line about random ranks is printed for any
  number of repeats (version 1.2.0 printed it for 1 only); progress is printed on one line in
  steps of 10 ("Percent completed: 10 20 ... 100") in place of the counter with backspaces.
- `nonrandomness` reads the series with `load(...,'-ascii')`.

**`plot_rankcomparisonmap.m`**
- The words are written on the map at their ranks, as in the author's local copy of 2024 (size
  14, tick labels in Calibri; a word whose rank reaches the limit of the axes is not written).
  The published file drew a circle for every word; the new fourth argument `labels` set to 0
  draws the circles. The words are written as they are (`'Interpreter','none'`).
- The diagonal is drawn with `line`, not with `refline` of the Statistics Toolbox.
- `maxrank` may be left out (default 0). Numeric tables are accepted, as in `ibs`.

**`wrf2csv.m`**
- The rows are counted with `size(swrf,1)`, not `length(swrf)` (the same defect as in `ibs.m`).
- The output argument, which was declared but never set, is removed.
- The file is opened as UTF-8.

**New private functions** (`matlab/private`): `readtextfile.m`, `readfasta.m`, `isnumericline.m`,
`listfiles.m`.

**Not carried over:** `isunicode.m`, `textscanu.m`. Nothing calls them any more.

**Headers:** the help text of every function was extended and has a "Ver 2.0" line. The "Ver
1.0" line, the affiliation and the e-mail line follow the published headers (compared file by
file), with the author's present address, accyang@nycu.edu.tw. `shuffle.m` keeps the contact
lines of its first author as published.

## Python

`python/ibs.py` is new. It follows the MATLAB code line by line where the result depends on it:

- the order of words (by UTF-16 code unit, as MATLAB sorts character vectors) and the order of
  tied words;
- MATLAB's random numbers (`rand` and `randperm` after `rng(seed,'twister')`);
- MATLAB's `upper`, `load`, `fastaread`, `num2str` and `dir` as far as the toolbox uses them;
- MATLAB's decoding of text, also of bytes that are not characters, for Big5 and Windows-1252.

Additions that MATLAB does not have: `ibs.rng(seed)`, and the keywords `rng=` and `verbose=`.

## What was checked

All on one computer (Windows 10, system encoding Big5), 25 December 2026.

1. **Published code against the author's local copy.** The 15 published files were compared with
   the local copy by a fingerprint of their code lines: 13 are the same. `readsignal.m` and
   `plot_rankcomparisonmap.m` differ (see "Settled with the author").
2. **Version 1.2.0 as the reference.** The published code was run in R2026a on its example folder
   and 79 outputs were stored (`tests/reference/reference_fex120.mat`).
3. **MATLAB version 2.0 against version 1.2.0:** 53 of 53 comparisons the same, with no numerical
   difference at all.
4. **Python against version 1.2.0:** 56 of 56 the same; largest numerical difference 5.3e-15.
5. **MATLAB against Python:** 206 of 206 shared cases the same; largest numerical difference
   5.6e-16.
6. **The tests themselves:** 9 deliberately broken copies of the Python code and 11 of the MATLAB
   code were run; the tests failed on every one.
7. **Decoding:** Python against MATLAB for all 32,768 two-byte combinations of Big5 and all 256
   bytes of Windows-1252: no difference.
8. **MATLAB version 2.0 against the author's local copy of the earlier code** (26 December 2026,
   a comparison that is not among the stored tests): the distance matrices of the five example
   sets with the defaults (422 pairs of files), and ten further results with other word lengths,
   a length limit, random ranks and surrogates from fixed seeds. No value differed.
9. **The tests again** (26 December 2026), from the unpacked release archive: Python 285 of 285,
   MATLAB 259 of 259 checks.

Not checked: any MATLAB release other than R2026a (R2023b is installed on the test computer but
does not start, with error 0xc0000020, also for `disp(version)`); GNU Octave; Linux and macOS; a
system encoding other than Big5.

## Settled with the author on 25 December 2026

- A FASTA sequence is turned into upper case, as in the author's local copy of 2020.
- The rank map writes the words, as in the author's local copy of 2024, with `labels` 0 for the
  circles of the published file.
- The headers carry the e-mail address accyang@nycu.edu.tw.
- The version number is 2.0.
- The licence is a BSD licence, as on the File Exchange page of version 1.2.0. File Exchange
  accepts only the BSD licence for code uploaded directly (File Exchange licensing pages, read
  25 December 2026). The copyright line was set on 26 December (below).

## Settled with the author on 26 December 2026

- **Examples and manual.** The example files and the manual of version 1.2.0 are part of the
  release (`example/`, `doc/IBS_Manual_V1.0.pdf`). The example files are copied byte for byte.
- **Licence.** BSD 3-Clause, with the author's present institutions as the copyright holders:
  "Copyright (c) 2014-2026, National Yang Ming Chiao Tung University and Taipei Veterans General
  Hospital" (file `LICENSE`, which replaces `license.txt`). Version 1.2.0 carried "Copyright (c)
  2014, Albert Yang" on File Exchange.
- **The manual's sentence on the licence.** The manual named the GNU General Public License,
  version 3 (page 3). In the copy in `doc/` that sentence now reads "the toolbox is published
  under the BSD 3-Clause license (see the file LICENSE)". Nothing else in the manual was changed;
  the README lists where version 2.0 differs from it.
- **Contact.** The e-mail address stays accyang@nycu.edu.tw.
- **`shuffle.m`** stays in the toolbox and is marked as third-party code, in its header and in the
  README: it is from the Chaotic Systems Toolbox by Alexandros Leontitsis (File Exchange 1597),
  whose page shows no licence, and the manual of version 1.2.0 says it is included with its
  author's permission.

## Open points for the author

1. **Language rules.** Greek, Russian and Korean text comes out empty and Japanese keeps its kanji
   only (README, "Limits kept from version 1.2.0"). The rules were kept so that results stay the
   same.
2. **The manual's tree.** `linkage(dm,'complete')` in the tutorial clusters the rows of the matrix
   by their Euclidean distances, not by the IBS distances (README, "Trees").
3. **Example files.** Six of the English plays (Coriolanus, Cymbeline, Henry VIII, Macbeth, The
   Tempest, The Winter's Tale) end in a block of zero bytes, and their sizes are exact multiples of
   4,096 bytes. In five of them, 512 to 3,072 further bytes follow that are not part of the play
   (in Henry VIII a fragment of a web page; Macbeth has the zero bytes only). Read as text, these
   bytes add spurious words at the end of a play. Four other plays (Bonduca, The Wild-Goose Chase,
   The Womans Prize, Valentinian) hold Latin-1 letters, which a Big5 computer reads differently
   (README, "Text files and their encoding"). The files are released as they are, because the
   stored outputs of version 1.2.0 were computed from them.
4. **The manual's examples on page 32** call `ibs_distancematrix('*.txt',0,6,0)` and
   `ibs_distancematrix('*.txt',0,3,100)`, which leave out `lengthlimit` (README, "The manual").
5. **The C program on PhysioNet** follows another convention (README). It is not implemented.
   The tutorial published with it divides the sum over all 2^m words by 2^m - 1; the manual of
   version 1.2.0 divides the sum over the shared words by their number, as the code does.

## Added on 26 December 2026, for publication

No line of code was changed after 25 December 2026. Two comments were: the header of `shuffle.m`
(marked as third-party code) and the copyright line at the top of `python/ibs.py`. Added around
the code:

- `example/` with a README on the sources of the files, and `doc/IBS_Manual_V1.0.pdf`;
- `LICENSE` in place of `license.txt`;
- `CITATION.cff`, and "How to cite" with the DOIs of the references in the README;
- `pyproject.toml`, so that `pip install .` installs the module `ibs` (distribution name
  `ibstoolbox`);
- the README sections "Install" and "The manual", and the two checks of 26 December 2026 under
  "What was checked";
- the open point on the example files was corrected after the files were examined byte by byte.
