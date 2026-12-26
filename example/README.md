# Example files

These are the example files of version 1.2.0 of the toolbox (2014), byte for byte as the
laboratory holds them. The tutorials of the manual (`../doc/IBS_Manual_V1.0.pdf`, chapter 4) and
the quick start of the main README use them, and the stored outputs of version 1.2.0 in
`../tests/reference/` were computed from them.

| Folder | Files | Content | Source, as the manual gives it |
|---|---|---|---|
| `heartrate` | 10 | Series of intervals between heartbeats, one value per line: five healthy young subjects (`Y01` to `Y05`) and five patients with congestive heart failure (`CHF01` to `CHF05`) | PhysioNet (<https://physionet.org/>); used in reference 1 of the main README |
| `16 texts demo` | 16 | English texts by eight authors | The set of texts of Tweedie and Baayen (1998) |
| `ctext` | 12 | The Dream of the Red Chamber (紅樓夢), chapters 1 to 120, ten chapters in a file; encoded in Big5 | Online resource of Yuan Ze University, Taiwan (2002) |
| `etext` | 11 | Plays: five by Shakespeare (Coriolanus, Cymbeline, Macbeth, The Tempest, The Winter's Tale), four by John Fletcher (Bonduca, The Wild-Goose Chase, The Womans Prize, Valentinian) and two attributed to both (Henry VIII, Two Noble Kinsmen) | Not stated in the manual |
| `mtDNA` | 17 | Mitochondrial genomes of 17 mammals, in FASTA format | GenBank; the first line of each file holds its accession number |

Tweedie FJ, Baayen RH. How variable may a constant be? Measures of lexical richness in
perspective. Computers and the Humanities 1998; 32: 323-352.

## Things to know

- **Encodings.** The files of `ctext` are Big5 and four plays of `etext` hold Latin-1 letters.
  Without a named encoding such files are read in the encoding of the computer, so name it to get
  the same result everywhere: `'Big5'` for `ctext`, `'windows-1252'` for `etext` (main README,
  "Text files and their encoding").
- **Stray bytes.** Six plays of `etext` (Coriolanus, Cymbeline, Henry VIII, Macbeth, The Tempest,
  The Winter's Tale) end in a block of zero bytes, and in five of them 512 to 3,072 further bytes
  follow that are not part of the play. Read as text, these bytes add a few spurious words. The
  files are kept as they are because the outputs of version 1.2.0 were computed from them.
- **Line endings** differ between the files and are kept. `.gitattributes` tells git not to
  convert them.

## Accession numbers of the mitochondrial genomes

| File | Species | Accession |
|---|---|---|
| `Cat.fasta` | Felis catus | U20753.1 |
| `Cattle.fasta` | Bos taurus | AB074968.1 |
| `Chimpanzee.fasta` | Pan troglodytes | X93335.1 |
| `Fin whale.fasta` | Balaenoptera physalus | X61145.1 |
| `Gibbon.fasta` | Hylobates lar | X99256.1 |
| `Gorilla.fasta` | Gorilla gorilla | X93347.1 |
| `Gray seal.fasta` | Halichoerus grypus | X72004.1 |
| `Harbor seal.fasta` | Phoca vitulina | X63726.1 |
| `Horse.fasta` | Equus caballus | X79547.1 |
| `House mouse.fasta` | Mus musculus | AY533105.1 |
| `Human.fasta` | Homo sapiens | AF346972.1 |
| `Opossum.fasta` | Didelphis virginiana | Z29573.1 |
| `Orangutan.fasta` | Pongo pygmaeus | D38115.1 |
| `Platypus.fasta` | Ornithorhynchus anatinus | X83427.1 |
| `Rat.fasta` | Rattus norvegicus | X14848.1 |
| `Wallaroo.fasta` | Macropus robustus | Y10524.1 |
| `White rhinoceros.fasta` | Ceratotherium simum | Y07726.1 |
