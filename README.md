# The Henan flood of August 1975 in satellite data

**Zachary J. Lewis** | Independent researcher

[zachthinksmedia@gmail.com](mailto:zachthinksmedia@gmail.com) | December 2026

[Read the paper](henan-flood-1975.pdf) | [LaTeX source](henan-flood-1975.tex) | [Verifier](verify.py) | [Data](data/README.md)

![The district west of Zhoukou before, during and after the flood](figures/lake.png)

## Result

In August 1975 the rain of Typhoon Nina broke the Banqiao dam and dozens of others in the Chinese province of
Henan. It was one of the deadliest floods on record. Two American satellites recorded it, and a third has a signal
that fits.

- A picture of Landsat 2 from 22 August 1975 has a lake of about 158 square kilometres west of the town of
  Xihua. Villages stand in it as islands. It is absent on 29 June and on 9 September.
- In 44 usable pictures of the place from 1973 to 1983 the lake appears once.
- A newspaper account of 2009 describes a flood in this district after the Sha river broke its dike. The water is
  not from the Banqiao reservoir.
- On the night of 22 August 1975 Nimbus 5 measured a cold zone in the microwave, the sign of open water and soaked
  ground. It lies around this lake and on the plain of the Hong and Ru rivers below the Banqiao dam.
- On four nights from 22 to 30 August this plain is 13.2 to 24.1 kelvins colder, relative to the plain farther
  north, than on 17 nights of August and early September 1973 and 1974. The lowest of those nights is 6.2 kelvins
  below the others.

The coarser radiometer of Nimbus 6 shows a drop at the same place. Drops as deep came in three other cases after
heavy rain, so this signal cannot stand alone. One of the tests fixed beforehand failed for this reason. By those
rules the verdict was undetermined and nothing was to be published. The author set that rule aside, see Section 5 of
the paper.

We found no earlier satellite study of this flood. A spy satellite photograph of the broken dam from December 1975 has been
[published](https://spacefromspace.com/declassified-satellite-images/zhumadian-china-19751217-d3c1211-100084a042/). Chinese journals that are closed to search engines were not covered.

## Files

| File | Contents |
|---|---|
| [henan-flood-1975.pdf](henan-flood-1975.pdf), [henan-flood-1975.tex](henan-flood-1975.tex) | The paper and its source |
| [verify.py](verify.py), [verification.txt](verification.txt) | Program that recomputes the numbers in the paper, and its recorded output |
| [requirements.txt](requirements.txt) | The two packages that the program needs, NumPy and SciPy |
| [data/](data/README.md) | Landsat pixels, microwave maps, rain and river lines, with sources and terms |
| [figures/](figures) | The two figures |
| [programs/](programs/README.md) | Programs that lead from the original files to the data |
| [record/](record) | The rules written before the comparison data were opened, and the outcome of each test |
| [SHA256SUMS](SHA256SUMS) | File hashes for this copy |

## Reproduction

### Rebuild the PDF

```sh
tectonic henan-flood-1975.tex
```

or

```sh
pdflatex -halt-on-error henan-flood-1975.tex
pdflatex -halt-on-error henan-flood-1975.tex
```

### Reproduce the numbers

Run the following with Python 3.9 or later:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -I -B verify.py
```

The program reads only the files in `data/`, compares the numbers with the values printed in the paper and takes a
few seconds. Expected output is recorded in [verification.txt](verification.txt).

## Status and disclosure

This is a research preprint. It has not been reviewed by a human expert. Section 6 of the paper lists the limitations.

Zachary J. Lewis is the sole author. The author credits **Claude Opus 5.6** (Anthropic) as an AI research assistant.
AI tools carried out the archive searches, wrote the programs, and prepared the manuscript under the author's direction.

The code and the text are under the [MIT License](LICENSE). The data keep the terms of their sources, see
[data/README.md](data/README.md).
