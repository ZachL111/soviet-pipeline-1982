# Damaged forest at the site of the Soviet gas pipeline explosion of 10 March 1982

**Zachary J. Lewis** | Independent researcher

[zachthinksmedia@gmail.com](mailto:zachthinksmedia@gmail.com) | December 2026

[Read the paper](soviet-pipeline-1982.pdf) | [LaTeX source](soviet-pipeline-1982.tex) | [Verifier](verify.py) | [Data](data/README.md)

## Result

A [review of the CIA of April 1982](https://www.cia.gov/readingroom/docs/imagery%20analysis%20monthly%20%5B14842448%5D.pdf), released in 2016,
reports a strong explosion on a new gas pipeline between the Urengoy field and Perm on 10 March 1982 and names the place.
Only one stretch of 4 km on the map fits. It lies about 30 km south of the town of Ivdel in the northern Urals.

- Landsat images of August 1982, September 1982 and June 1983 show damaged forest on this stretch on both sides
  of the pipe, 19 to 27 ha with the larger part in the west, centred at 60.4220 N, 60.2625 E. The damage is not seen on 30 July 1981.
- The patch has the size that an ordinary burst of such a pipeline would leave.
- Images in snow show missing trees within about 200 m west of the pipe in early 1983. Farther out most trees still stood on both sides.
- We searched the two trunk lines from Urengoy for a much larger scar, such as the explosion of three kilotons in the summer of 1982 that
  Thomas C. Reed described might have left. Along 1,456 km there is none. About 1,850 km could not be judged.

What the images do not show:

- They show neither the cause nor the day. No usable image lies between 30 July 1981 and 5 August 1982.
- People worked at the same place in the same months and may have cut or burnt the forest. This is the strongest other explanation,
  and the patch reaches up to the edge of their pit.
- More than half of the darkness of the place is older.
- The measure that was fixed beforehand failed. The one used instead was made with the site in view, and other places along
  the lines change as much. The link rests on the place, which the text names, and on the position and size of the patch.
- Nothing here shows what Reed remembered, and nothing shows sabotage.

The thought that Reed's story goes back to an ordinary accident is not ours. V. Pchelintsev, a former KGB officer, [said in 2004](https://www.themoscowtimes.com/archive/kgb-veteran-denies-cia-caused-82-blast)
that the book appears to refer to an accident near Tobolsk in April 1982. [N. Dujmovic](https://www.cia.gov/resources/csi/static/The-Billion-Dollar-Spy.pdf)
wrote in 2016 that at least one gas pipeline disaster occurred in 1982, and [M. Trachtenberg](https://issforum.org/to/CIII-2) in 2024
that another blast of 1982 might have been the explosion Reed remembered. We found no earlier comparison of the CIA page with civilian satellite images, but one may exist.

## Files

| File | Contents |
|---|---|
| [soviet-pipeline-1982.pdf](soviet-pipeline-1982.pdf), [soviet-pipeline-1982.tex](soviet-pipeline-1982.tex) | The paper and its source |
| [verify.py](verify.py), [verification.txt](verification.txt) | Program that recomputes the numbers in the paper, and its recorded output |
| [requirements.txt](requirements.txt) | The one package that the program needs, NumPy |
| [data/](data/README.md) | Raw counts of 22 image pieces, the lines, values at points along the lines and tables, with sources and terms |
| [figures/](figures) | The images of Figure 1 |
| [SHA256SUMS](SHA256SUMS) | File hashes for this copy |

## Reproduction

### Rebuild the PDF

Use Tectonic or a standard pdfLaTeX installation. The sketch in Figure 1 and Figure 2 are drawn from tables in `data/` during the run.

```sh
tectonic soviet-pipeline-1982.tex
```

or

```sh
pdflatex -halt-on-error soviet-pipeline-1982.tex
pdflatex -halt-on-error soviet-pipeline-1982.tex
```

### Reproduce the numbers

Run the following with Python 3.9 or later:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -I -B verify.py
```

The program reads only the files in `data/`, compares the numbers with the values printed in the paper and takes a
few seconds. It fits the images of the site to each other and measures the patch from the raw counts. The places along the lines are
counted from values at every point. Some numbers are read from tables. Section 12 of the paper names them, and so does the end of the
output. Expected output is recorded in [verification.txt](verification.txt).

## Status and disclosure

This is a research preprint. It has not been reviewed by a human expert. Section 11 of the paper lists the limitations.

Zachary J. Lewis is the sole author. The author credits **Claude Opus 5.6** (Anthropic) as an AI research assistant.
AI tools searched the literature, wrote the programs, and prepared the manuscript under the author's direction.
A separate AI session, which knew the claimed place but had not opened our files, found the place and the patch again. It then went through our
files and corrected our first count of comparison places. A third session refereed the draft.

The code and the text are under the [MIT License](LICENSE). The data keep the terms of their sources, see
[data/README.md](data/README.md).
