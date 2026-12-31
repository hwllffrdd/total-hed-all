# Total HED-all

A calculator of HLA Evolutionary Divergence (HED) for HLA-A, -B, -C, -DRB1,
-DQB1, -DPB1, -DQA1 and -DPA1. It runs on your own computer and you use it in
your web browser.

## 1. Install

You need [Python](https://www.python.org/downloads/) 3.10 or newer.

Download Total HED-all, open a terminal in its folder, and run:

**Windows**

```
py -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt
```

**macOS / Linux**

```
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

You only need to do this once.

## 2. Reference data

Total HED-all needs the IPD-IMGT/HLA protein alignments. They are not
included here: the IPD-IMGT/HLA Database asks that its data be linked
rather than mirrored, so you download them yourself, once.

Get these eight files from
<https://github.com/ANHIG/IMGTHLA/tree/3640/alignments>:

```
A_prot.txt     B_prot.txt     C_prot.txt     DRB1_prot.txt
DQB1_prot.txt  DPB1_prot.txt  DQA1_prot.txt  DPA1_prot.txt
```

Save them unchanged into the `hed/data/` directory.

Use the branch for release **3.64.0** as linked above. The application
checks its sequences against stored reference values when it starts, and
will refuse to run if a different release has moved any sequence window.

The IPD-IMGT/HLA data are copyright of the IPD-IMGT/HLA Database and are
distributed under a Creative Commons Attribution-NoDerivs licence. Please
cite Barker et al. (2026) when you use them.

## 3. Run

**Windows**

```
.venv\Scripts\python app.py
```

**macOS / Linux**

```
.venv/bin/python app.py
```

Then open <http://127.0.0.1:5050> in your web browser.

To stop the app, press **Ctrl+C** in the terminal.

## 4. Use

- **One sample:** choose the alleles and click *Calculate HED*.
- **Many samples:** upload a CSV or TSV file and click *Upload and Calculate*.
  The accepted formats are listed on the page under *Supported formats*.

Results can be downloaded as CSV. The method is explained on the *About* page.

## 5. Licence

The source code in this repository is released under the MIT licence
(see `LICENSE`).

The repository also redistributes reference data that are **not** covered
by that licence:

- Peptide-binding-domain and antigen-binding-site sequence files and the
  Grantham distance matrix from the granthamdist package
  (Pierini & Lenz, 2018; https://sourceforge.net/projects/granthamdist/).
  The package asks that Pierini & Lenz (2018) be cited for results derived
  from these files.
- Protein and nucleotide alignments from the IPD-IMGT/HLA Database,
  release 3.64.0 (https://www.ebi.ac.uk/ipd/imgt/hla/), subject to that
  database's own terms of use.

These files remain under their original terms. The MIT licence applies to
the code only.
