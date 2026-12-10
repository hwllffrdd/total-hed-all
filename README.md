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

## 2. Run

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

## 3. Use

- **One sample:** choose the alleles and click *Calculate HED*.
- **Many samples:** upload a CSV or TSV file and click *Upload and Calculate*.
  The accepted formats are listed on the page under *Supported formats*.

Results can be downloaded as CSV. The method is explained on the *About* page.
