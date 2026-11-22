# qmem: filament and domain memories for qubit control

Open-source models for a BRAC University (Nano-Bio-AI Lab) project with the University of Cambridge.

**Main question:** can a MoS2 filament memristor or an HZO ferroelectric domain device hold a qubit's gate voltage at 4 K with added noise below the qubit's intrinsic charge noise, and which one does it better? Alongside it: which quantum sensor can locate a filament inside a vertical 2D memristor?

## What is in here

| Folder | Contents |
|---|---|
| `src/qmem/devices` | Stochastic filament model (Ornstein–Uhlenbeck threshold, calibrated to Song et al. 2024) and a multi-grain HZO FeFET model (nucleation-limited switching) |
| `src/qmem/fields` | Biot–Savart field of a filament plus its electrode leads (magpylib, SI units) |
| `src/qmem/sensors` | hBN V_B- and NV parameters, shot-noise sensitivity, SNR |
| `src/qmem/inverse` | Parametric fit of filament position and current from a field map, with error bars |
| `src/qmem/qubit` | Random telegraph noise, T2* (Gaussian formula and time-trace simulation), charge-noise budget |
| `src/qmem/constants.py` | Every literature number, with its source |
| `scripts/` | Scripts that make each figure |
| `tests/` | Tests (run with `pytest`) |
| `data/` | Data format and the first datasets to add |
| `circuits/` | Verilog-A compact models and the OpenVAF + ngspice tool chain |
| `docs/roadmap.md` | Which module answers which research gap |

## Set up on Windows

### 1. Install the tools (once)
- **Git:** https://git-scm.com/download/win (keep the default options).
- **Miniconda:** https://docs.conda.io/projects/miniconda (choose "Just me").
- **VS Code** (recommended): https://code.visualstudio.com, then add the Python and Jupyter extensions.

### 2. Create the environment
Open **Anaconda Prompt**, go to this folder and run:
```
cd "%USERPROFILE%\Documents\Brac New Project\quantum-memory"
conda env create -f environment.yml
conda activate qmem
pytest
```
All tests should pass. Then make the first figure:
```
python scripts\fig_filament_share.py
```

**Without conda:** `python -m venv .venv`, then `.venv\Scripts\activate`, then `pip install -r requirements.txt` and `pip install -e .`

### 3. Put it on GitHub
1. On github.com, click **New repository**, name it `quantum-memory`, choose **Private** for now, and **do not** add a README, .gitignore or license (they are already here).
2. In Anaconda Prompt, inside this folder:
```
git init
git add .
git commit -m "Initial project scaffold"
git branch -M main
git remote add origin https://github.com/<your-username>/quantum-memory.git
git push -u origin main
```
3. On GitHub, open **Settings → Collaborators** to add your supervisor and the Cambridge contact.

The GitHub Actions workflow in `.github/workflows/tests.yml` runs the tests on every push.

## Working rules
- Every number in `constants.py` carries its source.
- Every figure comes from a script in `scripts/`, never from a notebook alone.
- PDFs of papers stay out of the repository (they are ignored by `.gitignore`).
- Raw data stays in `data/raw/` and is not committed; processed data follows `data/README.md`.

## License
MIT. Device data from Cambridge remain theirs; models and code are released openly under joint authorship.
