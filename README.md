# How Target Density and Encounter Routing Shape the Onset and Size of Debris Cascades

**Mark M. Bailey · DataField Intelligence**  
Code and aggregate synthetic data for research preprint.

This repository reproduces the deterministic checks and both figures in the preprint. The model asks how rearranging a fixed inventory across four regions changes the onset of a cascade and the regional losses after escape. Its densities are synthetic. They do not estimate a critical density for an orbital shell.

## Quick start

Run these commands from the repository root. The reference environment used Python 3.12.16, SymPy 1.14.0 and Matplotlib 3.10.8.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

For Windows PowerShell, create the environment with `py -3.12 -m venv .venv` and activate it with `.\.venv\Scripts\Activate.ps1`. Run the same installation command and scripts after activation.

```bash
python checks/takeoff.py
python checks/severity.py
python checks/fixed_density.py
python checks/alignment.py
python checks/pilot.py
```

The first three commands print results to the terminal. Compare them with the corresponding text files in [checks/expected](checks/expected/). The final two commands write or replace `alignment.pdf` and `pilot.pdf` in the repository root. Neither requires a display or a LaTeX installation. No command generates stochastic histories.

## Which script reproduces each result?

| Script | Preprint | What to look for |
| --- | --- | --- |
| [takeoff.py](checks/takeoff.py) | Tables 1 and 2 | Critical vectors, the six-fragment takeoff slope and the frozen survival probabilities at mean density 1.10. The two `pi_at_1.10` values round to 0.8030 and 0.6450. |
| [severity.py](checks/severity.py) | Table 3 | Exact algebra and bounds for conditional loss slopes. Each arm measures excess above its own threshold. |
| [fixed_density.py](checks/fixed_density.py) | Tables 2 and 4, Appendix D | Stock and loss intervals at 1.10, including the bound on later hits. The output calls the integration endpoint `T0`, denoted by `T` in the paper. |
| [alignment.py](checks/alignment.py) | Figure 1, Eq. (7) | Thresholds for dense-together, dense-split and uniform stocks, evaluated from the analytical formula. |
| [pilot.py](checks/pilot.py) | Figure 2, Appendix E | Six archived cells at mean density 0.80 with dense regions together. The script plots the saved proportions and confidence limits. |

Only the severity check uses SymPy. The two figure scripts use Matplotlib. The takeoff and fixed-density checks use the Python standard library. The deterministic scripts specify their parameters in code. Editing the design files does not change those calculations.

## Reading the frozen pilot

The [model](checks/model.json), [pilot design](checks/pilot.json) and [protocol](checks/protocol.md) document the original experiment. The [cell summary](checks/pilot_summary.csv) has one row per combination of two stock profiles, two routing rules, seven mean densities and three regional volumes. Each of the 84 cells contains 500 independent starts. The [audit record](checks/audit.json) reports 42,000 completed histories and zero censored histories.

Both arms start with six fragments in region 0 using paired routing. In `MM` (M/M), descendants also use paired routing. In `MD` (M/D), descendants use distributed routing. The `unequal` profile places the dense regions together, with relative stocks (1.5, 1.5, 0.5, 0.5). The dense-split layout appears only in the analytical comparison.

| CSV fields | Meaning |
| --- | --- |
| `job`, `profile`, `arm`, `V`, `a`, `N`, `n`, `censored` | Cell ID, stock layout, routing arm, volume per region, mean density, total initial targets (4aV), starts and censored histories. |
| `mean`, `sd`, `mcse`, `median`, `p90` | Mean, sample standard deviation, Monte Carlo standard error, median and 90th percentile of the final fraction hit across all starts. |
| `B`, `early`, `median_hits_at_B` | Live-count barrier, proportion reaching it and median cumulative hits at passage among those reaching it. The median is blank when no history reaches the barrier. |
| `p02`, `p05`, `p10` | Proportions of all starts that hit at least 2%, 5% or 10% of initial inventory. |
| `_count`, `_lo`, `_hi` | Event counts and pointwise 95% interval endpoints. Proportions use Wilson intervals. The mean uses a Student t interval. |
| `rho`, `pi`, `early_minus_pi` | Spectral radius of the frozen descendant matrix, survival probability for the six starting fragments and the observed early proportion minus that probability. |

The pilot recorded first passage to $B=\lceil 6N^{1/4}\rceil$ live fragments, including surviving originals. The proof uses $\lceil V^{1/3}\rceil$. The inventory cutoffs describe finite populations. The near-threshold laws take volume to infinity at fixed positive excess before letting the excess approach zero.

## Provenance and scope

The 13 files under `checks/` are unchanged from the v0.9 source package. [SHA256SUMS](SHA256SUMS) records their byte-level digests. To verify an unmodified extraction on Linux, run `sha256sum -c SHA256SUMS` from the repository root. On macOS use `shasum -a 256 -c SHA256SUMS`.

The public copy of the D0_v0.1 protocol omits one contextual sentence about randomization. The design, seed rule, stopping rule and outcomes are unchanged. The original protocol's SHA-256 digest is `931ce532031cc47b0a9f2ca190c3c18a3962d8659351ba9839f578361c358765`.

The archived summaries reproduce Figure 2 without rerunning the pilot. The simulator, individual histories and event ledger are outside this release. The ledger hash in the audit record identifies the original archive. No orbital observations were used.
