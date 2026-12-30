# Clemson UAV Nitrogen Trials — Multispectral Crop Stress & Variable-Rate N Pipeline

**Author:** Jennifer Ellen Jones, M.S. (FAA Part 107 Remote Pilot)  
**Domain:** Precision Agronomy · UAV Multispectral Remote Sensing (`NDVI` / `NDRE`) · Variable-Rate Nitrogen (VRN)

## Overview

`clemson-uav-nitrogen` implements a reproducible agronomic analysis and prescription workflow modeled on **3 replicated Southeastern corn trial locations (480 plots total)** across Coastal Plain and Piedmont soil environments.

Because red-band `NDVI` saturates rapidly once V8–V10 corn Leaf Area Index ($\text{LAI}$) exceeds $3.0$, this pipeline derives **Normalized Difference Red-Edge (`NDRE`)** from calibrated 5-band UAV imagery ($730\text{ nm}$ Red-Edge and $840\text{ nm}$ NIR), normalizes plot reflectance against in-block non-limiting **High-N Reference Strips** to account for hybrid and soil-background differences, and translates canopy **Nitrogen Sufficiency Index ($\text{NSI}$)** values into variable-rate UAN side-dress prescriptions.

---

## Agronomic Equations

### 1. Red-Edge Spectral Index & Sufficiency Normalization
$$\text{NDRE} = \frac{\rho_{\text{NIR}} - \rho_{\text{RedEdge}}}{\rho_{\text{NIR}} + \rho_{\text{RedEdge}}}, \qquad \text{NSI}_{i,b} = \frac{\text{NDRE}_{i,b}}{\text{NDRE}_{\text{Ref}, b}}$$

### 2. Quadratic-Plateau Grain Yield Response
Grain yield $Y$ ($\text{bu/ac}$ at $15.5\%$ moisture) as a function of plant-available nitrogen $N$ ($\text{lb N/ac}$) is estimated via non-linear least squares (`scipy.optimize.curve_fit`):

$$Y(N) = \begin{cases} a + bN + cN^2, & N < N_{\text{crit}} \\ a + bN_{\text{crit}} + cN_{\text{crit}}^2, & N \ge N_{\text{crit}} \end{cases}, \qquad c = -\frac{b}{2N_{\text{crit}}}$$

---

## Replication & Unit Tests

```bash
git clone [https://github.com/jenniferellenjones/clemson-uav-nitrogen.git](https://github.com/jenniferellenjones/clemson-uav-nitrogen.git)
cd clemson-uav-nitrogen
pip install -r requirements.txt

# Run automated agronomic invariant tests
pytest -v

# Execute 480-plot analysis and write CSV tables to ./output/
python uav_nitrogen_trials.py
```

### Generated Datasets (`./output/`)
- `clemson_480plot_uav_nitrogen_data.csv` — Plot-level V8 `NDVI`, `NDRE`, `NSI`, prescribed side-dress N ($\text{lb/ac}$), harvest yield ($\text{bu/ac}$), and Nitrogen Use Efficiency ($\text{bu/lb N}$).
- `treatment_agronomic_summary.csv` — Treatment means comparing Zero-N Check, High-N Reference, Grower Uniform ($210\text{ lb N/ac}$), and UAV `NDRE` Variable-Rate Nitrogen.
