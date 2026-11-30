# power_flow.py — Gauss-Seidel Power Flow Solver

A Python port of Chapman's `power_flow` MATLAB program. It reads a text description of a power system (buses and transmission lines), builds the bus admittance matrix (Ybus), solves the power-flow problem with the Gauss-Seidel method, and reports bus voltages, line flows, line losses, and voltage/rating alerts.

The included example models a future operating condition of the **Ozzie Outback Electric Power (OOEP)** system: 5 buses and 6 lines.

Original conversion from Matlab was provided by PSU ECE student Theresa Nguyen.
ResultsTable.csv code block was developed by PSU ECE student Bryn King.

## Files

| File | Description |
|---|---|
| `power_flow.py` | The solver. |
| `OOEP_Initial.txt` | Example input file (5-bus OOEP system). |
| `ResultsTable.csv` | Output table written by the program each time it runs. |
| `OOEPC.zip` | `power_flow.py` and `OOEP_Initial.txt` packaged together. |

## Requirements

- Python 3.8 or later
- [NumPy](https://numpy.org/)
- [pandas](https://pandas.pydata.org/)

```bash
pip install numpy pandas
```

## Usage

```bash
python power_flow.py OOEP_Initial.txt
```

The only argument is the path to the input file. If you leave it out, the program prints a usage message and exits.

## Input file format

The input is a plain-text file with one record per line. Fields are separated by whitespace. Lines starting with `%` are comments, and blank lines are ignored. Keywords are not case-sensitive.

### `SYSTEM` (exactly one)

```
SYSTEM  name  baseMVA  v_tol
```

| Field | Meaning |
|---|---|
| `name` | Case name shown in the report (no spaces) |
| `baseMVA` | System MVA base used for per-unit conversion |
| `v_tol` | Voltage tolerance in pu. A bus is flagged if \|V\| < 1 − v_tol or \|V\| > 1 + v_tol |

The `SYSTEM` line must come **before** any `BUS` lines, because bus powers are converted to per unit as they are read.

### `BUS` (one per bus)

```
BUS  name  type  volts  Pgen  Qgen  Pload  Qload  Qcap
```

| Field | Units | Meaning |
|---|---|---|
| `name` | — | Bus name (no spaces); `LINE` records refer to buses by this name |
| `type` | — | `SL` = slack, `PV` = generator (voltage-controlled), `PQ` = load |
| `volts` | pu | Voltage magnitude. Fixed for `SL` and `PV` buses; initial guess for `PQ` buses |
| `Pgen`, `Qgen` | MW, MVAR | Generation. `Qgen` is ignored for `SL` and `PV` buses because the solver computes it |
| `Pload`, `Qload` | MW, MVAR | Load |
| `Qcap` | MVAR | Shunt capacitor injection (a constant MVAR, not voltage dependent) |

Rules checked when the file is read:
- There must be exactly one `SL` bus.
- A bus with nonzero `Pgen` or `Qgen` must be of type `SL` or `PV`.
- Fields left off the end of the line default to 0. If `volts` is missing, it defaults to 1.0.

### `LINE` (one per transmission line)

```
LINE  from  to  Rse  Xse  Gsh  Bsh  Rating
```

| Field | Units | Meaning |
|---|---|---|
| `from`, `to` | — | Names of the buses at each end (must match `BUS` names) |
| `Rse`, `Xse` | pu | Series resistance and reactance |
| `Gsh`, `Bsh` | pu | Shunt conductance and susceptance |
| `Rating` | MVA | Line rating used for overload alerts |

> **Note on shunt admittance:** the full `Gsh + jBsh` is added to the Ybus diagonal at **each** end of the line (it is not split in half). For a nominal-π model, enter the per-end value, which is half the total line charging.

### Example (`OOEP_Initial.txt`)

```
SYSTEM  OOEP_Future1    100            0.05
%BUS name       type  volts  Pgen   Qgen   Pload  Qload  Qcap
BUS Bunya        SL   1.00      0      0      0      0      0
BUS Mulga        PV   1.00    200      0      0      0      0
BUS Mallee       PQ   1.00      0      0    100     75      0
BUS Myall        PQ   1.00      0      0    100     70      0
BUS Satinay      PQ   1.00      0      0    120    100      0
%LINE    from        to      Rse    Xse    Gsh    Bsh    Rating(MVA)
LINE   Bunya     Mulga      0.001  0.051  0.000  0.000    100
LINE   Mulga     Satinay    0.007  0.035  0.000  0.000    250
LINE   Bunya     Myall      0.007  0.035  0.000  0.000    200
LINE   Myall     Satinay    0.007  0.035  0.000  0.000    100
LINE   Myall     Mallee     0.011  0.051  0.000  0.000     60
LINE   Mallee    Satinay    0.011  0.051  0.000  0.000     60
```

## How it works

The program runs four steps, one function each, called from `main()`:

1. **`read_system()`** parses the input file, converts bus powers to per unit, maps line endpoints to bus indices, and checks the input. It prints a short summary of how many records it read.
2. **`build_ybus()`** builds the bus admittance matrix. For each line with series admittance Y<sub>se</sub> = 1/(R<sub>se</sub> + jX<sub>se</sub>) and shunt admittance Y<sub>sh</sub> = G<sub>sh</sub> + jB<sub>sh</sub>:
   - Y<sub>ii</sub> += Y<sub>se</sub> + Y<sub>sh</sub> and Y<sub>kk</sub> += Y<sub>se</sub> + Y<sub>sh</sub>
   - Y<sub>ik</sub> = Y<sub>ki</sub> −= Y<sub>se</sub>
3. **`solve_system()`** runs the Gauss-Seidel iteration from a flat start (all angles 0):
   - Net injections are P = P<sub>gen</sub> − P<sub>load</sub> and Q = Q<sub>gen</sub> − Q<sub>load</sub> + Q<sub>cap</sub>.
   - **Slack bus:** skipped. Its voltage stays at the specified magnitude and 0°.
   - **PV bus:** Q is recalculated each iteration as Q = −Im{V<sub>i</sub>\* Σ Y<sub>ij</sub>V<sub>j</sub>}. After the voltage update, \|V\| is rescaled back to its specified value.
   - **PQ bus:** standard update, V<sub>i</sub> = (1/Y<sub>ii</sub>) [ (P<sub>i</sub> − jQ<sub>i</sub>)/V<sub>i</sub>\* − Σ<sub>j≠i</sub> Y<sub>ij</sub>V<sub>j</sub> ]
   - The iteration has converged when the largest change in the real or imaginary part of any bus voltage is below 1×10⁻⁴ pu. It stops with an error after 5000 iterations.
4. **`report_system()`** computes the slack-bus P and Q, line flows, losses, and alerts, then prints the report and writes `ResultsTable.csv`.

`numpy_ybus_matrix()` also prints Ybus sparsity statistics (nonzero count, size, fill percentage). They are useful for checking that the network was built correctly.

## Output

### Console report

Running the example produces:

```
Results for Case OOEP_Future1
Bus  Name       Type   Volts(pu) / angle(deg)   Gen(MW) Gen(MVAR)   Load(MW) Load(MVAR) Cap(MVAR)   ToBus    P(MW)   Q(MVAR)   S(MVA)
  1  Bunya    SL     1.000/    0.00      127.08    138.81       0.00     0.00     0.00   Mulga        -22.92      0.58     22.92
                                                                                         Myall        150.00    138.22    203.97
  2  Mulga    PV     1.000/    0.67      200.00    144.09       0.00     0.00     0.00   Bunya         22.92     -0.32     22.92
                                                                                         Satinay      177.26    144.44    228.66
  ...
Totals: PG=327.08 MW, QG=282.90 MVAR, PL=320.00 MW, QL=245.00 MVAR, QC=0.00 MVAR

                      Line Losses
| Line  From      To        Ploss(MW)  Qloss(MVAR) |
    1  Bunya     Mulga           0.01        0.27
  ...
Totals: Ploss=7.62 MW, Qloss=37.95 MVAR

                        Alerts
ALERT: Voltage on bus Mallee out of tolerance. |V|=0.9130
ALERT: Voltage on bus Myall out of tolerance. |V|=0.9421
ALERT: Voltage on bus Satinay out of tolerance. |V|=0.9385
ALERT: Rating on line 3 exceeded: 203.97 MVA > 200.00 MVA
ALERT: Rating on line 5 exceeded: 66.03 MVA > 60.00 MVA
ALERT: Rating on line 6 exceeded: 61.00 MVA > 60.00 MVA

Done in 16 iterations.
```

The report has three sections:

- **Bus and line information:** voltage magnitude and angle at each bus, generation, load, and capacitor MVAR, followed by the P/Q/S flow on each line connected to that bus. **A positive line flow means power leaves this bus toward `ToBus`.** The flows count only the series branch; shunt terms are not included.
- **Line losses:** I²R and I²X for each line, using the series-branch current.
- **Alerts:** buses outside the voltage tolerance, and lines whose apparent power at the `from` end is above `Rating`. If nothing is flagged, it prints `NONE`.

### `ResultsTable.csv`

The bus and line-flow table is also saved as `ResultsTable.csv` in the **current working directory**, with columns:

```
Bus, Name, Type, Volts_pu, Angle_deg, Gen_MW, Gen_MVAR, Load_MW, Load_MVAR, Cap_MVAR, ToBus, P_MW, Q_MVAR, S_MVA
```

Each bus has one row per connected line. On a bus's second and later rows, the bus columns are left blank so that each bus appears only once. The file is **overwritten** on every run.

## Limitations

- PV buses have no generator reactive-power limits. Q<sub>gen</sub> is never clamped, and a PV bus never switches to PQ.
- No acceleration factor is used (it is fixed at 1.0), so large systems may need many iterations.
- Line flows, losses, and rating checks use only the series-branch current and leave out line-charging (shunt) current. Ratings are checked at the `from` end only.
- The "lines in system file" count in the input summary is approximate (it does not count comment lines).
