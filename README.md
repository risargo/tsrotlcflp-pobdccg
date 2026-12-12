# TSROTLCFLP — CCG, BDCCG and POBDCCG

Research code for the manuscript:

> Débora Alves Ribeiro, Ricardo Saraiva de Camargo, Gilberto de Miranda Junior, and Fátima Machado de Souza Lima. **Benders’ dual decomposition for the two-stage robust two-level capacitated facility location problem enriched by column-and-constraint generation.**

The two-stage robust two-level capacitated facility location problem (TSROTLCFLP) determines which processing facilities and intermediate depots to open before customer demands are known. Transportation decisions are made after the realization of demand uncertainty. The objective is to minimize facility opening costs plus worst-case transportation costs under a budgeted uncertainty set.

## 1. Algorithms and source files

The three methods compared in Section 4 and Appendix Table 6 of the manuscript correspond to the following corrected standalone implementations. The mapping is based on inspection of the source code and manuscript pseudocode, rather than on the historical experiment logs.

| Method | Manuscript | C++ source file | Algorithmic characteristics |
|---|---|---|---|
| CCG | Algorithm 1, Section 3.1 | `ccg.cpp` | Classical column-and-constraint generation: each newly identified worst-case demand scenario adds a block of primal variables and constraints to the master problem. |
| BDCCG | Algorithm 3, Section 3.2 | `bdccg.cpp` | Benders cuts plus one explicit primal scenario. When the upper bound improves, the scenario is replaced by the worst-case scenario associated with the current facility configuration. Core-point cuts and warm start are disabled. |
| POBDCCG | Algorithm 4, Section 3.3 | `pobdccg.cpp` | Benders cuts plus one explicit primal scenario, with additional Papadakos core-point cuts. The significant scenario is initially selected at the core point and replaced at the next core-point solve following an upper-bound improvement. Initial core point and update weight are both 0.5. |

The basic Benders decomposition in Algorithm 2 is discussed as a methodological building block; no dedicated implementation of that algorithm has been identified among these files. It is not one of the three methods benchmarked in Section 4.

### Provenance and method selection


Each executable implements exactly one method. BDCCG always uses direct scenario replacement; POBDCCG always uses core-point cuts and core-point-based scenario replacement. The other development variants are not needed in this release.

### Implementation landmarks

| Operation | Source-code identifier |
|---|---|
| Instance reader | `read_data` |
| Master construction and solution | `create_model_mp`, `solve_mp` |
| Auxiliary subproblem and worst-case subproblem | `create_model_spM`, `solve_spM`, `create_model_sp`, `solve_sp` |
| Add a full primal scenario (CCG) | `add_constraintssystems` |
| Add Benders optimality cut (hybrids) | `add_n_cuts_benders` |
| Core-point subproblem (POBDCCG) | `solve_spMpapadakos`, `solve_papadakos` |
| Replace explicit scenario (hybrids) | `mp.constraintssystems4.setBounds(...)` |
| Upper-bound improvement flag | `newScenrio` (spelling as in source) |
| Results writer | `Print_solution` |

## 2. Requirements and experimental environment

- IBM ILOG CPLEX Optimization Studio **12.7**, including the Concert C++ API and a valid license. The Python CPLEX package alone is insufficient.
- A C++ compiler compatible with the installed CPLEX libraries (e.g., GCC on 64-bit Linux), with POSIX threads and the standard C++ library.
- Bash for the example commands.

The manuscript reports a Dell PowerEdge T620, Intel Xeon E5-2609v0 at 2.40 GHz, and one solver thread. The corrected source files explicitly set the following CPLEX parameters:

| Parameter | Value |
|---|---|
| `Threads` | 1 |
| `EpGap` (relative MIP gap) | `1e-10` (originally `1e-8`) |
| `EpAGap` (absolute MIP gap) | `0` |
| `MIPDisplay` | 2 (solver output is redirected to a null stream) |
| `NumericalEmphasis` (subproblems) | 1 |
| `EpMrk` (subproblems) | 0.01 |
| Outer relative gap tolerance (`EPSILON`) | `1e-8` |

The outer stopping condition uses `max(0, (UB - LB) / max(1, abs(UB))) <= EPSILON`, with a failure check for inconsistent bounds beyond the outer tolerance. For the benchmark objectives (greater than one), this retains the original relative-gap definition. There is no active explicit time limit in the selected implementations. Use the same settings for all three corrected methods. The tighter internal MIP tolerance reduces the risk that combined master and subproblem MIP gaps prevent convergence at the original outer tolerance of `1e-8`. Although the manuscript describes default CPLEX settings, the code includes the nondefault settings above. Solver versions, compiler options, hardware, and numerical behavior can affect timings, branch-and-bound node counts, and iteration counts.

### Corrections made in this release

- Initialize `mp.maxD` to zero before accumulation. Retain the manuscript's definition of `Dmax` (sum of all nominal demands and deviations, not the budget-specific maximum).
- Check solver success and optimal status before reading results. Return a nonzero exit status on reported failures.
- Use the minimization master's `getBestObjValue()` as the lower bound, and the maximization subproblem's best bound (at least its incumbent objective) plus opening costs as the upper-bound candidate. The subproblem incumbent still supplies the scenario and dual cut. These are solver bounds for the implemented models; the original auxiliary-LP Big-M construction is unchanged.
- Use an internal relative MIP tolerance of `1e-10` and absolute MIP gap of zero while retaining the outer `1e-8` tolerance. Detect material bound inconsistency and avoid division by zero.
- Correct CCG's scenario extraction to `getValues(sp._g, sp.g)`, use standard append mode, add explicit standard-library includes, and improve result labels and numerical precision.
- Preserve the separate algorithm loops, one-thread setting, model equations, original result filenames and timing definitions. Fix the method in each executable; accept legacy command-line switches only if they match the corresponding method.
- Reject invalid dimensions, invalid budgets, incomplete input, overlong paths and the unsupported fixed-cost scaling option.

The changes have been reviewed statically, but the Concert C++ headers and CPLEX libraries are not available in the verification environment. Compilation and numerical validation are still required. In particular, the original Big-M construction and the suitability of the initial 0.5 core point for each instance have not been independently certified. See manuscript Remark 2 for the core-point conditions. The revised tolerances and bound calculations may alter iterations, node counts and CPU times. Re-run the experiments before treating corrected results as identical to the historical tables.

## 3. Compilation (Linux)

Run from the repository root, assuming the C++ sources are in that directory. Set `CPLEX_STUDIO_DIR` to the actual installation directory. The library paths below follow a common Linux CPLEX Studio layout; adapt them to your installation (especially `static_pic` and the platform directory).

```bash
export CPLEX_STUDIO_DIR=/opt/ibm/ILOG/CPLEX_Studio127
export CPLEX_DIR="$CPLEX_STUDIO_DIR/cplex"
export CONCERT_DIR="$CPLEX_STUDIO_DIR/concert"
export CPLEX_PLATFORM=x86-64_linux
mkdir -p bin

build_solver() {
    g++ -O3 -std=c++11 -DNDEBUG -DIL_STD \
        -I"$CPLEX_DIR/include" -I"$CONCERT_DIR/include" \
        "$1" -o "$2" \
        -L"$CPLEX_DIR/lib/$CPLEX_PLATFORM/static_pic" \
        -L"$CONCERT_DIR/lib/$CPLEX_PLATFORM/static_pic" \
        -lilocplex -lconcert -lcplex -lm -lpthread -ldl
}

build_solver ccg.cpp bin/ccg
build_solver bdccg.cpp bin/bdccg
build_solver pobdccg.cpp bin/pobdccg
```

These are suggested build commands, not a recovered historical compiler command. The original compiler version and optimization flags are not specified in the manuscript. Each source is a standalone executable with its own `main()`; do not link the three `.cpp` files into one executable.

## 4. Command-line interface

```text
ccg     <instance> [ex]
bdccg   <instance> [ex] [warm] [papacut] [hotpapacut]
pobdccg <instance> [ex] [warm] [papacut] [hotpapacut]
```

| Argument | Meaning | Benchmark value |
|---|---|---|
| `instance` | Path to a text-format instance | Required |
| `ex` | Legacy fixed-cost multiplier; only `1.0` is accepted because the original implementation does not scale costs | `1.0` |
| `warm` | Legacy switch; only `0` is accepted | `0` |
| `papacut` | Legacy method selector; must match the executable | `0` for BDCCG; `1` for POBDCCG |
| `hotpapacut` | Legacy switch; only `0` is accepted | `0` |

Only the instance path is required for each executable. Optional legacy arguments are accepted for compatibility with historical scripts, but cannot change the method. The uncertainty budget is read from the instance, not from an extra command-line argument.

### Example run

Place `class1-30-30-30-type01-gamma10.txt` in the repository root, or adjust the path below. Run from a writable working directory, since the programs write results there. The example isolates results and avoids inadvertently appending to older experiment files.

```bash
ROOT="$PWD"
INSTANCE="$ROOT/class1-30-30-30-type01-gamma10.txt"
mkdir -p results/example
(
    cd results/example
    "$ROOT/bin/ccg"     "$INSTANCE" 1.0
    "$ROOT/bin/bdccg"   "$INSTANCE" 1.0 0 0 0
    "$ROOT/bin/pobdccg" "$INSTANCE" 1.0 0 1 0
)
```

Use paths of at most 249 characters: the input reader checks its fixed 250-character buffer.

## 5. Instance format

The text files are whitespace-separated numerical data, read in the following order. Line breaks are not significant to the parser; comments and headers other than the numerical values must not be inserted.

| Order | Contents | Number of values |
|---|---|---:|
| 1 | Number of processing facilities (`nk`, or \|K\|) | 1 |
| 2 | Number of intermediate depots (`nj`, or \|J\|) | 1 |
| 3 | Number of customers (`ni`, or \|I\|) | 1 |
| 4 | Integer uncertainty budget (`Gamma`) | 1 |
| 5 | Nominal demand and maximum deviation for each customer, as pairs | 2 × ni |
| 6 | Processing-facility opening costs `f_k` (code: `f2`) | nk |
| 7 | Depot opening costs `f_j` (code: `f1`) | nj |
| 8 | Customer–depot transport cost matrix `c_ij` (`c1`), customer-major order | ni × nj |
| 9 | Depot–processing-facility transport cost matrix `c_jk` (`c2`), depot-major order | nj × nk |
| 10 | Processing-facility capacities `b_k` (`B`) | nk |
| 11 | Depot capacities `b_j` (`Q`) | nj |

The budget is an absolute integer count, with `0 <= Gamma <= ni`. A budget of 10% for 30 customers is stored as **3**, not 10. The program reports the percentage as integer arithmetic `100 * Gamma / ni`. The demand realization is nominal demand plus the deviation multiplied by a binary uncertainty indicator, and the sum of those indicators is bounded by `Gamma`.

The supplied example begins with:

```text
30
30
30
3
13.5497 1.3550
15.1536 1.5154
```

Its 1,984 numerical entries match the expected input length. It has 60 binary facility-opening variables and is a useful smoke-test instance. **It is not one of the dimensions in Appendix Table 6**. Moreover, its customer–depot costs range from about 55 to 65, which does not match the Class I range of 800–1,000 in manuscript Table 2. Do not use it as a substitute for a published Class I benchmark.

## 6. Reproducing the manuscript's computational experiments

The benchmark design in Section 4.1 and Table 6 crosses all of the following dimensions:

| Dimension | Values |
|---|---|
| Instance classes | I, II, III |
| Network sizes `(nk, nj, ni)` | `(30, 60, 120)`, `(50, 50, 100)`, `(90, 90, 90)` |
| Replicates per class, size and budget | 5 |
| Uncertainty budgets (%) | 10, 20, 30, 40, 50, 60, 70, 80, 90, 100 |

This produces `3 × 3 × 5 × 10 = 450` instances, or 1,350 solver runs for the three methods. The number of binary facility-opening variables is 90, 100 or 180. The sample instance above is outside this grid. To reproduce the published tables, obtain the original 450 files, not just newly generated instances with similar distributions. The original random seeds and instance generator were not among the materials inspected for this README.

For the three published network sizes, the uncertainty budgets in the files are respectively `12,24,...,120`, `10,20,...,100`, and `9,18,...,90`.

### Batch execution

Place **only the 450 original benchmark instances** (not example data or output logs) in a directory named `instances/`. The following Bash example assumes filenames are distinct and each file uses the input format above. It runs serially to avoid concurrent timing interference and writes each instance's results into a fresh directory. The script checks the count but does not independently validate the full factorial design; verify the class, size, replicate and budget of every file before running it.

```bash
set -euo pipefail
ROOT="$PWD"
mapfile -d '' -t files < <(find "$ROOT/instances" -type f -name '*.txt' -print0 | sort -z)
if [[ ${#files[@]} -ne 450 ]]; then
    echo "Expected 450 benchmark files; found ${#files[@]}" >&2
    exit 1
fi
RUN_DIR=$(mktemp -d "$ROOT/results-benchmark.XXXXXX")
for instance in "${files[@]}"; do
    name=$(basename "$instance" .txt)
    mkdir "$RUN_DIR/$name"
    (
        cd "$RUN_DIR/$name"
        "$ROOT/bin/ccg"     "$instance" 1.0       > ccg.log     2>&1
        "$ROOT/bin/bdccg"   "$instance" 1.0 0 0 0 > bdccg.log   2>&1
        "$ROOT/bin/pobdccg" "$instance" 1.0 0 1 0 > pobdccg.log 2>&1
    )
done
printf 'Results: %s\n' "$RUN_DIR"
```

The corrected executables return a nonzero status on detected failures. Also check all output files, solver logs and reported gaps. A missing summary line is not a successful result.

## 7. Results and correspondence with the manuscript

Each executable appends a summary line to a hard-coded text file in its current working directory:

| Method | Output file |
|---|---|
| CCG | `02-teste51-ccg-result-2stge-ro-cflp.txt` |
| BDCCG | `06-bcg-gvaria-result-2stge-ro-cflpTeste-SemPapadakos-SemHot-06-09-20.txt` |
| POBDCCG | `06-bcg-gvaria-result-2stge-ro-cflpFINAL.txt` |

All three files use the following pipe-separated layout (the leading field contains instance dimensions and the uncertainty budget in percent):

```text
method label, nk, nj, ni, Gamma || instance path | iterations | B&B nodes | LB | UB | gap (%) | total MP time | MP time/iteration | total time
```

The leading label is now `ccg`, `bdccg`, or `pobdccg`, matching the executable. Bounds and gap are printed with 12 significant digits; timing fields retain two decimal places. The iteration count refers to the outer loop, not the number of subproblem solves. B&B nodes are accumulated from master problem solves; the count excludes subproblem B&B nodes.

| Manuscript Table 6 column | Source-code statistic |
|---|---|
| Class | Instance metadata/filename |
| K, J, I | `d.nk`, `d.nj`, `d.ni` |
| # | Replicate identifier from instance metadata/filename |
| Γ (%) | `100*d.Gamma/d.ni` |
| # int. vars. | `d.nk + d.nj` |
| CPU (s) | `totalTime` |
| # It. | `iter` |
| MP / it. | `TimeMasterTotal / iter` |
| # b&b n. | `nobb` |

Times are measured with Concert `IloTimer::getTime()`; the manuscript labels them CPU seconds. The timer starts after model construction, and the total includes the master and subproblem work during the timed loop. Preserve that definition when comparing runs; do not substitute shell wall-clock time. The timer's precise semantics should be verified for the CPLEX version used.

For each benchmark instance, verify that the three methods converge and that their final objectives agree within numerical tolerances. Inspect the lower and upper bounds as well as the gap. The gap field is a percentage; compare it against `1e-6` percent (the outer relative tolerance `1e-8`). Compare the bounds as well, since small negative numerical differences are clamped to zero within tolerance.

To reconstruct the manuscript's tables, join the three output records by class, size, replicate and uncertainty budget. Table 6 contains the individual performance observations; Tables 3–5 contain grouped averages. Use the uncertainty tiers Low (10–30%), Medium (40–70%) and High (80–100%). The per-instance speedup of a hybrid method is the CCG time divided by the hybrid time; average these ratios rather than replacing them with the ratio of group mean times. As a check, extracting the 450 rounded rows in Appendix Table 6 gives mean per-instance speedups of approximately 2.7341 and 3.5819, respectively, which reproduce the manuscript’s reported overall speedups. Historical raw unrounded results and aggregation scripts are needed to reproduce every published rounded value exactly.

The manuscript reports overall mean speedups of 2.73× (BDCCG) and 3.58× (POBDCCG) relative to CCG. These are historical benchmark results, not expected speedups for every individual instance or for the supplied smoke-test file.

