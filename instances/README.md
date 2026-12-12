# TSROTLCFLP Instance Generator

The `generator.cpp` program generates test instances for the **two-stage robust two-level capacitated facility location problem (TSROTLCFLP)**, studied in the manuscript *Benders’ dual decomposition for the two-stage robust two-level capacitated facility location problem enriched by column-and-constraint generation*.

The generated text files follow the input format of the CCG, BDCCG and POBDCCG solvers. Both symmetric and asymmetric network dimensions are supported.

## 1. Requirements and compilation

A C++11-compatible compiler (such as GCC) is required. CPLEX is **not** required to generate instances; it is required only to run the optimization solvers.

From the directory containing `generator.cpp`, compile with:

```bash
g++ -O2 -std=c++11 generator.cpp -o generator
```

To display the supported command-line arguments:

```bash
./generator --help
```

## 2. Command-line usage

```text
./generator N [seed]
./generator K J I [seed]
```

| Argument | Description |
|---|---|
| `N` | Common dimension: K = J = I = N |
| `K` | Number of candidate processing facilities |
| `J` | Number of candidate intermediate depots |
| `I` | Number of customers |
| `seed` | Optional nonnegative integer random seed (default: 70) |

All network dimensions must be positive integers. Square brackets indicate optional arguments and should not be typed.

### Symmetric instances

```bash
./generator 90
./generator 100
./generator 150
```

These commands generate instances with dimensions (90,90,90), (100,100,100), and (150,150,150), respectively.

### Asymmetric instances

```bash
./generator 30 60 120
./generator 50 50 100
```

### Custom random seed

```bash
./generator 90 42
./generator 30 60 120 42
```

Each command generates **150 instances** for the specified dimensions, comprising three classes, five replications per class, and ten uncertainty-budget percentages (10%, 20%, ..., 100%). The integer uncertainty budget stored in each file is `floor(percentage * I / 100)`.

## 3. Generate a complete benchmark set

To generate new instances with the three network configurations reported in the manuscript:

```bash
mkdir -p instances
cd instances
../generator 30 60 120
../generator 50 50 100
../generator 90
cd ..
```

This produces 450 files in `instances/`. To generate additional larger instances:

```bash
mkdir -p larger_instances
cd larger_instances
for n in 100 150 200 250 300; do
    ../generator "$n"
done
cd ..
```

This produces 750 additional files. The generator writes directly to the current working directory and overwrites existing files with identical names. Use a separate directory for each seed or experimental dataset.

## 4. Instance filenames and format

Files are named as follows:

```text
class<C>-<K>-<J>-<I>-type<R>-gamma<P>.txt
```

For example, `class2-30-60-120-type03-gamma20.txt` represents class II, 30 processing facilities, 60 depots, 120 customers, replication 3, and a 20% uncertainty budget (Gamma = 24). The replication is zero-padded to two digits. The filename contains the percentage, whereas the fourth line of the file contains the integer uncertainty budget.

Each file contains the following whitespace-separated data, in order:

| Block | Contents | Number of values |
|---|---|---:|
| 1 | K, J, I, Gamma (one integer per line) | 4 |
| 2 | Nominal demand and maximum demand deviation for each customer | 2I |
| 3 | Processing facility opening costs | K |
| 4 | Depot opening costs | J |
| 5 | Customer–depot transportation cost matrix (I rows, J columns) | I × J |
| 6 | Depot–processing facility transportation cost matrix (J rows, K columns) | J × K |
| 7 | Processing facility capacities | K |
| 8 | Depot capacities | J |

All generated real-valued parameters are written to four decimal places.

## 5. Parameter generation

The generator retains the sampling procedure of the original development code. Output classes 1, 2, and 3 correspond to internal legacy classes 3, 4, and 5, respectively.

Let A be total nominal demand divided by K, and P be total nominal demand divided by J. The following table describes the distributions actually implemented in `generator.cpp` (before output rounding).

| Parameter | Class I | Class II | Class III |
|---|---|---|---|
| Processing facility capacity | U(15A, 25A) | U(5A, 10A) | U(5A, 10A) |
| Depot capacity | U(15P, 25P) | U(5P, 10P) | U(5P, 10P) |
| Processing facility fixed cost | U(20000, 30000) | U(20000, 30000) | U(20000, 30000) |
| Depot fixed cost | U(8000, 12000) | U(8000, 12000) | U(8000, 12000) |
| Customer–depot unit cost | U(800, 1000) | U(50, 100) | U(800, 1000) |
| Depot–processing facility unit cost | U(35, 45) | U(50, 100) | U(35, 45) |
| Nominal demand | U(10, 20) | U(10, 20) | U(10, 20) |

The maximum demand deviation is the nominal demand multiplied by a randomly selected factor from `{0.1, 0.2, 0.3, 0.4, 0.5}`. Here U(a,b) denotes the uniform sampling formula implemented using C's `rand()` function, with an exclusive upper endpoint before rounding.

## 6. Solve generated instances

After compiling the three optimization executables according to the repository's solver README, the same generated file can be passed to each method. For example, assuming executables are in `bin/` and instances in `instances/`, run from the repository root:

```bash
./bin/ccg instances/class1-90-90-90-type01-gamma10.txt
./bin/bdccg instances/class1-90-90-90-type01-gamma10.txt
./bin/pobdccg instances/class1-90-90-90-type01-gamma10.txt
```

The uncertainty budget is read from the instance file; no additional uncertainty-budget argument is needed by the solvers.

## 7. Reproducibility notes

- The random seed is initialized once per invocation. Identical dimensions and seeds reproduce the same data with the same executable and random-number implementation. C's `rand()` sequence is not guaranteed to be identical across platforms or C libraries.
- The generation order is replication, class, then uncertainty-budget percentage. Each file is sampled anew, including demands, costs, and capacities. Files with different budget percentages therefore do not necessarily share the same underlying network data. For a controlled experiment varying only Gamma, retain the same instance data and change only its fourth line (and filename).
- The filename does not encode the seed. Preserve the generation command, seed, source version and platform alongside the dataset.
- The current generator is not an exact reconstruction of the historical benchmark. In particular, capacities are based on total **nominal** demand, while manuscript Table 2 defines A and P using nominal demand plus deviations. The generator also samples the deviation factor from five discrete values rather than a continuous uniform interval as described in the manuscript. For exact reproduction of the published computational results, use the original archived benchmark files, not newly generated instances.

