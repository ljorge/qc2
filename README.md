# QC2: Quantum Computing Simulator library for C

![QC2](image/qc2.png)

QC2 is a minimalistic C library for simulating quantum circuits and algorithms.

## Project Overview

**QC2** is a high-performance, precision-agnostic quantum computing simulation library written in C. It was developed to provide a robust foundation for simulating quantum circuits with an emphasis on performance, accuracy, and code clarity.

### Origin and Evolution

This project is a derivative work based on ![QC](image/qc.png)
[QC](https://github.com/Null-byte-00/qc).
It started as a basic quantum simulation tool and has evolved into a fully optimized library capable of handling complex multi-qubit operations and exhaustive state verification.

**License:**

This project is licensed under the **GNU LGPL v2.1** (Lesser General Public License), same as the original work.

**Development Note:**

This project is a derivative work created and modified using **Antigravity/Gemini AI** and **Opencode/BigPickle** under human supervision. Community feedback, improvements, and bug fixes are highly encouraged.

**Key Modifications:**

- Refactored from individual qubits to a unified **State Vector** (`Qc2Register`) architecture to support entanglement.
- Abstracted floating-point precision using `qc2_float` and `qc2_complex` types.
- Implemented a comprehensive test suite with parametric sweeps for universal gates.

---

## Basics

## Initialization & Cleanup

**Crucial:** You must call `qc2_init()` before using any other function. This sets up the random number generator and allocates high-performance lookup tables.

At the end of your program, call `qc2_destroy()` to free allocated memory.

```c
int main() {
    if (!qc2_init()) {
        fprintf(stderr, "Initialization failed\n");
        return 1;
    }

    // Optional: Reset seed for reproducibility (qc2_init calls this with time(NULL) by default)
    qc2_seed(12345);

    // ... code ...

    qc2_destroy();
    return 0;
}
```

### Defining a Register for N Qubits

To simulate a quantum system, you first create a `Qc2Register`. This structure holds the state vector for `N` qubits (dimension `2^N`).

```c
// Create a register with 2 qubits, initialized to state |00>
Qc2Register *reg = qc2_create_register(2);
```

### Randomness

By default, the library seeds the random number generator using the current time. For reproducible results (debugging), you can manually set the seed:

```c
qc2_seed(42); // Seed with a fixed value
Qc2Register *reg = qc2_create_register(2);
```

---

## Gates

All gates operate on the register and take the target qubit index(es) as arguments.

### Single-Qubit Gates

| Function | Description | Example |
| ---------- | ----------- | ------- |
| `qc2_identity(reg, qubit)` | Identity (I) | `qc2_identity(reg, 0);` |
| `qc2_pauli_x(reg, qubit)` | Pauli-X (NOT, X) | `qc2_pauli_x(reg, 0);` |
| `qc2_pauli_y(reg, qubit)` | Pauli-Y (Y) | `qc2_pauli_y(reg, 0);` |
| `qc2_pauli_z(reg, qubit)` | Pauli-Z (Z) | `qc2_pauli_z(reg, 0);` |
| `qc2_hadamard(reg, qubit)` | Hadamard (H) | `qc2_hadamard(reg, 0);` |
| `qc2_phase(reg, qubit)` | Phase (S) | `qc2_phase(reg, 0);` |
| `qc2_t_gate(reg, qubit)` | T gate | `qc2_t_gate(reg, 0);` |
| `qc2_rx(reg, qubit, theta)` | Rotation X | `qc2_rx(reg, 0, 3.14159);` |
| `qc2_ry(reg, qubit, theta)` | Rotation Y | `qc2_ry(reg, 0, 3.14159);` |
| `qc2_rz(reg, qubit, theta)` | Rotation Z | `qc2_rz(reg, 0, 3.14159);` |
| `qc2_u3(reg, qubit, theta, phi, lambda)` | U3 gate | `qc2_u3(reg, 0, 1.0, 0.5, 0.25);` |
| `qc2_sqrt_x(reg, qubit)` | Square-root X (√X) | `qc2_sqrt_x(reg, 0);` |
| `qc2_sqrt_y(reg, qubit)` | Square-root Y (√Y) | `qc2_sqrt_y(reg, 0);` |
| `qc2_sqrt_z(reg, qubit)` | Square-root Z (√Z, alias for `qc2_phase`) | `qc2_sqrt_z(reg, 0);` |
| `qc2_u1(reg, qubit, lambda)` | Phase rotation U1 | `qc2_u1(reg, 0, 3.14159);` |
| `qc2_u2(reg, qubit, phi, lambda)` | U2 gate | `qc2_u2(reg, 0, 0.0, 1.57);` |
| `qc2_p(reg, qubit)` | Phase gate (P, alias for `qc2_phase`) | `qc2_p(reg, 0);` |
| `qc2_p_dagger(reg, qubit)` | Phase dagger (P†) | `qc2_p_dagger(reg, 0);` |
| `qc2_hadamard_row(reg, first_qubit, num_qubits)` | Hadamard on a contiguous range of qubits | `qc2_hadamard_row(reg, 0, 2);` |
| `qc2_walsh(reg)` | Walsh-Hadamard transform (H on all qubits) | `qc2_walsh(reg);` |

### Two-Qubit Gates

| Function | Description | Example |
| ---------- | ----------- | ------- |
| `qc2_cnot(reg, control, target)` | Controlled-NOT (CNOT) | `qc2_cnot(reg, 0, 1);` |
| `qc2_cy(reg, control, target)` | Controlled-Y (CY) | `qc2_cy(reg, 0, 1);` |
| `qc2_cz(reg, control, target)` | Controlled-Z (CZ) | `qc2_cz(reg, 0, 1);` |
| `qc2_cp(reg, control, target, theta)` | Controlled-Phase (CP) | `qc2_cp(reg, 0, 1, 3.14159);` |
| `qc2_ch(reg, control, target)` | Controlled-Hadamard (CH) | `qc2_ch(reg, 0, 1);` |
| `qc2_cs(reg, control, target)` | Controlled-Phase S (CS) | `qc2_cs(reg, 0, 1);` |
| `qc2_ct(reg, control, target)` | Controlled-T (CT) | `qc2_ct(reg, 0, 1);` |
| `qc2_crx(reg, control, target, theta)` | Controlled-RX (CRX) | `qc2_crx(reg, 0, 1, 3.14159);` |
| `qc2_cry(reg, control, target, theta)` | Controlled-RY (CRY) | `qc2_cry(reg, 0, 1, 3.14159);` |
| `qc2_crz(reg, control, target, theta)` | Controlled-RZ (CRZ) | `qc2_crz(reg, 0, 1, 3.14159);` |
| `qc2_cu1(reg, control, target, lambda)` | Controlled-U1 (CU1, alias for `qc2_cp`) | `qc2_cu1(reg, 0, 1, 3.14159);` |
| `qc2_cu(reg, control, target, theta, phi, lambda, gamma)` | Controlled-U (universal 4-parameter) | `qc2_cu(reg, 0, 1, 1.0, 0.5, 0.25, 0.0);` |
| `qc2_cu2(reg, control, target, phi, lambda)` | Controlled-U2 (CU2, alias for `qc2_cu`) | `qc2_cu2(reg, 0, 1, 0.0, 1.57);` |
| `qc2_cu3(reg, control, target, theta, phi, lambda)` | Controlled-U3 (CU3, alias for `qc2_cu`) | `qc2_cu3(reg, 0, 1, 1.0, 0.5, 0.25);` |
| `qc2_swap(reg, q1, q2)` | SWAP | `qc2_swap(reg, 0, 1);` |
| `qc2_iswap(reg, q1, q2)` | iSWAP | `qc2_iswap(reg, 0, 1);` |
| `qc2_sqrt_cnot(reg, control, target)` | Square-root CNOT (√CNOT) | `qc2_sqrt_cnot(reg, 0, 1);` |
| `qc2_rxx(reg, q1, q2, theta)` | RXX | `qc2_rxx(reg, 0, 1, 3.14159);` |
| `qc2_ryy(reg, q1, q2, theta)` | RYY | `qc2_ryy(reg, 0, 1, 3.14159);` |
| `qc2_rzz(reg, q1, q2, theta)` | RZZ | `qc2_rzz(reg, 0, 1, 3.14159);` |
| `qc2_ecr(reg, q1, q2)` | ECR | `qc2_ecr(reg, 0, 1);` |
| `qc2_cz_equiv(reg, control, target)` | CZ (alias) | `qc2_cz_equiv(reg, 0, 1);` |

### Three-Qubit Gates

| Function | Description | Example |
| ---------- | ----------- | ------- |
| `qc2_ccnot(reg, c1, c2, target)` | Toffoli (CCNOT) | `qc2_ccnot(reg, 0, 1, 2);` |
| `qc2_fredkin(reg, control, t1, t2)` | Fredkin (CSWAP) | `qc2_fredkin(reg, 0, 1, 2);` |
| `qc2_cch(reg, c1, c2, target)` | C-Hadamard (CCH) | `qc2_cch(reg, 0, 1, 2);` |
| `qc2_ccz(reg, c1, c2, target)` | CCZ | `qc2_ccz(reg, 0, 1, 2);` |
| `qc2_ccp(reg, c1, c2, target, theta)` | CCP | `qc2_ccp(reg, 0, 1, 2, 3.14159);` |
| `qc2_toffoli(reg, c1, c2, target)` | Toffoli | `qc2_toffoli(reg, 0, 1, 2);` |

### Advanced Measurements

| Function | Description | Example |
| ---------- | ----------- | ------- |
| `qc2_measure_multiple(reg, qubits, n)` | Measure multiple qubits | `int* res = qc2_measure_multiple(reg, qubits, 3);` |
| `qc2_measure_partial(reg, qubits, n)` | Get probabilities without collapsing | `qc2_float* probs = qc2_measure_partial(reg, qubits, 3);` |
| `qc2_measure_basis(reg, qubit, basis)` | Measure in basis X/Y/Z | `int result = qc2_measure_basis(reg, 0, 2);` |

### Utilities

| Function | Description | Example |
| ---------- | ----------- | ------- |
| `qc2_normalize(reg)` | Normalize state vector to unit norm | `qc2_normalize(reg);` |
| `qc2_fidelity(reg1, reg2)` | Calculate fidelity between two states | `qc2_float f = qc2_fidelity(reg1, reg2);` |
| `qc2_partial_trace(reg, trace_q, n, remain_q, m)` | Compute partial trace probabilities (caller must free) | `qc2_float* probs = qc2_partial_trace(reg, tq, 1, rq, 2); free(probs);` |
| `qc2_copy(reg)` | Create a copy of a quantum register (caller must qc2_destroy_register) | `Qc2Register* copy = qc2_copy(reg); qc2_destroy_register(copy);` |

### Gate Alias Wrappers

All gate aliases are exported as 1-line `QC2_API` wrapper functions (no `#define` macros) for ABI/FFI compatibility, debugger visibility, and C/C++ scope safety:

| Alias Function | Delegates To |
| -------------- | ------------ |
| `qc2_i(reg, target)` | `qc2_identity()` |
| `qc2_p(reg, target)` | `qc2_phase()` |
| `qc2_sqrt_z(reg, target)` | `qc2_phase()` |
| `qc2_swap_not(reg, target)` | `qc2_sqrt_x()` |
| `qc2_cu1(reg, control, target, lambda)` | `qc2_cp()` |
| `qc2_cu2(reg, control, target, phi, lambda)` | `qc2_cu()` (`theta = QC2_PI_HALF`, `gamma = 0`) |
| `qc2_cu3(reg, control, target, theta, phi, lambda)` | `qc2_cu()` (`gamma = 0`) |
| `qc2_cz_equiv(reg, control, target)` | `qc2_cz()` |
| `qc2_sqrt_cx(reg, control, target)` | `qc2_sqrt_cnot()` |
| `qc2_cswap(reg, control, target1, target2)` | `qc2_fredkin()` |
| `qc2_toffoli(reg, control1, control2, target)` | `qc2_ccnot()` |
| `qc2_toffoli_gate(reg, control1, control2, target)` | `qc2_ccnot()` |

### Precision-Abstracted Constants

To ensure cross-precision compatibility, use the `QC2_*` macros for all mathematical values and functions:

| Macro | Description |
| :--- | :--- |
| `QC2_PI` | $\pi$ (Pi) |
| `QC2_PI_HALF` | $\pi/2$ |
| `QC2_PI_QUARTER` | $\pi/4$ |
| `QC2_E` | $e$ (Euler's number) |
| `QC2_I` | $i$ (Imaginary unit) |
| `QC2_0_0` .. `QC2_4_0` | Literal constants (0.0, 0.25, 0.5, 0.75, 1.0, 2.0, 4.0) |
| `QC2_SIN(x)` / `QC2_COS(x)` | Precision-aware sine and cosine |
| `QC2_SQRT(x)` | Precision-aware square root |
| `QC2_CEXP(x)` | Complex exponential |
| `QC2_FMT` | Format string for printf (e.g., `"f"`, `"lf"`, `"Lf"`) |
| `QC2_TEST_TOLERANCE` | Precision-aware tolerance (`1e-4f`, `1e-10`, `1e-12L`; `1e-8` with trig tables) |

---

## Gate Matrices

> **Bit-ordering convention:** Internally, state vector indices are little-endian (`bit k = 1 << k`). The 2- and 3-qubit matrices below are written in standard textbook order `|arg1, arg2⟩` (and `|c1, c2, target⟩` for 3-qubit gates), where the first argument is the most significant bit of the matrix basis index.

### Single-Qubit Gate Matrices

#### Identity (I)

```text
│ 1  0 │
│ 0  1 │
```

#### Pauli-X (X, NOT)

```text
│ 0  1 │
│ 1  0 │
```

#### Pauli-Y (Y)

```text
│ 0  -i │
│ i   0 │
```

#### Pauli-Z (Z)

```text
│ 1   0 │
│ 0  -1 │
```

#### Hadamard (H)

```text
│ 1/√2   1/√2 │
│ 1/√2  -1/√2 │
```

#### Phase (S)

```text
│ 1  0 │
│ 0  i │
```

#### T Gate

```text
│ 1      0    │
│ 0  e^(iπ/4) │
```

#### Rotation X (RX)

```text
│   cos(θ/2)   -i·sin(θ/2) │
│ -i·sin(θ/2)    cos(θ/2)  │
```

#### Rotation Y (RY)

```text
│ cos(θ/2)  -sin(θ/2) │
│ sin(θ/2)   cos(θ/2) │
```

#### Rotation Z (RZ)

```text
│ e^(-iθ/2)      0    │
│     0      e^(iθ/2) │
```

#### U3 Gate

```text
│    cos(θ/2)        -e^(iλ)·sin(θ/2)  │
│ e^(iφ)·sin(θ/2)  e^(i(φ+λ))·cos(θ/2) │
```

#### Square-root X (√X)

```text
│ (1+i)/2  (1-i)/2 │
│ (1-i)/2  (1+i)/2 │
```

#### Square-root Z (√Z)

```text
│ 1  0 │
│ 0  i │
```

#### U1 Gate

```text
│ 1     0   │
│ 0  e^(iλ) │
```

#### U2 Gate

```text
│   1/√2         -e^(iλ)/√2  │
│ e^(iφ)/√2    e^(i(φ+λ))/√2 │
```

#### Phase Gate (P)

```text
│ 1  0 │
│ 0  i │
```

#### Phase Dagger (P†)

```text
│ 1   0 │
│ 0  -i │
```

### Two-Qubit Gate Matrices

#### CNOT (Controlled-NOT)

```text
│ 1  0  0  0 │
│ 0  1  0  0 │
│ 0  0  0  1 │
│ 0  0  1  0 │
```

#### CY (Controlled-Y)

```text
│ 1  0  0   0 │
│ 0  1  0   0 │
│ 0  0  0  -i │
│ 0  0  i   0 │
```

#### CZ (Controlled-Z)

```text
│ 1  0  0  0 │
│ 0  1  0  0 │
│ 0  0  1  0 │
│ 0  0  0 -1 │
```

#### CP (Controlled-Phase)

```text
│ 1  0  0    0    │
│ 0  1  0    0    │
│ 0  0  1    0    │
│ 0  0  0  e^(iθ) │
```

#### CH (Controlled-Hadamard)

```text
│ 1    0    0      0  │
│ 0    1    0      0  │
│ 0    0  1/√2   1/√2 │
│ 0    0  1/√2  -1/√2 │
```

#### CS (Controlled-Phase S)

```text
│ 1  0  0  0 │
│ 0  1  0  0 │
│ 0  0  1  0 │
│ 0  0  0  i │
```

#### CT (Controlled-T)

```text
│ 1  0  0      0    │
│ 0  1  0      0    │
│ 0  0  1      0    │
│ 0  0  0  e^(iπ/4) │
```

#### CRX (Controlled-RX)

```text
│ 1  0       0           0      │
│ 0  1       0           0      │
│ 0  0    cos(θ/2)  -i·sin(θ/2) │
│ 0  0  -i·sin(θ/2)   cos(θ/2)  │
```

#### CRY (Controlled-RY)

```text
│ 1  0     0          0     │
│ 0  1     0          0     │
│ 0  0  cos(θ/2)  -sin(θ/2) │
│ 0  0  sin(θ/2)   cos(θ/2) │
```

#### CRZ (Controlled-RZ)

```text
│ 1  0      0          0    │
│ 0  1      0          0    │
│ 0  0  e^(-iθ/2)      0    │
│ 0  0      0      e^(iθ/2) │
```

#### CU1 (Controlled-U1)

```text
│ 1  0  0    0    │
│ 0  1  0    0    │
│ 0  0  1    0    │
│ 0  0  0  e^(iλ) │
```

#### SWAP

```text
│ 1  0  0  0 │
│ 0  0  1  0 │
│ 0  1  0  0 │
│ 0  0  0  1 │
```

#### iSWAP

```text
│ 1  0   0  0 │
│ 0  0   i  0 │
│ 0  i   0  0 │
│ 0  0   0  1 │
```

#### √CNOT (Square-root CNOT)

```text
│ 1  0     0        0    │
│ 0  1     0        0    │
│ 0  0  (1+i)/2  (1-i)/2 │
│ 0  0  (1-i)/2  (1+i)/2 │
```

#### RXX

```text
│   cos(θ/2)        0            0       -i·sin(θ/2) │
│      0         cos(θ/2)   -i·sin(θ/2)       0      │
│      0        -i·sin(θ/2)   cos(θ/2)        0      │
│ -i·sin(θ/2)       0            0         cos(θ/2)  │
```

#### RYY

```text
│  cos(θ/2)       0           0        i·sin(θ/2) │
│    0         cos(θ/2)   -i·sin(θ/2)       0     │
│    0        -i·sin(θ/2)   cos(θ/2)        0     │
│ i·sin(θ/2)      0           0         cos(θ/2)  │
```

#### RZZ

```text
│ e^(-iθ/2)    0        0         0     │
│    0      e^(iθ/2)    0         0     │
│    0         0     e^(iθ/2)     0     │
│    0         0        0     e^(-iθ/2) │
```

#### ECR

```text
│      0           0      1/√2   i/√2 │
│      0           0      i/√2   1/√2 │
│    1/√2      -i/√2         0      0 │
│   -i/√2       1/√2         0      0 │
```

### Three-Qubit Gate Matrices

#### CCNOT (Toffoli)

```text
│ 1  0  0  0  0  0  0  0 │
│ 0  1  0  0  0  0  0  0 │
│ 0  0  1  0  0  0  0  0 │
│ 0  0  0  1  0  0  0  0 │
│ 0  0  0  0  1  0  0  0 │
│ 0  0  0  0  0  1  0  0 │
│ 0  0  0  0  0  0  0  1 │
│ 0  0  0  0  0  0  1  0 │
```

Swaps the states |110⟩ and |111⟩.

#### Fredkin (CSWAP)

```text
│ 1  0  0  0  0  0  0  0 │
│ 0  1  0  0  0  0  0  0 │
│ 0  0  1  0  0  0  0  0 │
│ 0  0  0  1  0  0  0  0 │
│ 0  0  0  0  1  0  0  0 │
│ 0  0  0  0  0  0  1  0 │
│ 0  0  0  0  0  1  0  0 │
│ 0  0  0  0  0  0  0  1 │
```

Swaps the target qubits when the control qubit is |1⟩.

#### CCH (Controlled-Controlled-Hadamard)

```text
│ 1  0  0  0  0  0    0    0   │
│ 0  1  0  0  0  0    0    0   │
│ 0  0  1  0  0  0    0    0   │
│ 0  0  0  1  0  0    0    0   │
│ 0  0  0  0  1  0    0    0   │
│ 0  0  0  0  0  1    0    0   │
│ 0  0  0  0  0  0  1/√2  1/√2 │
│ 0  0  0  0  0  0  1/√2 -1/√2 │
```

#### CCZ

```text
│ 1  0  0  0  0  0  0  0 │
│ 0  1  0  0  0  0  0  0 │
│ 0  0  1  0  0  0  0  0 │
│ 0  0  0  1  0  0  0  0 │
│ 0  0  0  0  1  0  0  0 │
│ 0  0  0  0  0  1  0  0 │
│ 0  0  0  0  0  0  1  0 │
│ 0  0  0  0  0  0  0 -1 │
```

Applies phase -1 to the |111⟩ state.

#### CCP (Controlled-Controlled-Phase)

```text
│ 1  0  0  0  0  0  0   0    │
│ 0  1  0  0  0  0  0   0    │
│ 0  0  1  0  0  0  0   0    │
│ 0  0  0  1  0  0  0   0    │
│ 0  0  0  0  1  0  0   0    │
│ 0  0  0  0  0  1  0   0    │
│ 0  0  0  0  0  0  1   0    │
│ 0  0  0  0  0  0  0 e^(iθ) │
```

Applies phase e^(iθ) to the |111⟩ state.

---

## Measuring

Measuring a qubit collapses the state vector of the entire register based on the probability of the outcome.

**Getting probabilities (without collapsing):**

```c
qc2_float p1 = qc2_get_prob_one(reg, 0);
```

**Measuring (collapses state):**

```c
int result = qc2_measure(reg, 0); // Returns 0 or 1
```

---

## Architecture details

### Precision Abstraction

The library supports seamless switching between precisions via compile-time constants:

- **`QC2_USE_FLOAT`**: Standard `float` (fastest, lower precision).
- **`QC2_USE_DOUBLE`**: Standard `double` (balanced).
- **`QC2_USE_LONG_DOUBLE`**: Extended precision `long double` (highest accuracy).

### Optimizations

1. **Algorithmic Bit-Insertion**: Gate operations use a highly optimized single-loop approach that iterates over $N/2$ pairs of amplitudes, avoiding branching logic.

2. **OpenMP Parallelism**: All core functions (initialization, gates) are parallelized with `#pragma omp parallel for`, ensuring scalability.

3. **Trigonometric Caching (Optimized)**: Uses a single shared lookup table (`sin_table`) for both sine and cosine calculations (via $\pi/2$ phase shift), reducing memory usage by 50%.

4. **Compiler Optimization & Cache Blocking**: The build system enables aggressive optimizations (`-O3`, `-march=native`, `-flto`). On CPU, `apply_1q_gate()` and `apply_controlled_gate()` use 4096-amplitude cache blocking (across low/high qubit regimes), `qc2_hadamard_row()` / `qc2_walsh()` fuse low-qubit Hadamard layers into a single cache-local pass, and `Qc2Gate1Q` / `qc2_fuse_1q()` / `qc2_apply_1q_matrix()` / `qc2_apply_fused_1q_sequence()` / `qc2_apply_controlled_1q_matrix()` fuse single-qubit and controlled single-qubit matrices into one state-vector sweep.

---

## Platform and Build

**Platform (64-bit only):**

- **Linux:** Ubuntu x64 (native `gcc` & `clang`, OpenCL PoCL).
- **Windows:** MSVC x64 via CMake/Ninja (static `qc2.lib` and shared `qc2.dll`) and MSYS2 x64 (`MINGW64 gcc`, `CLANG64 clang`).
- **BSD:** FreeBSD x64, NetBSD x64, and OpenBSD x64 (`gmake`).

**Build Systems:** `Makefile` (GNU Make on Linux, MSYS2, and BSD) and `CMakeLists.txt` (CMake/Ninja for Windows MSVC).

### Directory Structure

| Path | Description |
| :--- | :--- |
| `inc/` | Public (`qc2.h`) and internal (`qc2_internal.h`) headers |
| `src/` | Library implementation (`qc2_core.c`, `qc2_gates.c`, `qc2_opencl.c`) |
| `bld/` | Build outputs (`obj/`, `lib/`, `tests/`, `qc2_config.h`, `qc2.pc`, `doc/`, `coverage_report/`) — gitignored |
| `tests/` | Test suite, algorithms, benchmarks, C++17 compatibility test, and `tests/data/` fixtures |
| `scripts/` | CI matrix runners (`ci_run_matrix.sh`, `ci_run_msvc_matrix.ps1`), `full_compile.sh`, and `preprocess_qml.py` |

### Continuous Integration

- **Default fast CI (`.github/workflows/ci.yml`):** runs automatically on every `push` (`main`, `ci/**`) and `pull_request` — Ubuntu x64 only, 12 parallel jobs (`gcc`/`clang` × 3 precisions, static+shared, common flags, ASan/UBSan/TSan, OpenCL PoCL, namespace/cppcheck/Doxygen), `timeout-minutes: 5`.
- **Exhaustive CI (`.github/workflows/ci-exhaustive.yml`):** manual `workflow_dispatch` only — 20 parallel shards covering **1,340 combinations** across Ubuntu (632), Windows MSVC (48), Windows MSYS2 (240), FreeBSD (192), NetBSD (108), and OpenBSD (120).

```bash
gh workflow run ci-exhaustive.yml
```

### OpenCL Notes

When `OPENCL=1`, `qc2_get_prob_zero()`, `qc2_get_prob_one()`, and `qc2_fidelity()` execute work-group reductions directly on the GPU without transferring the full state vector back to host memory. Call `qc2_sync_host(reg)` before reading `reg->amplitudes` directly from host code.

### Documentation

To generate the API documentation (HTML):

```bash
make doc
# Open bld/doc/html/index.html
```

### Configuration Variables

You can pass these variables to `make` to configure the build:

| Variable           | Default  | Description                                                   |
| :----------------- | :------- | :------------------------------------------------------------ |
| `COMPILER`         | `gcc`    | C Compiler to use (`gcc` or `clang`).                         |
| `PRECISION`        | `DOUBLE` | Floating point precision: `FLOAT`, `DOUBLE`, `LONG_DOUBLE`.   |
| `OPENMP`           | `1`      | Enable OpenMP parallelization (`1` or `0`).                   |
| `OPENCL`           | `0`      | Enable OpenCL acceleration (`1` or `0`).                      |
| `OPENCL_VERSION`   | `200`    | OpenCL target version (e.g. `120` for 1.2, `200` for 2.0).    |
| `ALIGNED_MEMORY`   | `1`      | Enable aligned memory allocation (`1` or `0`).                |
| `USE_TRIG_TABLES`  | `0`      | Use linearly interpolated trig lookup tables (`1` or `0`).    |
| `DEBUG`            | `0`      | Enable debug symbols and disable optimizations (`1` or `0`).  |
| `PORTABLE`         | `0`      | Omit `-march=native` in release builds (`1` or `0`).          |
| `SANITIZE`         | `0`      | Enable AddressSanitizer and UndefinedBehaviorSanitizer (`1`/`0`). |
| `TSAN`             | `0`      | Enable ThreadSanitizer (`1`/`0`; mutually exclusive with `SANITIZE=1`). |
| `U3_TEST_STEP_DEG` | `10`     | Step size (degrees) for U3 sweep test.                        |

> [!NOTE]
> **OpenCL Restrictions:**
>
> - `LONG_DOUBLE` precision is **NOT** supported when `OPENCL=1`.
> - The library automatically detects and optimizes for OpenCL versions both `< 2.0` and `>= 2.0`.

```bash
# Generate test datasets (Required for QML tests)
python3 scripts/preprocess_qml.py

# Build with CMake (Windows MSVC — 64-bit only; builds qc2.lib and qc2.dll)
cmake -S . -B bld -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build bld
ctest --test-dir bld --output-on-failure

# Build shared library (libqc2.so) and install with pkg-config (qc2.pc)
make shared
sudo make install PREFIX=/usr/local
# Uninstall later:
sudo make uninstall PREFIX=/usr/local

# Standard Test Run
make test

# Verify C++17 header compatibility (extern "C" + std::complex)
make test-cpp

# Run all sanitizers (ASan+UBSan, then TSan)
make sanitize

# Run ASan + UBSan only
make sanitize-asan

# Run ThreadSanitizer only (uses OPENMP=0 to avoid false positives from uninstrumented libgomp/libomp)
make sanitize-tsan

# Clean build/doc/coverage artifacts (preserves QML datasets)
make clean

# Full clean including downloaded/generated QML datasets
make distclean

# High Precision with Custom Step
make test PRECISION=LONG_DOUBLE U3_TEST_STEP_DEG=1
```

## Example

**Bell State (|00> + |11>):**

```c
#include <stdio.h>
#include "qc2.h"

int main() {
    qc2_init();

    // 1. Create Register (State |00>)
    Qc2Register *reg = qc2_create_register(2);

    // 2. Apply Hadamard to Qubit 0 -> (|00> + |10>)
    qc2_hadamard(reg, 0);

    // 3. Apply CNOT (Control 0, Target 1) -> (|00> + |11>)
    qc2_cnot(reg, 0, 1);

    // 4. Measure
    int m0 = qc2_measure(reg, 0);
    int m1 = qc2_measure(reg, 1);

    printf("Result: %d%d\n", m0, m1); // Always 00 or 11

    qc2_destroy_register(reg);
    qc2_destroy();
    return 0;
}
```
