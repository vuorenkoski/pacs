# PACS: Pairwise Architecture-aware Clifford Synthesis

PACS synthesizes Clifford circuits from Clifford tableaus for quantum devices with restricted qubit connectivity. The circuits it produces use only CNOT gates between connected qubits, so no separate routing pass is needed.

## Requirements

- Python 3
- [Stim](https://github.com/quantumlib/Stim)
- [rustworkx](https://github.com/Qiskit/rustworkx)
- [Numpy](https://numpy.org/)

```bash
pip install stim rustworkx numpy
```

## Usage

```python
import stim
import rustworkx as rx
from pacs import tableau_to_circuit

tableau = stim.Tableau.random(16)          # random 16-qubit Clifford tableau
topo = rx.generators.grid_graph(4, 4)      # 4x4 square-lattice connectivity

gates, input_mapping = tableau_to_circuit(tableau, topo, allow_permutation=True)
print(gates)
print(input_mapping)
```

### `tableau_to_circuit(tableau, topo, allow_permutation)`

| Argument | Type | Description |
|---|---|---|
| `tableau` | `stim.Tableau` | Clifford tableau to synthesize |
| `topo` | `rx.PyGraph` | Connectivity graph of the device |
| `allow_permutation` | `bool` | Allow an initial qubit permutation, implemented by relabeling the qubits |

**Returns:** the synthesized circuit as a list of gates in the order they are applied and input mapping. Each gate is a tuple `(name, qubits)`:

- `name` is one of `"H"`, `"S"`, `"V"` (√X) or `"CNOT"`.
- `qubits` is a tuple of qubit indices: `(q,)` for single-qubit gates and `(control, target)` for `"CNOT"`.

```python
[("H", (0,)), ("CNOT", (0, 1)), ("V", (1,))]
```

## Files

- `pacs.py`: the main algorithm (`tableau_to_circuit`)
- `resolve_gates.py`, `gates.py`: helper functions for applying gates to tableau data structure, finding optimal transitions and converting column transitions into gates

## Benchmarks

Scripts for reproducing the benchmarks in the paper are in *benchmarks* folder.
- Target architecture: square lattice of (2, 2), (2, 3), (3, 3), (3, 4), (4, 4), (4, 5), (5, 5), (5, 6), (6, 6), (6, 7), (7, 7), (7, 8), (8, 8), (8, 9), (9, 9), (9, 10) and (10, 10)
- 100 random clifford tableaus of each size 

### PACS without permutation
L. Vuorenkoski (2026) PACS: Pairwise Architecture-Aware Synthesis of Clifford Circuits from Tableaus <https://arxiv.org/abs/2612.23349>

```bash
pip install qiskit stim
pip install -e .
python3 benchmarks/pacs_bm.py
```

### PACS with permutation
L. Vuorenkoski (2026) PACS: Pairwise Architecture-Aware Synthesis of Clifford Circuits from Tableaus <https://arxiv.org/abs/2612.23349>

```bash
pip install qiskit stim
pip install -e .
python3 benchmarks/pacs_perm_bm.py
```

### PauliOpt
D. Winderl, Q. Huang, A. Meijer–van de Griend, R. Yeung (2024) Architecture-Aware Synthesis of Stabilizer Circuits from Clifford Tableaus <https://arxiv.org/abs/2309.08972>

```bash
pip install git+https://github.com/hashberg-io/pauliopt.git@main
pip install qiskit stim
python3 benchmarks/pauliopt_bm.py
```

### Qiskit AG
S. Aaronson, D. Gottesman (2004) Improved Simulation of Stabilizer Circuits, Phys. Rev. A 70, 052328 <https://arxiv.org/abs/quant-ph/0406196>

```bash
pip install qiskit stim
python benchmarks/qiskit_ag_bm.py 
```

### Qiskit B
S. Bravyi, S. Hu, D. Maslov, R. Shaydulin (2021) Clifford Circuit Optimization with Templates and Symbolic Pauli Gates <https://arxiv.org/abs/2105.02291>

```bash
pip install qiskit stim
python benchmarks/qiskit_b_bm.py 
```

### Rustiq
T. Goubault de Brugière, S. Martiel, C. Vuillot (2025) A graph-state based synthesis framework for Clifford isometries <https://arxiv.org/abs/2212.06928>

```bash
pip install git+https://github.com/smartiel/rustiq.git@main
pip install qiskit stim
python benchmarks/rustiq_bm.py 
```

### STIM
E. van den Berg (2021) A simple method for sampling random Clifford operators <https://arxiv.org/abs/2008.06011>

```bash
pip install qiskit stim
python benchmarks/stim_bm.py 
```

### TKET
A. Fagan, R. Duncan (2018) Optimising Clifford Circuits with Quantomatic <https://arxiv.org/abs/1901.10114>

```bash
pip install pytket pytket-qiskit stim
python benchmarks/tket_bm.py 
```

## Citation

If you use PACS, please cite: *https://arxiv.org/abs/2612.23349*.