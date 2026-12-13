import time
import math
import stim

from qiskit.transpiler import CouplingMap
from qiskit.providers.fake_provider import GenericBackendV2

from pytket.circuit import Circuit, OpType
from pytket.passes import RebaseCustom
from pytket.tableau import UnitaryTableau
from pytket.placement import GraphPlacement
from pytket.architecture import Architecture
from pytket.passes import CXMappingPass, CliffordSimp
from pytket.extensions.qiskit import tk_to_qiskit
from pytket.predicates import CompilationUnit
from pytket.circuit import OpType

from utils import two_qubit_gate_count, qiskit_to_gate_list, ct_stim_to_qiskit, reverse_mapping, verify_result, merge_mappings

def _quarter_turn(angle):
    # pytket rotation parameters are in units of pi.
    value = float(angle)
    turns = round(2 * value)
    if not math.isclose(2 * value, turns, abs_tol=1e-8):
        raise ValueError(f"TK1 angle is not a Clifford quarter-turn: {angle}")
    return turns % 4


def _append_rz(circ, angle):
    gate = _quarter_turn(angle)
    if gate == 1:
        circ.S(0)
    elif gate == 2:
        circ.Z(0)
    elif gate == 3:
        circ.Sdg(0)


def _append_ry(circ, angle):
    gate = _quarter_turn(angle)
    if gate == 1:
        circ.Sdg(0).V(0).S(0)
    elif gate == 2:
        circ.Y(0)
    elif gate == 3:
        circ.Sdg(0).Vdg(0).S(0)


def tk1_to_clifford(a, b, c):
    circ = Circuit(1)
    _append_rz(circ, c + 0.5)
    _append_ry(circ, b)
    _append_rz(circ, a - 0.5)
    return circ


# UnitaryTableau.to_circ(): Aaronson & Gottesman: “Improved Simulation of Stabilizer Circuits”, Theorem 8.
# CliffordSimp: Andrew Fagan, Ross Duncan: Optimising Clifford Circuits with Quantomatic
rounds = 100
print('qubits,cnot count,cnot depth,time (ms)')
for i in [2,3,4,5,6,7,8,9,10]:
    for j in [0,1]:
        topo = CouplingMap.from_grid(i, i+j)
        nr_qubits = i*(i+j)
        clifford_basis = ["id", "cx", "s", "sx", "sxdg", "sdg", "h"]
        cliff_basis = {OpType.CX, OpType.S, OpType.V, OpType.Vdg, OpType.Sdg, OpType.H, OpType.X, OpType.Z, OpType.Y}

        backend = GenericBackendV2(
            num_qubits=nr_qubits,
            basis_gates=clifford_basis,
            coupling_map=topo,
        )
        time_sum = 0
        cnot_sum = 0
        cnot_depth_sum = 0
        for k in range(rounds):
            tableau_original = stim.Tableau.random(nr_qubits)
            input_mapping = list(range(nr_qubits))
            output_mapping = list(range(nr_qubits))
            gate_mapping = list(range(nr_qubits))
            tableau = ct_stim_to_qiskit(tableau_original)
            ct = UnitaryTableau(tableau.destab_x, tableau.destab_z, tableau.destab_phase, tableau.stab_x, tableau.stab_z, tableau.stab_phase)
            coupling_map = backend.coupling_map.get_edges()
            architecture = Architecture(coupling_map)
            placement = GraphPlacement(architecture)

            start = time.time()
            # Aaronson & Gottesman
            circ = ct.to_circuit()
            unit = CompilationUnit(circ)
            # Fagan & Duncan
            CliffordSimp(target_2qb_gate=OpType.CX).apply(unit)
            # Turn TK1 gates to classical Clifford gates
            clifford_rebase = RebaseCustom(
                cliff_basis,
                Circuit(2).CX(0, 1),
                tk1_to_clifford,
            )
            clifford_rebase.apply(unit)
            # Map to architecture
            CXMappingPass(architecture, placement).apply(unit)
            running_time = time.time() - start

            compiled_circ = unit.circuit

            initial_mapping = [-1] * nr_qubits
            for k, v in unit.initial_map.items():
                initial_mapping[k.index[0]] = v.index[0]
            final_mapping = [-1] * nr_qubits
            for k, v in unit.final_map.items():
                final_mapping[k.index[0]] = v.index[0]
            implicit_mapping = [-1] * nr_qubits
            for k, v in compiled_circ.implicit_qubit_permutation().items():
                implicit_mapping[k.index[0]] = v.index[0]

            input_mapping = initial_mapping
            output_mapping = merge_mappings(implicit_mapping, reverse_mapping(final_mapping))

            qc = tk_to_qiskit(compiled_circ)
            circ = qiskit_to_gate_list(qc)
            cnot, depth = two_qubit_gate_count(qc)
            cnot_sum += cnot
            cnot_depth_sum += depth
            time_sum += running_time

            verify_result(circ, tableau_original, topo, input_mapping, output_mapping, gate_mapping)
        print(f"{nr_qubits},{round(cnot_sum/rounds, 1)},{round(cnot_depth_sum/rounds, 1)},{round(time_sum/rounds*1000, 1)}")


