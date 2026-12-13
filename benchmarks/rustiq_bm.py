import time
import stim

from qiskit import QuantumCircuit, generate_preset_pass_manager
from qiskit.transpiler import CouplingMap, PassManager
from qiskit.providers.fake_provider import GenericBackendV2
from rustiq import clifford_isometry_synthesis, Metric
from utils import two_qubit_gate_count, qiskit_to_gate_list, ct_stim_to_qiskit, reverse_mapping, verify_result

GATE_MAP = {
    "CX": "cx", "CNOT": "cx", "CZ": "cz", "SWAP": "swap",
    "H": "h", "S": "s", "Sd": "sdg", "X": "x", "Y": "y", "Z": "z",
    "SqrtX": "sx", "SqrtXd": "sxdg",
}

def fix_signs(tableau):
    """Fix the signs of the tableau by adding S and V gates to the circuit."""
    gates = []
    for i in range(len(tableau)):
        if tableau.x_sign(i) == -1:
            gates.append(('S', (i,)))
            gates.append(('S', (i,)))
        if tableau.z_sign(i) == -1:
            gates.append(('SqrtX', (i,)))
            gates.append(('SqrtX', (i,)))
    return gates

# https://arxiv.org/abs/2212.06928
# Timothée Goubault de Brugière, Simon Martiel, and Christophe Vuillot (2025) A graph-state based synthesis framework for Clifford isometries  
rounds = 100
print('qubits,cnot count,cnot depth,time (ms)')
for i in [2,3,4,5,6,7,8,9,10]:
    for j in [0,1]:
        topo = CouplingMap.from_grid(i, i+j)
        nr_qubits = i*(i+j)
        clifford_basis = ["id", "cx", "s", "sx", "sxdg", "sdg", "h"]

        backend = GenericBackendV2(
            num_qubits=nr_qubits,
            basis_gates=clifford_basis,
            coupling_map=topo,
        )
        pass_manager = generate_preset_pass_manager(
            optimization_level=3,
            backend=backend,
            layout_method="sabre",
            routing_method="sabre",
        )
        # This must be dropped so that output is only clifford gates
        drop = {'ConsolidateBlocks'}
        kept = [p for p in pass_manager.init.to_flow_controller().tasks if type(p).__name__ not in drop]
        pass_manager.init = PassManager(kept)
        for p in pass_manager.optimization.to_flow_controller().tasks:
            if type(p).__name__ == 'DoWhileController':
                p.tasks = [p for p in p.tasks if type(p).__name__ not in drop]

        time_sum = 0
        cnot_sum = 0
        cnot_depth_sum = 0
        for k in range(rounds):
            tableau_original = stim.Tableau.random(nr_qubits)
            input_mapping = list(range(nr_qubits))
            output_mapping = list(range(nr_qubits))
            gate_mapping = list(range(nr_qubits))
            tableau = ct_stim_to_qiskit(tableau_original)

            stabilizers = [lbl.lstrip("+-")[::-1] for lbl in tableau.to_labels(mode="S")]
            destabilizers  = [lbl.lstrip("+-")[::-1] for lbl in tableau.to_labels(mode="D")]
            logical_ops = destabilizers + stabilizers
            # Rustiq does not support sign, we have to corect them
            gates = fix_signs(tableau_original)
            start = time.time()
            # Synthesis (Brugiere et al.)
            gates += clifford_isometry_synthesis(logical_ops, [], Metric('count'), syndrome_iter=1000)
            # Routing using qiskit transpiler
            qc = QuantumCircuit(nr_qubits)
            for gate in gates:
                name, qubits = gate[0], list(gate[1])
                getattr(qc, GATE_MAP[name])(*qubits)
            transpiled_circuit = pass_manager.run(qc)
            running_time = time.time() - start

            input_mapping = transpiled_circuit.layout.initial_index_layout(filter_ancillas=True)
            output_mapping = reverse_mapping(transpiled_circuit.layout.final_index_layout(filter_ancillas=True))
            circ = qiskit_to_gate_list(transpiled_circuit)
            cnot, depth = two_qubit_gate_count(transpiled_circuit)
            cnot_sum += cnot
            cnot_depth_sum += depth
            time_sum += running_time

            verify_result(circ, tableau_original, topo, input_mapping, output_mapping, gate_mapping)
        print(f"{nr_qubits},{round(cnot_sum/rounds, 1)},{round(cnot_depth_sum/rounds, 1)},{round(time_sum/rounds*1000, 1)}")


