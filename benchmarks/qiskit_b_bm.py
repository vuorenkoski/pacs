import time
import stim

from qiskit import generate_preset_pass_manager
from qiskit.synthesis.clifford import synth_clifford_full
from qiskit.transpiler import CouplingMap, PassManager
from qiskit.providers.fake_provider import GenericBackendV2
from utils import two_qubit_gate_count, qiskit_to_gate_list, ct_stim_to_qiskit, reverse_mapping, verify_result

# https://quantum.cloud.ibm.com/docs/en/api/qiskit/synthesis
# Sergey Bravyi, Shaohan Hu, Dmitri Maslov, Ruslan Shaydulin (2021) Clifford Circuit Optimization with Templates and Symbolic Pauli Gates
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

            start = time.time()
            qc = synth_clifford_full(tableau)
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


