import time
import stim

from qiskit.transpiler import CouplingMap

from utils import two_qubit_gate_count, verify_result, gate_list_to_qiskit
from pacs import tableau_to_circuit

rounds = 100
allow_permutation = True
print('qubits,cnot count,cnot depth,time (ms)')
for i in [2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17]:
    for j in [0,1]:
        topo = CouplingMap.from_grid(i, i+j)
        nr_qubits = i*(i+j)
        time_sum = 0
        cnot_sum = 0
        cnot_depth_sum = 0
        for k in range(rounds):
            tableau_original = stim.Tableau.random(nr_qubits)
        
            input_mapping = list(range(nr_qubits))
            output_mapping = list(range(nr_qubits))
            gate_mapping = list(range(nr_qubits))

            start = time.time()
            circ, input_mapping = tableau_to_circuit(tableau_original, topo.graph.to_undirected(), allow_permutation=allow_permutation)
            running_time = time.time() - start
            time_sum += running_time

            qc = gate_list_to_qiskit(circ, nr_qubits)
            cnot, depth = two_qubit_gate_count(qc)
            cnot_sum += cnot
            cnot_depth_sum += depth

            verify_result(circ, tableau_original, topo, input_mapping, output_mapping, gate_mapping)
        print(f"{nr_qubits},{round(cnot_sum/rounds, 1)},{round(cnot_depth_sum/rounds, 1)},{round(time_sum/rounds*1000, 1)}")


