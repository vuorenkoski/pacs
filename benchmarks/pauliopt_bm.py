import time
import stim
import numpy as np

from qiskit.transpiler import CouplingMap
from pauliopt.topologies import Topology
from pauliopt.clifford.tableau import CliffordTableau
from pauliopt.clifford.tableau_synthesis import synthesize_tableau, synthesize_tableau_perm_row_col
from utils import two_qubit_gate_count, qiskit_to_gate_list, reverse_mapping, verify_result, ct_stim_to_qiskit

def ct_stim_to_pauliopt(tableau_original):
    tableau = ct_stim_to_qiskit(tableau_original)
    ct = CliffordTableau(n_qubits=tableau.num_qubits)
    ct.tableau = tableau.symplectic_matrix.astype(np.int64)
    ct.signs = tableau.phase.astype(np.int64)
    return ct

# David Winderl, Qunsheng Huang, Arianne Meijer–van de Griend, and Richie Yeung (2024) Architecture-Aware Synthesis of Stabilizer Circuits from Clifford Tableaus  
rounds = 100
print('qubits,cnot count,cnot depth,time (ms)')
for i in [2,3,4,5,6,7,8,9,10]:
    for j in [0,1]:
        topo = Topology.grid(i, i+j)
        nr_qubits = i*(i+j)
        time_sum = 0
        cnot_sum = 0
        cnot_depth_sum = 0
        for k in range(rounds):
            tableau_original = stim.Tableau.random(nr_qubits)
        
            # permution: one must permut resulting circuit to be run in target device
            input_mapping = list(range(nr_qubits))
            output_mapping = list(range(nr_qubits))
            gate_mapping = list(range(nr_qubits))
            tableau = ct_stim_to_pauliopt(tableau_original)

            start = time.time()
            circ = synthesize_tableau_perm_row_col(tableau, topo)
            running_time = time.time() - start
            time_sum += running_time

            output_mapping = reverse_mapping(circ.final_permutation)
            qc = circ.to_qiskit()
            circ = qiskit_to_gate_list(qc)
            cnot, depth = two_qubit_gate_count(qc)
            cnot_sum += cnot
            cnot_depth_sum += depth

            topo_qiskit = CouplingMap.from_grid(i, i+j)
            verify_result(circ, tableau_original, topo_qiskit, input_mapping, output_mapping, gate_mapping)
        print(f"{nr_qubits},{round(cnot_sum/rounds, 1)},{round(cnot_depth_sum/rounds, 1)},{round(time_sum/rounds*1000, 1)}")


