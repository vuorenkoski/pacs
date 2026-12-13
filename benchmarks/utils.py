import stim

from qiskit import QuantumCircuit
from qiskit.quantum_info import Clifford
from qiskit.circuit.library import PermutationGate

def two_qubit_gate_count(qc):
    count = 0
    for gate in qc.data:
        if len(gate.qubits) == 2:
            count += 1
            if gate.operation.name == 'swap':
                print('swap gate found!')
                input()
        elif len(gate.qubits) > 2:
            if gate.operation.name[:11] != 'permutation':
                raise ValueError(f"Gate with more than 2 qubits: {gate}")
    return count, qc.depth(filter_function=lambda x: len(x.qubits) == 2)

def qiskit_to_gate_list(qc):
    gate_list = []
    for gate in qc.data:
        if gate.operation.name == 'cx':
            gate_list.append(('CX', (gate.qubits[0]._index, gate.qubits[1]._index)))
        elif gate.operation.name == 'sxdg':
            gate_list.append(('Vdg', (gate.qubits[0]._index,)))
        elif gate.operation.name == 'sdg':
            gate_list.append(('Sdg', (gate.qubits[0]._index,)))
        elif gate.operation.name == 'h':
            gate_list.append(('H', (gate.qubits[0]._index,)))
        elif gate.operation.name == 'z':
            gate_list.append(('Z', (gate.qubits[0]._index,)))
        elif gate.operation.name == 'y':
            gate_list.append(('Y', (gate.qubits[0]._index,)))
        elif gate.operation.name == 's':
            gate_list.append(('S', (gate.qubits[0]._index,)))
        elif gate.operation.name == 'sx':
            gate_list.append(('V', (gate.qubits[0]._index,)))
        elif gate.operation.name[:11] == 'permutation':
            pass
        else:
            raise ValueError(f"Unknown gate type {gate.operation.name}")
    return gate_list

def permutation_tableau(perm: list[int]) -> stim.Tableau:
    n = len(perm)
    Itableau = stim.Tableau(n)
    xs = [None] * n
    zs = [None] * n
    for i in range(n):
        xs[i] = Itableau.x_output(perm[i])
        zs[i] = Itableau.z_output(perm[i])
    return stim.Tableau.from_conjugated_generators(xs=xs, zs=zs)

def apply_gates_to_tableau(tableau, nodes, gates):
    for gate, qubits in gates:
        if gate == 'CX':
            g = stim.Tableau.from_named_gate("CNOT")
            tableau.append(g, (nodes[qubits[0]], nodes[qubits[1]]))
        elif gate == 'H':
            g = stim.Tableau.from_named_gate("H")
            tableau.append(g, (nodes[qubits[0]], ))
        elif gate == 'Z':
            g = stim.Tableau.from_named_gate("Z")
            tableau.append(g, (nodes[qubits[0]], ))
        elif gate == 'Y':
            g = stim.Tableau.from_named_gate("Y")
            tableau.append(g, (nodes[qubits[0]], ))
        elif gate == 'S':
            g = stim.Tableau.from_named_gate("S")
            tableau.append(g, (nodes[qubits[0]], ))
        elif gate == 'V':
            g = stim.Tableau.from_named_gate("SQRT_X")
            tableau.append(g, (nodes[qubits[0]], ))
        elif gate == 'Sdg':
            g = stim.Tableau.from_named_gate("S_DAG")
            tableau.append(g, (nodes[qubits[0]], ))
        elif gate == 'Vdg':
            g = stim.Tableau.from_named_gate("SQRT_X_DAG")
            tableau.append(g, (nodes[qubits[0]], ))
        else:
            print(f"ERROR: Unknown gate {gate} in apply_gates_to_tableau")
            input()

def map_circuit(gate_list, mapping):
    mapped_gate_list = []
    for gate_type, qubits in gate_list:
        mapped_qubits = tuple(mapping[q] for q in qubits)
        mapped_gate_list.append((gate_type, mapped_qubits))
    return mapped_gate_list

def check_circuit_contains_only_HSV(circ):
    for gate, qubits in circ:
        if gate not in ['H', 'S', 'V', 'CX']:
            print(f"ERROR: Gate {gate} on qubits {qubits} not allowed by HSV circuit")
            input()
    print('All gates allowed by HSV circuit')

def check_circuit_apllies_to_topology(circ, topo):
    for gate, qubits in circ:
        if gate == 'CX':
            if (qubits[0], qubits[1]) not in topo.get_edges():
                print(f"ERROR: Gate {gate} on qubits {qubits} not allowed by topology")
                return False
    return True

def verify_result(circ, tableau_original, topo, input_mapping, output_mapping, gate_mapping):
    nr_qubits = len(tableau_original)
    circ_tableau = permutation_tableau(input_mapping) # We take I tableau and permute it with input_mapping
    apply_gates_to_tableau(circ_tableau, gate_mapping, circ) # We apply gates to the tableau
    circ_tableau = circ_tableau.then(permutation_tableau(output_mapping)) # We permute it with output mapping
    if circ_tableau != tableau_original:
        print('ERROR: Circuit does not match original tableau')
        print(tableau_original)
        print(circ_tableau)
        input()

    # Verifyi that only allowed gates are used
    circ = map_circuit(circ, gate_mapping)

    if not check_circuit_apllies_to_topology(circ, topo):
        print('ERROR: Circuit does not apply to the given topology')
        input()

def ct_stim_to_qiskit(ct: stim.Tableau) -> Clifford:
    """Convert a stim tableau to a Qiskit Clifford object."""
    num_qubits = len(ct)
    cliff = Clifford(QuantumCircuit(num_qubits))
    for i in range(num_qubits):
        for j in range(num_qubits):
            cliff.destab_x[i][j] = ct.x_output(i)[j] in [1, 2]
            cliff.destab_z[i][j] = ct.x_output(i)[j] in [3, 2]
            cliff.stab_x[i][j] = ct.z_output(i)[j] in [1, 2]
            cliff.stab_z[i][j] = ct.z_output(i)[j] in [3, 2]
            cliff.phase[i] = 0 if ct.x_sign(i) == 1 else 1
            cliff.phase[i+num_qubits] = 0 if ct.z_sign(i) == 1 else 1
    return cliff

def reverse_mapping(mapping):
    reversed_mapping = [None] * len(mapping)
    for i, m in enumerate(mapping):
        reversed_mapping[m] = i
    return reversed_mapping

def merge_mappings(mapping1, mapping2):
    merged_mapping = [None] * len(mapping1)
    for i in range(len(mapping1)):
        merged_mapping[i] = mapping2[mapping1[i]]
    return merged_mapping

def gate_list_to_qiskit(gate_list, num_qubits, permutation=None):
    qc = QuantumCircuit(num_qubits)
    for gate_type, qubits in gate_list:
        if gate_type == 'CX':
            qc.cx(qubits[0], qubits[1])
        elif gate_type == 'Vdg':
            qc.sxdg(qubits[0])
        elif gate_type == 'Sdg':
            qc.sdg(qubits[0])
        elif gate_type == 'H':
            qc.h(qubits[0])
        elif gate_type == 'S':
            qc.s(qubits[0])
        elif gate_type == 'V':
            qc.sx(qubits[0])
        else:
            raise ValueError(f"Unknown gate type {gate_type}")
    if permutation is not None:
         perm_gate = PermutationGate(permutation)
         qc.append(perm_gate, list(range(num_qubits)))
    return qc

