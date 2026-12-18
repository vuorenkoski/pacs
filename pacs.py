import numpy as np
import rustworkx as rx
import stim
from gates import PAULI_GATE_LOOKUPS, INVERT_GATE
from resolve_gates import min_column_option, GATE_MAP

def tableau_to_circuit(
        tableau: stim.Tableau,
        topo: rx.PyGraph, 
        allow_permutation: bool=True
        ) -> tuple[list[tuple[str, tuple[int, ...]]], list[int]]:
    gadget_data, phase_data = import_pacs_ct_from_stim(tableau)
    num_qubits = gadget_data.shape[1]
    qc_out: list[tuple[str, tuple[int, ...]]] = []

    # Create algorithm datastructures
    # Array representing removed gadgets. 1 if gadget is removed, 0 otherwise.
    removed_gadgets = np.zeros((num_qubits), dtype=np.uint8) # Array representing removed gadgets
    removed_qubits = np.zeros((num_qubits), dtype=np.uint8) # Array representing removed gadgets
    # Output permutation
    perm_out = [-1 for _ in range(num_qubits)]
    # create table graph from device graph
    qubit_graph = topo.copy()
    for idx in qubit_graph.node_indices():
        qubit_graph[idx] = idx
    apsp = rx.floyd_warshall_numpy(qubit_graph)
    
    # Remove non-used qubits
    for g in range(num_qubits):
        remove_qubit = True
        for q in range(num_qubits):
            if g == q:
                if gadget_data[g, q] != 0b01 or gadget_data[g+num_qubits, q] != 0b10:
                    remove_qubit = False
                    break                
            else:
                if gadget_data[g, q] != 0b00 or gadget_data[g+num_qubits, q] != 0b00:
                    remove_qubit = False
                    break
        if remove_qubit:
            removed_gadgets[g] = 1
            removed_qubits[g] = 1
            perm_out[g] = g
            qubit_graph.remove_node(g)

    qubit_nodes = list(qubit_graph.node_indices())
    qubit_node_set = set(qubit_nodes)
    tableau_data = (gadget_data, phase_data, removed_gadgets, removed_qubits)

    # Main loop of the algorithm. We will keep removing gadget pairs until all gadget pairs 
    # are removed and all qubits are mapped.  

    while len(qubit_nodes) > 1: # Time complexity of O(n^3 + n^2*edges)
        # 1) select which pair to remove and which is target qubit for that row
        gadget_pair_scores = dict()
        for q in range(num_qubits): # Time complexity of O(n^2)
            if removed_gadgets[q] == 0:
                gadget_pair_scores[q] = gadget_pair_score(tableau_data, q) # Time complexity O(n)
        min_column, min_node_score, min_pair, min_gadget_score = -1, -1, -1, -1
        articulation_nodes = set(rx.articulation_points(qubit_graph)) # Time complexity of O(n+edges)
        for column in range(num_qubits): # Time complexity of O(n^2)
            if column in qubit_node_set and column not in articulation_nodes:
                node_score = 0
                for j in qubit_nodes:
                    if removed_qubits[j] == 0:
                        node_score -= int(apsp[column][j])
                if not allow_permutation:
                    gadget_score = gadget_pair_scores[column]
                    if min_node_score == -1 or node_score < min_node_score or (min_node_score == node_score and gadget_score < min_gadget_score):
                        min_column = column
                        min_node_score = node_score
                        min_gadget_score = gadget_score
                        min_pair = column
                    continue
                for pair in range(num_qubits):
                    if removed_gadgets[pair] == 0:
                        if gadget_data[pair, column] != 0b00 or gadget_data[pair+num_qubits, column] != 0b00:
                            gadget_score = gadget_pair_scores[pair]
                            if min_node_score == -1 or node_score < min_node_score or (min_node_score == node_score and gadget_score < min_gadget_score):
                                min_column = column
                                min_node_score = node_score
                                min_gadget_score = gadget_score
                                min_pair = pair

        # 2) Resolve gadget pair
        reduce_row(min_pair, min_column, tableau_data, qc_out, qubit_graph) # Time complexity of O(n^2 + n*edges)

        # 3) remove node from qubit_graph and remove gadget-pair from remaining_gadgets
        qubit_graph.remove_node(min_column)
        qubit_nodes.remove(min_column)
        qubit_node_set.remove(min_column)
        removed_gadgets[min_pair] = 1
        removed_qubits[min_column] = 1
        # Update permutation
        perm_out[min_pair] = min_column

    # Correct zx in last rows last pair
    if len(qubit_nodes) > 0: 
        gadget = -1
        for g in range(num_qubits):
            if removed_gadgets[g] == 0:
                gadget = g
                break
        last_leg = qubit_nodes[0]
        if gadget_data[gadget, last_leg] == 0b11:
            add_gate_to_circuit_and_tableau("S", last_leg, gadget_data, phase_data, qc_out, removed_gadgets)
        elif gadget_data[gadget, last_leg] == 0b10:
            add_gate_to_circuit_and_tableau("H", last_leg, gadget_data, phase_data, qc_out, removed_gadgets)
        if gadget_data[gadget+num_qubits, last_leg] == 0b11:
            add_gate_to_circuit_and_tableau("V", last_leg, gadget_data, phase_data, qc_out, removed_gadgets)
        perm_out[gadget] = last_leg
 
    # Undo phase signs
    for q in range(num_qubits):
        if phase_data[q] == 1:
            qubit = -1
            for i in range(num_qubits):
                if gadget_data[q, i] != 0b00:
                    qubit = i
                    break
            add_gate_to_circuit_and_tableau("S", qubit, gadget_data, phase_data, qc_out, removed_gadgets)
            add_gate_to_circuit_and_tableau("S", qubit, gadget_data, phase_data, qc_out, removed_gadgets)
        if phase_data[q+num_qubits] == 1:
            qubit = -1
            for i in range(num_qubits):
                if gadget_data[q+num_qubits, i] != 0b00:
                    qubit = i
                    break
            add_gate_to_circuit_and_tableau("V", qubit, gadget_data, phase_data, qc_out, removed_gadgets)
            add_gate_to_circuit_and_tableau("V", qubit, gadget_data, phase_data, qc_out, removed_gadgets)
    qc_out.reverse() # First gate put on the list should be last
    return qc_out, perm_out

def reduce_row( # Time complexity of O(n^2+n*edges)
        pair: int, 
        target_qubit: int, 
        tableau_data: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray], 
        qc_out: list[tuple[str, tuple[int, ...]]], 
        qubit_graph: rx.PyGraph
        ) -> None:
    gadget_data, phase_data, removed_gadgets, removed_qubits = tableau_data
    num_qubits = gadget_data.shape[1]
    node_depth = [0 for _ in range(num_qubits)]
    gadget_graph = create_gadget_graph(gadget_data, qubit_graph, pair, target_qubit)
    while True: # Time complexity of O(n^2+n*edges)
        if len(gadget_graph.nodes()) < 2: # Only target_qubit left, we are done
            break

        # Find a node and abstract gate sequences to reduce node
        node_types, _ = get_node_types(gadget_graph, gadget_data, pair) # Time complexity of O(n)
        abs_gates, column = min_column_option(gadget_graph, node_types, target_qubit, node_depth) # (Time complexity of O(n+edges)
        for edge, type_old, type_new in abs_gates:
            current_paulis = ((int(gadget_data[pair, edge[0]]), int(gadget_data[pair, edge[1]])), 
                              (int(gadget_data[pair+num_qubits, edge[0]]), int(gadget_data[pair+num_qubits, edge[1]])))
            # Find circuit gate sequance from abstracted gate sequences
            circ_gates = GATE_MAP[(type_old, type_new, current_paulis)] # Returns (qubits), qubit1 gate, qubit2 gate
            add_cnot_and_single_qubit_gates(edge, circ_gates, tableau_data, qc_out)
        gadget_graph.remove_node(column)
    # Change last leg to Z/X
    last_leg = -1
    for q in range(num_qubits):
        if gadget_data[pair, q] != 0b00:
            last_leg = q
            break
    if gadget_data[pair, last_leg] == 0b11:
        add_gate_to_circuit_and_tableau("S", last_leg, gadget_data, phase_data, qc_out, removed_gadgets)
    elif gadget_data[pair, last_leg] == 0b10:
        add_gate_to_circuit_and_tableau("H", last_leg, gadget_data, phase_data, qc_out, removed_gadgets)
    if gadget_data[pair+num_qubits, last_leg] == 0b11:
        add_gate_to_circuit_and_tableau("V", last_leg, gadget_data, phase_data, qc_out, removed_gadgets)

def gadget_pair_score( # Time complexity of O(n)
        tableau_data: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray], 
        pair: int, 
        ) -> int:
    gadget_data, _, _, removed_qubits = tableau_data
    num_qubits = gadget_data.shape[1]
    res = 0
    for i in range(num_qubits):
        if removed_qubits[i] == 0 and (gadget_data[pair, i] != 0b00 or gadget_data[pair+num_qubits, i] != 0b00):
            res += 1
    return res

def create_gadget_graph( # Time complexity of O(n^2)
        gadget_data: np.ndarray, 
        qubit_graph: rx.PyGraph, 
        pair: int,
        target_qubit: int | None = None,
        qubit_nodes: list[int] | None = None,
        ) -> rx.PyGraph:
    G = qubit_graph.copy()
    num_qubits = gadget_data.shape[1]
    identity_nodes = [
        q for q in (G.node_indices() if qubit_nodes is None else qubit_nodes)
        if gadget_data[pair, q] == 0 and gadget_data[pair + num_qubits, q] == 0
    ]
    while identity_nodes:
        cont = False
        articulation_nodes = set(rx.articulation_points(G))
        for q in identity_nodes:
            if q != target_qubit and q not in articulation_nodes:
                cont = True
                identity_nodes.remove(q)
                G.remove_node(q)
                break
        if not cont:
            break
    return G

def get_node_types(
        gadget_graph: rx.PyGraph, 
        gadget_data: np.ndarray, 
        pair: int
        ) -> tuple[dict[int, str],int]:
    num_qubits = gadget_data.shape[1]
    node_types = {}
    nrI = 0
    for q in gadget_graph.node_indices():
        p1 = gadget_data[pair, q]
        p2 = gadget_data[pair + num_qubits, q]
        if p1 == 0 and p2 == 0:
            node_types[q] = 'I'
            nrI += 1
        elif p1 != 0 and p2 == 0:
            node_types[q] = '>'
        elif p1 == 0 and p2 != 0:
            node_types[q] = '<'
        elif p1 != p2:
            node_types[q] = 'A'
        else:
            node_types[q] = 'C'
    return node_types, nrI

def add_single_gate_to_circuit(
        qc_out: list[tuple[str, tuple[int, ...]]], 
        gate: str, 
        qubit: int
        ) -> None:
    if  gate == "I":
        pass
    else:
        qc_out.append((gate, (qubit, )))

def add_gate_to_circuit_and_tableau(
        gate: str, 
        qubit: int, 
        gadget_data: np.ndarray, 
        phase_data: np.ndarray, 
        qc_out: list[tuple[str, tuple[int, ...]]],
        removed_gadgets: np.ndarray,
        ) -> None:
    add_single_gate_to_circuit(qc_out, gate, qubit)
    append_single_gate_to_tableau(gate, qubit, gadget_data, phase_data, removed_gadgets)

def append_single_gate_to_tableau(
        gate: str, 
        qubit: int, 
        gadget_data: np.ndarray, 
        phase_data: np.ndarray,
        removed_gadgets: np.ndarray,
        ) -> None:
    gate = INVERT_GATE[gate]
    _, num_qubits = gadget_data.shape
    active_qubits = np.flatnonzero(removed_gadgets == 0)
    active_rows = np.concatenate((active_qubits, active_qubits + num_qubits))
    pauli_lookup, phase_lookup = PAULI_GATE_LOOKUPS[gate]
    paulis = gadget_data[active_rows, qubit]
    gadget_data[active_rows, qubit] = pauli_lookup[paulis]
    phase_data[active_rows] ^= phase_lookup[paulis]

def add_cnot_and_single_qubit_gates(
        edge: tuple[int, int], 
        gates: tuple[str, str], 
        tableau_data: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray], 
        qc_out: list[tuple[str, tuple[int, ...]]]
        ) -> None:
    gadget_data, phase_data, removed_gadgets, removed_qubits = tableau_data
    _, num_qubits = gadget_data.shape

    gate1,gate2 = gates
    qubit1,qubit2 = edge
    add_single_gate_to_circuit(qc_out, gate1, qubit1)
    add_single_gate_to_circuit(qc_out, gate2, qubit2)
    qc_out.append(('CX', (qubit1, qubit2)))
    # append gates to tabeau
    g1 = INVERT_GATE[gate1]
    g2 = INVERT_GATE[gate2]
    active_qubits = np.flatnonzero(removed_gadgets == 0)
    active_rows = np.concatenate((active_qubits, active_qubits + num_qubits))
    pauli1 = gadget_data[active_rows, qubit1]
    pauli2 = gadget_data[active_rows, qubit2]
    phase = phase_data[active_rows]

    pauli_lookup, phase_lookup = PAULI_GATE_LOOKUPS[g1]
    phase ^= phase_lookup[pauli1]
    pauli1 = pauli_lookup[pauli1]

    pauli_lookup, phase_lookup = PAULI_GATE_LOOKUPS[g2]
    phase ^= phase_lookup[pauli2]
    pauli2 = pauli_lookup[pauli2]

    phase ^= ((pauli1 == 0b01) & (pauli2 == 0b10)) | ((pauli1 == 0b11) & (pauli2 == 0b11))
    pauli1_new = (pauli1 & 0b01) | ((pauli1 ^ pauli2) & 0b10)
    pauli2_new = ((pauli1 ^ pauli2) & 0b01) | (pauli2 & 0b10)
    gadget_data[active_rows, qubit1] = pauli1_new
    gadget_data[active_rows, qubit2] = pauli2_new
    phase_data[active_rows] = phase

def import_pacs_ct_from_stim(tableau: stim.Tableau) -> tuple[np.ndarray, np.ndarray]:
    num_logical_qubits = len(tableau)
    gadget_data = np.zeros((num_logical_qubits*2, num_logical_qubits), dtype=np.uint8)
    phase_data = np.zeros((num_logical_qubits*2), dtype=np.uint8)
    conversion = {0: 0b00, 1: 0b01, 2: 0b11, 3: 0b10} # Stim tableaus 0=i, 1=x, 2=y, 3=z
    for i in range(num_logical_qubits):
        for j in range(num_logical_qubits):
            gadget_data[i, j] = conversion[tableau.x_output_pauli(i, j)]
            gadget_data[i+num_logical_qubits, j] = conversion[tableau.z_output_pauli(i, j)]
    conversion_phase = {1: 0, -1: 1} 
    for i in range(num_logical_qubits):
        phase_data[i] = conversion_phase[tableau.x_sign(i)]
        phase_data[i+num_logical_qubits] = conversion_phase[tableau.z_sign(i)]
    return gadget_data, phase_data