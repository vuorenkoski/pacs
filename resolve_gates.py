from typing import Any
import rustworkx as rx

from gates import apply_S, apply_H, apply_V, apply_cnot, apply_I

GATES1: list[tuple[Any, str]] = [(apply_I, 'I'), (apply_H, 'H'), (apply_V, 'V')]
GATES2: list[tuple[Any, str]] = [(apply_H, 'H'), (apply_S, 'S'), (apply_V, 'V')]

def gate_map() -> dict:
    ret = dict()
    pauli1_ops = [0b01, 0b10, 0b11, 0b00]
    pauli2_ops: list[tuple[int, int]] = []
    for op1 in pauli1_ops:
        for op2 in pauli1_ops:
            pauli2_ops.append((op1, op2))
    pauli4_ops: list[tuple[tuple[int, int], tuple[int, int]]] = []
    for op21 in pauli2_ops:
        for op22 in pauli2_ops:
            pauli4_ops.append((op21, op22))
    pauli4_ops.remove(((0b00, 0b00), (0b00, 0b00)))
    for ops in pauli4_ops:
        state_old = [' ', ' ']
        for i in range(2):
            if ops[0][i] == 0b00 and ops[1][i] == 0b00:
                state_old[i] = 'I'
            elif ops[0][i] != 0b00 and ops[1][i] == 0b00:
                state_old[i] = '>'
            elif ops[0][i] == 0b00 and ops[1][i] != 0b00:
                state_old[i] = '<'
            elif ops[0][i] == ops[1][i]:
                state_old[i] = 'C'
            else:
                state_old[i] = 'A'
        for gate1,gname1 in GATES1:
            for gate2,gname2 in GATES2:
                ops_new = [[None, None], [None, None]]
                for i in range(2):
                    ops_new[i][0], _ = gate1(ops[i][0], 0)
                    ops_new[i][1], _ = gate2(ops[i][1], 0)
                    ops_new[i][0], ops_new[i][1],_ = apply_cnot(ops_new[i][0], ops_new[i][1], 0)
                state_new = [' ', ' ']
                for i in range(2):
                    if ops_new[0][i] == 0b00 and ops_new[1][i] == 0b00:
                        state_new[i] = 'I'
                    elif ops_new[0][i] != 0b00 and ops_new[1][i] == 0b00:
                        state_new[i] = '>'
                    elif ops_new[0][i] == 0b00 and ops_new[1][i] != 0b00:
                        state_new[i] = '<'
                    elif ops_new[0][i] == ops_new[1][i]:
                        state_new[i] = 'C'
                    else:
                        state_new[i] = 'A'
                if state_old != state_new:
                    if (state_old[0]+state_old[1], state_new[0]+state_new[1], ops) not in ret:
                        ret[(state_old[0]+state_old[1], state_new[0]+state_new[1], ops)] = (gname1, gname2)
    return ret

GATE_MAP = gate_map()

def resolve_2qubits(
        qubits: tuple[int, int], 
        node_types: dict[int, str]
        ) -> tuple[list[tuple[tuple[int, int], str, str]], int, str]:
    edge1 = (qubits[0],qubits[1])
    type1 = (node_types[edge1[0]] + node_types[edge1[1]])
    all_gates = []
    priority = -1
    if type1 in ['CC', '>>', '<<', 'CA', '<A', '>A']: # --> I*    No change
        all_gates.append((edge1, type1, 'I'+type1[1]))
        priority = 0
    elif type1 in ['A>', 'A<']: # --> IA                          No change
        all_gates.append((edge1, type1, 'CA'))
        all_gates.append((edge1, 'CA', 'IA'))
        priority = 1
    elif type1 in ['AC']: # --> IA                                C --> A
        all_gates.append((edge1, type1, '>A'))
        all_gates.append((edge1, '>A', 'IA'))
        priority = 2
    elif type1 in ['CI']: # --> IC                                I --> C
        all_gates.append((edge1, type1, 'CC'))
        all_gates.append((edge1, 'CC', 'IC'))
        priority = 2
    elif type1 in ['>I', '<I']: # --> I<                          I --> <
        all_gates.append((edge1, type1, type1[0]+type1[0]))
        all_gates.append((edge1, type1[0]+type1[0], 'I'+type1[0]))
        priority = 2
    elif type1 in ['AI']: # --> IA                                I --> A
        all_gates.append((edge1, type1, 'AC'))
        all_gates.append((edge1, 'AC', '<A'))
        all_gates.append((edge1, '<A', 'IA'))
        priority = 3
    return all_gates, priority, type1

def resolve_3qubits(
        qubits: tuple[int, int, int], 
        node_types: dict[int, str]
        ) -> tuple[list[tuple[tuple[int, int], str, str]], int, str]:
    edge1 = (qubits[0],qubits[1])
    edge2 = (qubits[1],qubits[2])
    type1 = (node_types[edge1[0]] + node_types[edge1[1]])
    type2 = (node_types[edge2[0]] + node_types[edge2[1]])
    all_gates = []
    priority = -1
    if type1 == 'AA':
        if type2 in ['AA']: # AAA -> ICA, better than IA>
            all_gates.append((edge1, 'AA', 'C<'))
            all_gates.append((edge2, '<A', 'CA'))
            all_gates.append((edge1, 'CC', 'IC'))
            priority = 3
        elif False and type2 in ['AA']: # AAA -> IA>, could be also IA<, ICA, I<A, I>A
            all_gates.append((edge2, 'AA', '<>'))
            all_gates.append((edge1, 'A<', 'CA'))
            all_gates.append((edge1, 'CA', 'IA'))
            priority = 3
        elif type2 in ['A>']: # AA> -> I<>, No significant difference to IAA result
            all_gates.append((edge1, 'AA', '<C'))
            all_gates.append((edge2, 'C>', '<>'))
            all_gates.append((edge1, '<<', 'I<'))
            priority = 3
        elif type2 in ['A<']: # AA> -> I<X
            all_gates.append((edge1, 'AA', '>C'))
            all_gates.append((edge2, 'C<', '><'))
            all_gates.append((edge1, '>>', 'I>'))
            priority = 3
        elif False and type2 in ['A>', 'A<']: # AA> -> IAA, no significant difference to previous
            all_gates.append((edge2, type2, 'CA'))
            all_gates.append((edge1, 'AC', '<A'))
            all_gates.append((edge1, '<A', 'IA'))
            priority = 3
        elif type2 in ['AC']: # AAC -> IAA
            all_gates.append((edge2, 'AC', '>A'))
            all_gates.append((edge1, 'A>', 'CA'))
            all_gates.append((edge1, 'CA', 'IA'))
            priority = 3
        elif type2 in ['AI']: # AAI -> IAA
            all_gates.append((edge2, 'AI', 'AC'))
            all_gates.append((edge2, 'AC', '>A'))
            all_gates.append((edge1, 'A>', 'CA'))
            all_gates.append((edge1, 'CA', 'IA'))
            priority = 4
    elif type1 in ['<>', '><']:
        if type2 in ['<A', '>A']: # <>A -> IAC
            all_gates.append((edge2, type2, 'AC'))
            all_gates.append((edge1, type1[0]+'A', 'IA'))
            priority = 2
        elif type2 in ['<>', '><', '<C', '>C']: # <>C -> IAA
            all_gates.append((edge2, type2, 'AA'))
            all_gates.append((edge1, type1[0]+'A', 'IA'))
            priority = 2
        elif type2 in ['<I', '>I']: #  <>I -> I<>
            all_gates.append((edge2, type2, type2[0]+type2[0]))
            all_gates.append((edge2, type2[0]+type2[0], 'I'+type2[0]))
            all_gates.append((edge1, type1[0]+'I', type1[0]+type1[0]))
            all_gates.append((edge1, type1[0]+type1[0], 'I'+type1[0]))
            priority = 4
        elif type2 in ['<<', '>>']: # <>> -> I<>
            all_gates.append((edge2, type2, 'I'+type2[1]))
            all_gates.append((edge1, type1[0]+'I', type1[0]+type1[0]))
            all_gates.append((edge1, type1[0]+type1[0], 'I'+type1[0]))
            priority = 3
    elif type1 in ['C<', 'C>']:
        if type2 in ['<A', '>A']: # C<A -> IAC
            all_gates.append((edge2, type2, 'AC'))
            all_gates.append((edge1, 'CA', 'IA'))
            priority = 2
        elif type2 in ['<C', '>C', '<>', '><']: # C<C -> IAA
            all_gates.append((edge2, type2, 'AA'))
            all_gates.append((edge1, 'CA', 'IA'))
            priority = 2
        elif type2 in ['<I', '>I']: # C<I -> IC<
            all_gates.append((edge2, type2, type2[0]+type2[0]))
            all_gates.append((edge2, type2[0]+type2[0], 'I'+type2[0]))
            all_gates.append((edge1, 'CI', 'CC'))
            all_gates.append((edge1, 'CC', 'IC'))
            priority = 4
        elif type2 in ['<<', '>>']: # C<< -> IC<
            all_gates.append((edge2, type2, 'I'+type2[1]))
            all_gates.append((edge1, 'CI', 'CC'))
            all_gates.append((edge1, 'CC', 'IC'))
            priority = 3
    elif type1 in ['<C', '>C']:
        if type2 in ['C<', 'C>']: # <C< -> IAA
            all_gates.append((edge2, type2, 'AA'))
            all_gates.append((edge1, type1[0]+'A', 'IA'))
            priority = 2
        elif type2 in ['CA']: # <CA -> I<A
            all_gates.append((edge2, type2, type1[0]+'A'))
            all_gates.append((edge1, type1[0]+type1[0], 'I'+type1[0]))
            priority = 2
        elif type2 in ['CC']: # <CC -> I<C
            all_gates.append((edge2, type2, 'IC'))
            all_gates.append((edge1, type1[0]+'I', type1[0]+type1[0]))
            all_gates.append((edge1, type1[0]+type1[0], 'I'+type1[0]))
            priority = 3
        elif type2 in ['CI']: # <CI -> I<C
            all_gates.append((edge2, type2, 'CC'))
            all_gates.append((edge2, 'CC', 'IC'))
            all_gates.append((edge1, type1[0]+'I', type1[0]+type1[0]))
            all_gates.append((edge1, type1[0]+type1[0], 'I'+type1[0]))
            priority = 4
    return all_gates, priority, type1 + type2[1]

def min_column_option( # time complexity of O(n + edges)
        graph: rx.PyGraph, 
        node_types: dict[int, str],
        target_qubit: int,
        node_depth: list[int],
        ) -> tuple[list[tuple[tuple[int, int], str, str]], int]:
    cut = set(rx.articulation_points(graph)) # Time complexity of O(n + edges)
    min_gates = []
    min_priority = -1
    min_depth = -1
    min_qubits = (-1,-1,-1)
    for q1 in graph.node_indices(): # O(n)
        if q1 in cut or q1 == target_qubit:
            continue
        q2 = next(iter(graph.neighbors(q1)))
        # Check 2 qubit options
        gates, priority, etype = resolve_2qubits((q1,q2), node_types)
        max_depth_2q = max(node_depth[q1], node_depth[q2])
        if priority != -1:
            if min_priority == -1 or min_priority > priority or (min_priority == priority and max_depth_2q<min_depth):
                min_gates = gates
                min_priority = priority
                min_depth = max_depth_2q
                min_qubits = (q1,q2,-1)
        else: # Check 3 qubit options
            qubits3 = [q3 for q3 in graph.neighbors(q2) if q3 != q1]
            q3 = qubits3[0]
            gates, priority,etype = resolve_3qubits((q1,q2,q3), node_types)
            if priority != -1:
                max_depth = max(max_depth_2q, node_depth[q3])
                if min_priority == -1 or min_priority > priority or (min_priority == priority and max_depth<min_depth):
                    min_gates = gates
                    min_priority = priority
                    min_depth = max_depth
                    min_qubits = (q1,q2,q3)
    if min_gates == []:
        print('ERROR. no edge options found. graph has nodes:', graph.nodes(), 'edges:', graph.edges())
        print('target qubit:', target_qubit)
        for n in graph.node_indices():
            print('node', n, 'type', node_types[n])
        input()
    node_depth[min_qubits[1]] = min_depth + 1
    if min_qubits[2] != -1:
        node_depth[min_qubits[2]] = min_depth + 1
    return min_gates, min_qubits[0]

