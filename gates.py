import numpy as np

def apply_cnot(p1, p2, phase):
    """Apply CNOT gate to two Pauli operators represented as 2-bit integers. Returns new Paulis and phase change.
    :param p1: Pauli operator of control qubit represented as 2-bit integer (00=I, 01=X, 10=Z, 11=Y)
    :param p2: Pauli operator of target qubit represented as 2-bit integer (00=I, 01=X, 10=Z, 11=Y)
    :return: Tupple (new Pauli operator of control qubit, new Pauli operator of target qubit, phase change)"""

    if (p1 == 0b01 and p2 == 0b10) or (p1 == 0b11 and p2 == 0b11):
        phase ^= 1
    pauli1 = (p1 & 0b01) | ((p1 ^ p2) & 0b10)
    pauli2 = ((p1 ^ p2) & 0b01) | (p2 & 0b10)
    return pauli1, pauli2, phase

def apply_Vdg(p, phase): # z xor x, z: Z->Y, Y->Z, X->X 
    """Apply Vdg gate to Pauli operator represented as 2-bit integer. Returns new Pauli and phase change.
    :param p: Pauli operator represented as 2-bit integer (00=I, 01=X, 10=Z, 11=Y)
    :return: Tupple (new Pauli operator, phase change)"""

    if p == 0b11:
        phase ^= 1
    return ((0b01 & p) ^ (p >> 1)) | (0b10 & p), phase

def apply_V(p, phase): # z xor x, z: Z->Y, Y->Z, X->X 
    """Apply V gate to Pauli operator represented as 2-bit integer. Returns new Pauli and phase change.
    :param p: Pauli operator represented as 2-bit integer (00=I, 01=X, 10=Z, 11=Y)
    :return: Tupple (new Pauli operator, phase change)"""

    if p == 0b10:
        phase ^= 1
    return ((0b01 & p) ^ (p >> 1)) | (0b10 & p), phase

def apply_Sdg(p, phase): # x, z xor x: X->Y, Y->X, Z->Z
    """Apply Sdg gate to Pauli operator represented as 2-bit integer. Returns new Pauli and phase change.
    :param p: Pauli operator represented as 2-bit integer (00=I, 01=X, 10=Z, 11=Y)
    :return: Tupple (new Pauli operator, phase change)"""

    if p == 0b01:
        phase ^= 1
    return 0b01 & p | ((0b10 & p) ^ ((p & 0b01) << 1)), phase

def apply_S(p, phase): # x, z xor x: X->Y, Y->X, Z->Z
    """Apply S gate to Pauli operator represented as 2-bit integer. Returns new Pauli and phase change.
    :param p: Pauli operator represented as 2-bit integer (00=I, 01=X, 10=Z, 11=Y)
    :return: Tupple (new Pauli operator, phase change)"""

    if p == 0b11:
        phase ^= 1
    return 0b01 & p | ((0b10 & p) ^ ((p & 0b01) << 1)), phase

def apply_VSdg(p, phase): # x, z xor x: X->Y, Y->X, Z->Z
    """Apply VS gate to Pauli operator represented as 2-bit integer. Returns new Pauli and phase change.
    :param p: Pauli operator represented as 2-bit integer (00=I, 01=X, 10=Z, 11=Y)
    :return: Tupple (new Pauli operator, phase change)"""

    p, phase = apply_Vdg(p, phase)
    p, phase = apply_Sdg(p, phase)
    return p, phase

def apply_SVdg(p, phase): # x, z xor x: X->Y, Y->X, Z->Z
    """Apply SV gate to Pauli operator represented as 2-bit integer. Returns new Pauli and phase change.
    :param p: Pauli operator represented as 2-bit integer (00=I, 01=X, 10=Z, 11=Y)
    :return: Tupple (new Pauli operator, phase change)"""

    p, phase = apply_Sdg(p, phase)
    p, phase = apply_Vdg(p, phase)
    return p, phase

def apply_I(p, phase):
    """Apply I gate to Pauli operator represented as 2-bit integer. Returns new Pauli and phase change.
    :param p: Pauli operator represented as 2-bit integer (00=I, 01=X, 10=Z, 11=Y)
    :return: Tupple (new Pauli operator, phase change)"""

    return p, phase

def apply_H(p, phase):
    """Apply H gate to Pauli operator represented as 2-bit integer. Returns new Pauli and phase change.
    :param p: Pauli operator represented as 2-bit integer (00=I, 01=X, 10=Z, 11=Y)
    :return: Tupple (new Pauli operator, phase change)"""

    if p == 0b11:
        phase ^= 1
    return p >> 1 | (p & 0b01) << 1, phase

def _make_pauli_lookup(gate):
    results = [gate(pauli, 0) for pauli in range(4)]
    return (
        np.array([pauli for pauli, _ in results], dtype=np.uint8),
        np.array([phase for _, phase in results], dtype=np.uint8),
    )

PAULI_GATE_LOOKUPS = {
    gate_name: _make_pauli_lookup(gate)
    for gate, gate_name in ((apply_I, "I"), (apply_H, "H"), (apply_V, "V"), (apply_S, "S"), (apply_Sdg, "Sdg"), (apply_Vdg, "Vdg"))
}

INVERT_GATE = {
    "I": "I",
    "H": "H",
    "V": "Vdg",
    "S": "Sdg",
    "Sdg": "S",
    "Vdg": "V",
}