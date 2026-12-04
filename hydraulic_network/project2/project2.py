import sys
sys.path.append("../")

from network import *
import pandas as pd
import numpy as np

pos = {
    # Reservatório e tronco principal superior (1 -> 2 -> 3 -> 4)
    62: (0.0, 10.6),
    1:  (1.0, 8.8),
    2:  (4.4, 8.8),
    3:  (7.8, 8.8),
    4:  (11.2, 8.8),

    # Setor esquerdo (nós 48–61 em torno do nó 6)
    60: (0.0, 7.0),
    61: (1.0, 7.0),
    49: (2.0, 7.0),
    50: (3.0, 7.0),
    51: (4.0, 7.0),
    59: (0.0, 5.5),
    48: (2.0, 6.2),
    52: (4.0, 6.0),
    53: (4.0, 5.0),
    6:  (2.0, 5.5),
    58: (0.0, 4.0),
    57: (1.0, 4.0),
    56: (2.0, 4.0),
    55: (3.0, 4.0),
    54: (4.0, 4.0),

    # Setor central (nós 27–47 em torno do nó 5)
    41: (5.2, 7.4),
    42: (6.3, 7.4),
    43: (7.4, 7.4),
    45: (9.6, 7.4),
    40: (5.2, 6.6),
    44: (7.4, 6.6),
    46: (9.6, 6.6),
    47: (9.6, 6.2),
    38: (5.2, 5.8),
    39: (6.3, 5.8),
    28: (7.4, 5.8),
    29: (8.5, 5.8),
    30: (9.6, 5.8),
    37: (5.2, 4.4),
    27: (7.4, 5.0),
    5:  (7.4, 4.2),
    31: (9.6, 4.4),
    36: (5.2, 3.0),
    35: (6.3, 3.0),
    34: (7.4, 3.0),
    33: (8.5, 3.0),
    32: (9.6, 3.0),

    # Setor direito (nós 7–26) ligado ao nó 4
    15: (12.6, 8.8),
    16: (14.2, 8.8),
    17: (15.8, 8.8),
    19: (17.4, 8.8),
    20: (19.0, 8.8),
    21: (20.2, 8.8),
    14: (12.6, 7.7),
    18: (15.8, 7.7),
    22: (20.2, 7.7),
    8:  (12.6, 6.6),
    9:  (14.2, 6.6),
    10: (15.8, 6.6),
    24: (18.0, 6.6),
    23: (20.2, 6.6),
    7:  (12.6, 5.4),
    13: (12.6, 4.2),
    12: (14.2, 4.2),
    11: (15.8, 4.2),
    26: (18.0, 4.2),
    25: (20.2, 4.2),
}


if __name__ == "__main__":
    eps = 0.2e-3  # Roughness [m]

    nu = 0.893e-6

    net = Network(62, nu)



    df = pd.read_csv("data.csv")

    L = df["L_m"]
    Origin = df["Origem"]
    Destiny = df["Destino"]
    D = df["D_m"]

    Nodes = df["Node"]
    Demands = df["Q_lps"]



    for i in range(len(L)):
        O = Origin[i]
        if O == "-":
            O = 62
        O = int(O)

        Des = int(Destiny[i])
        D_e = float(D[i])
        L_e = L[i]
        edge = Edge(O, Des, eps, D_e, L_e)
        net.add_edge(edge)
    
    mean_height = df["Z_m"].mean()

    Hr = 54.0 - mean_height

    for i in range(len(Nodes)):
        N = Nodes[i]
        if np.isnan(N):
            continue
        N = int(N)
        Demand = -0.001 * float(Demands[i])
        net.add_demand(N, Demand)

    net.add_tank(62, Hr)

    net.assemble()
    Q,H,V = net.solve_network()

    plot_network(net, Q, H, V, pos=pos, title="Regime nominal da rede de João Pessoa",color_by_values=True)


    flow_paper = pd.read_csv("R19_flows.csv")
    flow_paper = flow_paper["flow_m3_s"].to_numpy()

    max_error = np.max(np.abs(flow_paper - np.abs(Q)))
    ME = np.mean(np.abs(flow_paper - np.abs(Q)))
    print(ME)
    print(max_error)


