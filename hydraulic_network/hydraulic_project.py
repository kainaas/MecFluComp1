from network import *
from Darcy_friction_factor import *

import numpy as np
import matplotlib.pyplot as plt

pos = {
    1:  (1.2, 3.0),
    2:  (1.2, 1.5),
    3:  (1.2, 0.0),
    4:  (2.8, 3.0),
    5:  (2.8, 1.5),
    6:  (2.8, 0.0),
    7:  (4.3, 3.0),
    8:  (4.3, 1.5),
    9:  (4.3, 0.0),
    10: (6.1, 3.0),
    11: (6.1, 1.5),
    12: (6.1, 0.0),
    13: (0.0, 1.5),   # Reservatório esquerdo (ligado ao nó 1 via P1)
    14: (2.1, 0.55),  # Reservatório central (ligado ao nó 5 via P2)
    15: (5.2, 1.5),   # Reservatório direito (ligado aos nós 10 e 12)
}


def peak_factor(t: float) -> float:
    hour = 60.0 * 60.0 #seconds
    if t < 3.0 * hour:
        return 0.5
    elif t < 6.0 * hour:
        return 0.2
    elif t < 9.0 * hour:
        return 1.0
    elif t < 12.0 * hour:
        return 1.4
    elif t < 19.0 * hour:
        return 1.1
    elif t < 22.0 * hour:
        return 1.6
    else:
        return 1.1


if __name__ == "__main__":
    # Physical properties
    eps = 0.2e-3  # Roughness [m]

    nu = 0.893e-6

    net = Network(15, nu)

    # Pumps
    pump1 = Pump(np.array([0.15, 0.25, 0.35]), np.array([50.0, 47.0, 42.0]))
    pump2 = Pump(np.array([0.20, 0.25, 0.30]), np.array([30.0, 28.0, 25.0]))
    
    # Nodes
    #Node 13: tank to the left
    #Node 14: tank in the middle
    #Node 15: tank in the right
    S1 = lambda H: np.pi * 10.0**2
    S2 = lambda H: np.pi * 10.0**2
    S3 = lambda H: np.pi * 10.0**2
    
    net.add_tank(13, 210.0, S1)
    net.add_tank(14, 210.0, S2)
    net.add_tank(15, 200.0, S3)
    
    
    # Edges
    edge1 = Edge(13, 1, eps, 0.4, 3500.0)
    edge1.add_pump(pump1)

    edge2 = Edge(1, 4, eps, 0.3, 2000.0)

    edge3 = Edge(1, 2, eps, 0.3, 1500.0)

    edge4 = Edge(2, 5, eps, 0.3, 2000.0)

    edge5 = Edge(2, 3, eps, 0.25, 1500.0)

    edge6 = Edge(3, 6, eps, 0.30, 3000.0)

    edge7 = Edge(4, 5, eps, 0.3, 1500.0)

    edge8 = Edge(5, 6, eps, 0.25, 1500.0)

    edge9 = Edge(4, 7, eps, 0.3, 1800.0)
    
    edge10 = Edge(6, 9, eps, 0.25, 1800.0)

    edge11 = Edge(7, 8, eps, 0.25, 1500.0)

    edge12 = Edge(8, 9, eps, 0.25, 1500.0)

    edge13 = Edge(7, 10, eps, 0.2, 2200.0)

    edge14 = Edge(10, 15, eps, 0.25, 1000.0)

    edge15 = Edge(9, 12, eps, 0.2, 2200.0)

    edge16 = Edge(12, 15, eps, 0.25, 1000.0)

    edge17 = Edge(10, 11, eps, 0.20, 1500.0)

    edge18 = Edge(11, 12, eps, 0.2, 1500.0)

    edge19 = Edge(14, 5, eps, 0.35, 500.0) #Edge not listed
    edge19.add_pump(pump2)

    for edge in [edge1, edge2, edge3, edge4, edge5, edge6, 
                 edge7, edge8, edge9, edge10, edge11, edge12, 
                 edge13, edge14, edge15, edge16, edge17, edge18, edge19]:
        net.add_edge(edge)

    
    #Demands
    net.add_demand(1, -0.025)
    net.add_demand(2, -0.06)
    net.add_demand(3, -0.05)
    net.add_demand(4, -0.03)
    net.add_demand(5, -0.03)
    net.add_demand(6, -0.04)
    net.add_demand(7, -0.025)
    net.add_demand(8, -0.03)
    net.add_demand(9, -0.03)
    net.add_demand(10, -0.03)
    net.add_demand(11, -0.02)
    net.add_demand(12, -0.03)
    
    net.add_peak_factor(peak_factor)

    #Solving static
    net.assemble()
    q,h,v = net.solve_network()

    sum_cL = np.sum(net.cL)

    mass_conservation_nominal = np.sum(v) + sum_cL
    print("Consevação de massa nominal:",mass_conservation_nominal)

    print("\nRESERVOIR FLOWS")
    for i, vi in enumerate(v, start=1):
        print(f"Reservoir {i}: {vi:.6f} m³/s")
    plot_network(net, q,h,v, title="Regime nominal da rede", pos=pos, color_by_values=True)

    print("\nHYDRAULIC HEADS")
    for i, hi in enumerate(h, start=1):
        print(f"Node {i}: {hi:.6f} m")

    print("\nFLOW")
    for i, qi in enumerate(q, start=1):
        print(f"Edge {i}: {qi:.6f} m³/s")


    T, Q, H, V = net.solve_dynamic(300.0, (0.0, 24.0 * 60 * 60))

    mass_cons_day = [np.sum(V[i]) + sum_cL * peak_factor(T[i]) for i in range(len(V))]

    flow_tank1 = np.array([V[i][0] for i in range(len(V))])
    flow_tank2 = np.array([V[i][1] for i in range(len(V))])
    flow_tank3 = np.array([V[i][2] for i in range(len(V))])


    head_tank1 = np.array([H[i][12] for i in range(len(H))])
    head_tank2 = np.array([H[i][13] for i in range(len(H))])
    head_tank3 = np.array([H[i][14] for i in range(len(H))])
    
    demands = np.array([-sum_cL * peak_factor(T[i]) for i in range(len(T))])

    plot_network(net, Q[0], H[0], V[0], title="Operação da rede no começo do dia", pos=pos, color_by_values=True)
    plot_network(net, Q[-1], H[-1], V[-1], title="Operação da rede no fim do dia", pos=pos, color_by_values=True)

    fig = plt.figure(figsize=(1800, 1000, 'px'))
    ax = fig.add_subplot(111)
    
    ax.plot(np.array(T)/3600.0, mass_cons_day)
    ax.set_title(r"Erro na conservação de massa ($m^3/s$)")
    ax.set_ylabel(r"vazões - demandas")
    ax.set_xlabel("Tempo (horas)")

    fig2 = plt.figure(figsize=(1800, 1000, 'px'))
    ax2 = fig2.add_subplot(121)
    ax3 = fig2.add_subplot(122)

    ax2.plot(np.array(T)/3600.0, flow_tank1*1000, label="Vazão no tanque 13")
    ax2.plot(np.array(T)/3600.0, flow_tank2*1000, label="Vazão no tanque 14")
    ax2.plot(np.array(T)/3600.0, flow_tank3*1000, label="Vazão no tanque 15")
    ax2.plot(np.array(T)/3600.0, demands*1000, label="Demandas")
    ax2.plot([0.0, 24.0], [0.0, 0.0], 'k--')
    ax2.legend()
    ax2.set_title(r"Vazões dos tanques e demandas($L/s$)")
    ax2.set_xlabel("Tempo (horas)")
    ax2.set_ylabel(r"($L/s$)")

    ax3.plot(np.array(T)/3600.0, head_tank1, label="Head no tanque 13")
    ax3.plot(np.array(T)/3600.0, head_tank2, label="Head no tanque 14")
    ax3.plot(np.array(T)/3600.0, head_tank3, label="Head no tanque 15")
    ax3.legend()
    ax3.set_title(r"Heads nos tanques ($m$)")
    ax3.set_xlabel("Tempo (horas)")
    ax3.set_ylabel(r"heads ($m$)")


    plt.show()

    animate_network(net, T, Q, H, V, pos=pos,interval=50, save_path="./imgs/anim.gif")