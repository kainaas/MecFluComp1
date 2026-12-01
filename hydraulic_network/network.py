import sys
sys.path.append("./../../src")

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import networkx as nx

from Darcy_friction_factor import Colebrook_White

from scipy.optimize import root

g = 9.81

class Functions:
    def __init__(self):
        self.funcs = []

    def add_func(self, func:callable):
        self.funcs.append(func)

    def __call__(self, array: np.array):
        return [f(array[i]) for i, f in enumerate(self.funcs)]


class Pump:
    def __init__(self, Q:np.array, Hp:np.array):
        """
        Parameters
        ----------
        Q: np.array
            Array containing 3 values of the volumetric flow
        Hp: np.array
            Corresponding array of the pump's output hydraulic head
        """
        self. p = np.polyfit(Q, Hp, deg=2)

    def get_polynomial_coeffs(self):
        return self.p

    def get_Hp(self, Q: float):
        return np.polyval(self.p, Q)





class Edge:
    def __init__(self, origin: int, destiny: int, eps: float, D:float, L: float):
        self.origin = origin - 1 #values from 1 to n -> 0 to n-1
        self.destiny = destiny - 1
        self.eps = eps
        self.D = D
        self.L = L
        self.has_pump = False
        self.pump = None
        self.Area = np.pi * (D/2.0)**2

        self.local_loss = []

    def add_pump(self, pump: Pump):
        self.pump = pump
        self.has_pump = True

    def add_loss(self, K:float):
        self.local_loss.append(K)






class Network:
    def __init__(self, num_nodes: int, cinematic_viscosity: float):
        self.num_nodes = num_nodes
        self.num_edges = 0
        self.edges = []
        
        self.nu = cinematic_viscosity

        self.Ir = [] #index of tanks
        self.HR = [] #Hydraulic head of each tank
        self.S = [] #List of Surface area of tanks in function of H


        self.demands = {} #index of each node (keys) to the demand (value)
        self.peak_factor = None


    def add_edge(self, edge: Edge):
        self.edges.append(edge)
        self.num_edges = self.num_edges + 1

    def add_tank(self, index:int, head:float, S:callable | None = None):
        self.Ir.append(index-1)
        self.HR.append(head)
        if not S is None:
            self.S.append(S)

    def add_demand(self, index: int, demand:float):
        self.demands[index-1] = demand


    def add_peak_factor(self, fp: callable):
        self.peak_factor = fp

    def assemble(self):
        m = self.num_edges
        n = self.num_nodes

        self.co = []
        self.phi = Functions()

        for edge in self.edges:
            ori = edge.origin
            des = edge.destiny
            self.co.append([ori, des])

            L = edge.L
            D = edge.D
            Area = edge.Area
            eps = edge.eps
            K = 0.0
            if len(edge.local_loss) != 0:
                for Ke in edge.local_loss:
                    K += Ke
            if edge.has_pump:
                pump = edge.pump

                phi_i = lambda q, L=L, D=D, eps=eps, pump=pump: (
                    8.0 * Colebrook_White(
                        4.0 * abs(q) / (np.pi * D * self.nu),
                        eps / D
                    )[0] * L / (g * np.pi**2 * D**5)
                    * abs(q) * q 
                    - pump.get_Hp(q) 
                    + K / (2.0 * g * Area**2) * abs(q) * q

                )
            else:
                phi_i = lambda q, L=L, D=D, eps=eps: (
                    8.0 * Colebrook_White(
                        4.0 * abs(q) / (np.pi * D * self.nu),
                        eps / D
                    )[0] * L / (g * np.pi**2 * D**5)
                    * abs(q) * q
                )

            self.phi.add_func(phi_i)

        self.co = np.array(self.co)

        self.cL = np.zeros(self.num_nodes)
        for key, val in self.demands.items():
            self.cL[key] = val



    def residue(self, x):
        m = self.num_edges
        n = self.num_nodes
        q,h,v  = x[:m], x[m:m + n], x[m+n:]
        r_ener = h[self.co[:,0]] - h[self.co[:,1]] - self.phi(q)
        ATq = np.zeros(n)

        np.add.at(ATq, self.co[:,0], q)
        np.add.at(ATq, self.co[:,1], -q)
        r_mass = ATq - self.cL
        r_mass[self.Ir] -= v
        r_res = h[self.Ir] - self.HR

        return np.concatenate([r_ener, r_mass, r_res])
        

    def solve_network(self, Newton_starting_point: np.array | None = None):
        """
        Must run assemble() before using this method
        """
        m = self.num_edges
        n = self.num_nodes
        if Newton_starting_point is None:
            x0 = np.concatenate([0.01 * np.ones(m), np.full(n, np.array(self.HR).mean()), np.zeros(len(self.Ir))])
        else:
            x0 = Newton_starting_point
        sol = root(self.residue, x0, method='hybr', tol=1.0e-12)
        q, h, v = sol.x[:m], sol.x[m:m+n], sol.x[m+n:]
        print(sol.success, np.abs(self.residue(sol.x)).max())
        return q, h, v
    


    def solve_dynamic(
        self,
        dt: float,
        T: tuple[float, float],
        method: str = "explicit_euler"
    ):
        """
        Method may be "explicit_euler" or "implicit_euler"
        """
        if self.peak_factor is None:
            raise RuntimeError("No peak factor given")
        if len(self.S) != len(self.Ir):
            raise RuntimeError("Some tanks do not have a surface area function")
        self.assemble()
        m = self.num_edges
        n = self.num_nodes

        original_cL = self.cL.copy()
        original_HR = self.HR.copy()

        t = T[0]
        Tf = T[1]

        step = 0

        T, Q, H, V = [], [], [], []

        while (t <= Tf):
            print(f"step {step} \t time: {t}")
            self.cL = self.peak_factor(t) * original_cL
            if step == 0:
                q, h, v = self.solve_network()
            else:
                x0 = np.concatenate([Q[-1], H[-1], V[-1]])
                q,h,v = self.solve_network(x0)
            T.append(t)
            Q.append(q)
            H.append(h)
            V.append(v)


            for i, hr in enumerate(self.HR):
                self.HR[i] = hr - dt * v[i]/self.S[i](hr) 

            step += 1
            t = T[0] + step*dt

        self.HR = original_HR
        self.cL = original_cL
        
        return T, Q, H, V




def plot_network(
    net: Network,
    q,
    h,
    v,
    pos: dict | None = None,
    ax: plt.Axes | None = None,
    show: bool = True,
    title: str = "Hydraulic Network State"
):
    """
    Plots the hydraulic network topology and state variables (flow rates,
    hydraulic heads, demands, and reservoir flows) using NetworkX and Matplotlib.

    Parameters
    ----------
    net : Network
        Network object containing nodes, edges, tanks, and demands.
    q : array-like
        Volumetric flow rate on each edge [m³/s].
    h : array-like
        Hydraulic head at each node [m].
    v : array-like
        Flow rate exchanged at each reservoir / tank [m³/s].
    pos : dict, optional
        Dictionary mapping 1-based node IDs to (x, y) coordinates.
        If None, Kamada-Kawai layout (or Spring layout fallback) is computed.
    ax : matplotlib.axes.Axes, optional
        Axes object on which to draw. If None, a new figure is created.
    show : bool, default=True
        Whether to call plt.show() after rendering.
    title : str, default="Hydraulic Network State"
        Plot title.

    Returns
    -------
    fig : matplotlib.figure.Figure
    ax : matplotlib.axes.Axes
    """
    q_arr = np.asarray(q)
    h_arr = np.asarray(h)
    v_arr = np.asarray(v)

    if ax is None:
        fig, ax = plt.subplots(figsize=(13, 8))
    else:
        fig = ax.figure

    G = nx.DiGraph()
    for i in range(1, net.num_nodes + 1):
        G.add_node(i)

    edge_labels = {}
    edge_colors = []
    edge_widths = []

    for idx, edge in enumerate(net.edges):
        u = edge.origin + 1
        w = edge.destiny + 1
        G.add_edge(u, w, index=idx+1)
        qi = q_arr[idx]
        flow_str = f"{qi*1000:+.2f} L/s"

        if edge.has_pump:
            edge_labels[(u, w)] = f"E{idx+1} [Pump]\n{flow_str}"
            edge_colors.append("#d6336c")  # Crimson/Magenta for pump
            edge_widths.append(2.5)
        else:
            edge_labels[(u, w)] = f"E{idx+1}\n{flow_str}"
            edge_colors.append("#1c7ed6")  # Blue for pipe
            edge_widths.append(1.8)

    # Node positions
    if pos is None:
        try:
            pos = nx.kamada_kawai_layout(G)
        except Exception:
            pos = nx.spring_layout(G, seed=42, k=1.5)

    # Classify nodes and create labels
    tanks_set = set(net.Ir)
    tank_v_map = {tank_node: v_arr[r_idx] for r_idx, tank_node in enumerate(net.Ir)}

    node_colors = []
    node_annotations = {}

    for i in range(net.num_nodes):
        node_id = i + 1
        hi = h_arr[i]
        info_lines = [f"Node {node_id}", f"h = {hi:.2f} m"]

        if i in tanks_set:
            node_colors.append("#4dabf7")  # Sky Blue for reservoir
            v_val = tank_v_map[i]
            info_lines.append(f"Res: {v_val*1000:+.2f} L/s")
        elif i in net.demands and abs(net.demands[i]) > 1e-9:
            node_colors.append("#ff922b")  # Orange for demand
            dem_val = abs(net.demands[i])
            info_lines.append(f"Dem: {dem_val*1000:.2f} L/s")
        else:
            node_colors.append("#69db7c")  # Light Green for regular junction

        node_annotations[node_id] = "\n".join(info_lines)

    # Draw nodes
    nx.draw_networkx_nodes(
        G, pos, ax=ax,
        node_color=node_colors,
        node_size=1200,
        edgecolors="#343a40",
        linewidths=2.0
    )

    # Draw node numbers inside node markers
    nx.draw_networkx_labels(
        G, pos, ax=ax,
        labels={i: str(i) for i in G.nodes()},
        font_size=12,
        font_weight="bold",
        font_color="#212529"
    )

    # Annotate node state variables (head, demand, reservoir exchange)
    for node_id, (x, y) in pos.items():
        text = node_annotations[node_id]
        ax.annotate(
            text,
            xy=(x, y),
            xytext=(0, -32),
            textcoords="offset points",
            ha="center",
            va="top",
            fontsize=8.5,
            bbox=dict(
                boxstyle="round,pad=0.25",
                facecolor="#f8f9fa",
                edgecolor="#adb5bd",
                alpha=0.9
            )
        )

    # Draw directed edges
    nx.draw_networkx_edges(
        G, pos, ax=ax,
        edge_color=edge_colors,
        width=edge_widths,
        arrows=True,
        arrowsize=18,
        arrowstyle="-|>",
        node_size=1200,
        connectionstyle="arc3,rad=0.06"
    )

    # Draw edge labels (edge ID + flow rate)
    nx.draw_networkx_edge_labels(
        G, pos, ax=ax,
        edge_labels=edge_labels,
        font_size=8,
        bbox=dict(
            boxstyle="round,pad=0.2",
            facecolor="white",
            edgecolor="#ced4da",
            alpha=0.88
        )
    )

    # Custom legend
    legend_elements = [
        Line2D([0], [0], marker="o", color="w", label="Reservoir / Tank",
               markerfacecolor="#4dabf7", markeredgecolor="#343a40", markersize=12),
        Line2D([0], [0], marker="o", color="w", label="Demand Node",
               markerfacecolor="#ff922b", markeredgecolor="#343a40", markersize=12),
        Line2D([0], [0], marker="o", color="w", label="Junction Node",
               markerfacecolor="#69db7c", markeredgecolor="#343a40", markersize=12),
        Line2D([0], [0], color="#1c7ed6", lw=2, label="Pipe Edge"),
        Line2D([0], [0], color="#d6336c", lw=2.5, label="Pump Edge")
    ]
    ax.legend(handles=legend_elements, loc="upper left", framealpha=0.9, fontsize=9)

    ax.set_title(title, fontsize=14, fontweight="bold", pad=15)
    ax.axis("off")
    plt.tight_layout()

    if show:
        plt.show()

    return fig, ax




if __name__ == "__main__":
    
    # Physical properties
    eps = 0.05e-3  # Roughness [m]

    nu = 0.893e-6

    # Create network
    net = Network(num_nodes=7, cinematic_viscosity=nu)

    # Pump curve: Hp = 30 - 2000 Q²
    pump = Pump(
        Q=np.array([0.0, 0.1, 0.2]),
        Hp=np.array([30.0, 10.0, -50.0])
    )

    # -------------------------------------------------
    # EDGES
    # Edge: origin, destiny, eps [m], D [m], L [m]
    # -------------------------------------------------

    # Edge 1: Pump
    edge1 = Edge(1, 2, 0.0, 1.0, 0.0)
    edge1.add_pump(pump)
    # edge1.add_loss(1.0)

    # Edge 2
    edge2 = Edge(2, 4, eps, 0.30, 500)

    # Edge 3
    edge3 = Edge(4, 3, eps, 0.20, 300)

    # Edge 4
    edge4 = Edge(4, 6, eps, 0.20, 400)

    # Edge 5
    edge5 = Edge(4, 5, eps, 0.20, 500)

    # Edge 6
    edge6 = Edge(3, 5, eps, 0.15, 300)

    # Edge 7
    edge7 = Edge(6, 5, eps, 0.15, 200)

    # Edge 8
    edge8 = Edge(6, 7, eps, 0.20, 600)
    # edge8.add_loss(1.0)

    for edge in [
        edge1, edge2, edge3, edge4,
        edge5, edge6, edge7, edge8
    ]:
        net.add_edge(edge)

    # -------------------------------------------------
    # RESERVOIRS
    # -------------------------------------------------

    net.add_tank(1, 200.0, lambda H: np.pi * .5**2)
    net.add_tank(7, 210.0, lambda H: np.pi * 0.5**2)

    # -------------------------------------------------
    # DEMANDS [m³/s]
    # -------------------------------------------------

    net.add_demand(3, -10e-3)
    net.add_demand(4, -10e-3)
    net.add_demand(5, -15e-3)
    net.add_demand(6, -10e-3)

    net.add_peak_factor(lambda t: 1.0)

    # -------------------------------------------------
    # SOLVE
    # -------------------------------------------------
    # net.assemble()
    # q, h, v = net.solve_network()

    # -------------------------------------------------
    # RESULTS
    # -------------------------------------------------

    # print("\nFLOW RATES")
    # for i, qi in enumerate(q, start=1):
    #     print(f"Edge {i}: {qi:.6f} m³/s = {qi*1000:.3f} L/s")

    # print("\nHYDRAULIC HEADS")
    # for i, hi in enumerate(h, start=1):
    #     print(f"Node {i}: {hi:.4f} m")

    # print("\nRESERVOIR FLOWS")
    # for i, vi in enumerate(v, start=1):
    #     print(f"Reservoir {i}: {vi:.6f} m³/s")

    

    T, Q, H, V = net.solve_dynamic(18.0, (0.0, 24.0 * 60 * 60))
    # for i in range(len(Q)):
    #     print(f"\nHYDRAULIC HEADS, t = {T[i]}")
    #     for j, hi in enumerate(H[i], start=1):
    #         print(f"Node {j}: {hi:.4f} m")

    plot_network(net, Q[-1], H[-1], V[-1])