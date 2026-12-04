import sys
sys.path.append("./../../src")

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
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







def _segments_intersect(p1: np.ndarray, p2: np.ndarray, p3: np.ndarray, p4: np.ndarray, eps: float = 1e-9) -> bool:
    """Checks if closed line segments p1-p2 and p3-p4 intersect."""
    if (
        max(p1[0], p2[0]) < min(p3[0], p4[0]) - eps
        or max(p3[0], p4[0]) < min(p1[0], p2[0]) - eps
        or max(p1[1], p2[1]) < min(p3[1], p4[1]) - eps
        or max(p3[1], p4[1]) < min(p1[1], p2[1]) - eps
    ):
        return False

    def ccw(a, b, c):
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])

    d1, d2 = ccw(p3, p4, p1), ccw(p3, p4, p2)
    d3, d4 = ccw(p1, p2, p3), ccw(p1, p2, p4)

    if ((d1 > eps and d2 < -eps) or (d1 < -eps and d2 > eps)) and (
        (d3 > eps and d4 < -eps) or (d3 < -eps and d4 > eps)
    ):
        return True

    def on_seg(a, b, c):
        return (
            min(a[0], b[0]) - eps <= c[0] <= max(a[0], b[0]) + eps
            and min(a[1], b[1]) - eps <= c[1] <= max(a[1], b[1]) + eps
        )

    return (
        (abs(d1) <= eps and on_seg(p3, p4, p1))
        or (abs(d2) <= eps and on_seg(p3, p4, p2))
        or (abs(d3) <= eps and on_seg(p1, p2, p3))
        or (abs(d4) <= eps and on_seg(p1, p2, p4))
    )


def _point_to_seg_dist(p: np.ndarray, a: np.ndarray, b: np.ndarray) -> float:
    """Minimum Euclidean distance from point p to segment a-b."""
    ab = b - a
    denom = float(np.dot(ab, ab))
    if denom < 1e-12:
        return float(np.linalg.norm(p - a))
    t = float(np.clip(np.dot(p - a, ab) / denom, 0.0, 1.0))
    return float(np.linalg.norm(p - (a + t * ab)))


def _node_move_is_crossing_free(
    i: int,
    cand: np.ndarray,
    coords: np.ndarray,
    edges_idx: np.ndarray,
    min_edge_dist: float
) -> bool:
    """Vectorized check that moving node i to cand preserves 0 crossings and edge clearance."""
    eps = 1e-9
    u_all = edges_idx[:, 0]
    v_all = edges_idx[:, 1]
    inc_mask = (u_all == i) | (v_all == i)
    non_inc_mask = ~inc_mask

    if np.any(non_inc_mask):
        A = coords[u_all[non_inc_mask]]
        B = coords[v_all[non_inc_mask]]
        AB = B - A
        denom = np.einsum("ij,ij->i", AB, AB)
        t = np.where(
            denom > 1e-12,
            np.clip(np.einsum("ij,ij->i", cand - A, AB) / np.maximum(denom, 1e-12), 0.0, 1.0),
            0.0,
        )
        dists = np.linalg.norm(cand - (A + t[:, None] * AB), axis=1)
        if np.any(dists < min_edge_dist):
            return False

    inc_edges = edges_idx[inc_mask]
    non_inc_edges = edges_idx[non_inc_mask]
    for u1, v1 in inc_edges:
        p1 = cand if u1 == i else coords[u1]
        p2 = cand if v1 == i else coords[v1]
        other = v1 if u1 == i else u1
        mask = (non_inc_edges[:, 0] != other) & (non_inc_edges[:, 1] != other)
        if not np.any(mask):
            continue
        ne = non_inc_edges[mask]
        P3 = coords[ne[:, 0]]
        P4 = coords[ne[:, 1]]

        bb = (
            (max(p1[0], p2[0]) >= np.minimum(P3[:, 0], P4[:, 0]) - eps)
            & (np.maximum(P3[:, 0], P4[:, 0]) >= min(p1[0], p2[0]) - eps)
            & (max(p1[1], p2[1]) >= np.minimum(P3[:, 1], P4[:, 1]) - eps)
            & (np.maximum(P3[:, 1], P4[:, 1]) >= min(p1[1], p2[1]) - eps)
        )
        if np.any(bb):
            Q3, Q4 = P3[bb], P4[bb]
            d1 = (Q4[:, 0] - Q3[:, 0]) * (p1[1] - Q3[:, 1]) - (Q4[:, 1] - Q3[:, 1]) * (p1[0] - Q3[:, 0])
            d2 = (Q4[:, 0] - Q3[:, 0]) * (p2[1] - Q3[:, 1]) - (Q4[:, 1] - Q3[:, 1]) * (p2[0] - Q3[:, 0])
            d3 = (p2[0] - p1[0]) * (Q3[:, 1] - p1[1]) - (p2[1] - p1[1]) * (Q3[:, 0] - p1[0])
            d4 = (p2[0] - p1[0]) * (Q4[:, 1] - p1[1]) - (p2[1] - p1[1]) * (Q4[:, 0] - p1[0])
            proper = (((d1 > eps) & (d2 < -eps)) | ((d1 < -eps) & (d2 > eps))) & (
                ((d3 > eps) & (d4 < -eps)) | ((d3 < -eps) & (d4 > eps))
            )
            if np.any(proper):
                return False

        verts = np.unique(ne.ravel())
        V = coords[verts]
        seg = p2 - p1
        s_den = float(np.dot(seg, seg))
        if s_den > 1e-12:
            tv = np.clip(np.dot(V - p1, seg) / s_den, 0.0, 1.0)
            dv = np.linalg.norm(V - (p1 + tv[:, None] * seg), axis=1)
            if np.any(dv < min_edge_dist):
                return False
    return True


def _compute_non_overlapping_pos(G: nx.Graph) -> dict:
    """
    Computes a 2D node layout without node overlaps and, whenever the graph
    is planar, without any edge intersections.
    """
    n = G.number_of_nodes()
    if n == 0:
        return {}
    if n == 1:
        node = next(iter(G.nodes()))
        return {node: np.array([0.0, 0.0])}

    G_simple = nx.Graph(G)
    is_planar = False
    try:
        is_planar, _ = nx.check_planarity(G_simple)
    except Exception:
        is_planar = False

    min_dx = 1.8 / np.sqrt(n)
    min_dy = 2.0 / np.sqrt(n)
    min_edge_dist = 0.22 / np.sqrt(n)

    if is_planar:
        pos = nx.planar_layout(G_simple)
        nodes = list(pos.keys())
        node_to_idx = {u: idx for idx, u in enumerate(nodes)}
        coords = np.array([pos[u] for u in nodes], dtype=float)
        edges_idx = np.array([(node_to_idx[u], node_to_idx[v]) for u, v in G_simple.edges()], dtype=int)

        # Independent axis scaling to [-1, 1] preserves straight-line planarity
        for axis in range(2):
            c_min, c_max = coords[:, axis].min(), coords[:, axis].max()
            if c_max - c_min > 1e-9:
                coords[:, axis] = 2.0 * (coords[:, axis] - c_min) / (c_max - c_min) - 1.0

        # Crossing-preserving force-directed relaxation for even spacing
        L0 = 2.2 / np.sqrt(n)
        num_steps = 180 if n > 20 else 250
        for step in range(num_steps):
            lr = 0.28 * (1.0 - step / (num_steps + 25.0))
            for i in range(n):
                diff = coords[i] - coords
                dist = np.linalg.norm(diff, axis=1) + 1e-6
                dist[i] = np.inf
                f_rep = ((L0**2 / dist[:, None]**2) * (diff / dist[:, None]) * 1.0).sum(axis=0)
                d_ellip = np.hypot(diff[:, 0] / min_dx, diff[:, 1] / min_dy)
                d_ellip[i] = 1.0
                close_mask = d_ellip < 1.0
                if np.any(close_mask):
                    f_rep += (3.0 * (1.0 - d_ellip[close_mask, None]) * (diff[close_mask] / dist[close_mask, None])).sum(axis=0)

                inc = (edges_idx[:, 0] == i) | (edges_idx[:, 1] == i)
                if np.any(inc):
                    others = np.where(edges_idx[inc, 0] == i, edges_idx[inc, 1], edges_idx[inc, 0])
                    ediff = coords[others] - coords[i]
                    edist = np.linalg.norm(ediff, axis=1) + 1e-6
                    f_att = (((edist - L0) / L0)[:, None] * (ediff / edist[:, None]) * 0.45).sum(axis=0)
                else:
                    f_att = np.zeros(2)

                f_box = -0.02 * coords[i] - 0.5 * np.maximum(0.0, np.abs(coords[i]) - 1.0) * np.sign(coords[i])
                force = f_rep + f_att + f_box
                norm_f = np.linalg.norm(force)
                if norm_f > 1e-9:
                    delta = (force / norm_f) * min(lr, norm_f * lr)
                    for alpha in (1.0, 0.5, 0.25, 0.1):
                        cand = coords[i] + alpha * delta
                        if _node_move_is_crossing_free(i, cand, coords, edges_idx, min_edge_dist):
                            coords[i] = cand
                            break

        for axis in range(2):
            c_min, c_max = coords[:, axis].min(), coords[:, axis].max()
            if c_max - c_min > 1e-9:
                coords[:, axis] = 2.0 * (coords[:, axis] - c_min) / (c_max - c_min) - 1.0

        return {u: coords[idx] for idx, u in enumerate(nodes)}

    # Fallback for non-planar graphs: spring layout + minimum-separation repulsion
    k_opt = 2.2 / np.sqrt(n)
    pos = nx.spring_layout(G_simple, k=k_opt, iterations=300, seed=42)
    nodes = list(pos.keys())
    coords = np.array([pos[u] for u in nodes], dtype=float)

    coords -= coords.mean(axis=0)
    max_abs = np.max(np.abs(coords))
    if max_abs > 1e-9:
        coords /= max_abs

    for _ in range(150):
        moved = False
        for i in range(n):
            for j in range(i + 1, n):
                diff = coords[i] - coords[j]
                d_ellip = np.hypot(diff[0] / min_dx, diff[1] / min_dy)
                if d_ellip < 1.0:
                    moved = True
                    if d_ellip < 1e-6:
                        angle = 2.0 * np.pi * ((i * 7 + j * 13) % 32) / 32.0
                        push = np.array([np.cos(angle) * min_dx, np.sin(angle) * min_dy]) * 0.5
                    else:
                        scale = (1.0 - d_ellip) / d_ellip * 0.5
                        push = diff * scale
                    coords[i] += push
                    coords[j] -= push
        if not moved:
            break

    coords -= coords.mean(axis=0)
    max_abs = np.max(np.abs(coords))
    if max_abs > 1e-9:
        coords /= max_abs

    return {u: coords[idx] for idx, u in enumerate(nodes)}


def plot_network(
    net: Network,
    q,
    h,
    v,
    pos: dict | None = None,
    ax: plt.Axes | None = None,
    show: bool = True,
    title: str = "Hydraulic Network State",
    color_by_values: bool = False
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
        If None, a non-overlapping spring/planar layout is computed.
    ax : matplotlib.axes.Axes, optional
        Axes object on which to draw. If None, a new figure is created.
    show : bool, default=True
        Whether to call plt.show() after rendering.
    title : str, default="Hydraulic Network State"
        Plot title.
    color_by_values : bool, default=False
        If True, colors edges according to volumetric flow rate magnitude |Q|
        and nodes according to hydraulic head h, displaying colorbars and a legend.

    Returns
    -------
    fig : matplotlib.figure.Figure
    ax : matplotlib.axes.Axes
    """
    q_arr = np.asarray(q)
    h_arr = np.asarray(h)
    v_arr = np.asarray(v)

    n = net.num_nodes
    if ax is None:
        if n > 15:
            fig_w = min(24.0, 11.0 + 0.18 * n)
            fig_h = min(16.0, 7.0 + 0.13 * n)
            fig, ax = plt.subplots(figsize=(fig_w, fig_h))
        else:
            fig, ax = plt.subplots(figsize=(13, 8))
    else:
        fig = ax.figure

    node_size = 1200 if n <= 12 else max(380, int(1200 * np.sqrt(12.0 / n)))
    node_font_size = 12 if n <= 12 else max(7.5, 12.0 * (12.0 / n) ** 0.25)
    ann_font_size = 8.5 if n <= 12 else max(5.5, 8.5 * (12.0 / n) ** 0.22)
    edge_font_size = 8.0 if n <= 12 else max(5.5, 8.0 * (12.0 / n) ** 0.22)
    ann_y_offset = -32 if n <= 12 else -max(18, int(32 * (12.0 / n) ** 0.3))
    arrow_size = 18 if n <= 12 else max(11, int(18 * (12.0 / n) ** 0.25))

    G = nx.MultiDiGraph()
    for i in range(1, net.num_nodes + 1):
        G.add_node(i)

    edgelist = []
    edge_labels = {}
    edge_colors = []
    edge_widths = []

    if color_by_values:
        q_abs_lps = np.abs(q_arr) * 1000.0
        q_min = float(np.min(q_abs_lps)) if len(q_abs_lps) else 0.0
        q_max = float(np.max(q_abs_lps)) if len(q_abs_lps) else 1.0
        if np.isclose(q_min, q_max):
            q_max = q_min + 1.0
        edge_norm = Normalize(vmin=q_min, vmax=q_max)
        edge_cmap = plt.cm.plasma

    for idx, edge in enumerate(net.edges):
        u = edge.origin + 1
        w = edge.destiny + 1
        key = G.add_edge(u, w, index=idx + 1)
        edge_tuple = (u, w, key)
        edgelist.append(edge_tuple)

        qi = q_arr[idx]
        flow_str = f"{qi*1000:+.2f} L/s"

        if edge.has_pump:
            edge_labels[edge_tuple] = f"E{idx+1} [Pump]\n{flow_str}"
            edge_widths.append(2.8)
            edge_colors.append(
                edge_cmap(edge_norm(abs(qi) * 1000.0)) if color_by_values else "#d6336c"
            )
        else:
            edge_labels[edge_tuple] = f"E{idx+1}\n{flow_str}"
            edge_widths.append(2.0 if color_by_values else 1.8)
            edge_colors.append(
                edge_cmap(edge_norm(abs(qi) * 1000.0)) if color_by_values else "#1c7ed6"
            )

    # Assign arc curvature per edge so parallel or opposite edges do not overlap
    pair_counts = {}
    for u, w, _ in edgelist:
        pair = (min(u, w), max(u, w))
        pair_counts[pair] = pair_counts.get(pair, 0) + 1

    pair_seen = {}
    connection_styles = []
    for u, w, _ in edgelist:
        pair = (min(u, w), max(u, w))
        total = pair_counts[pair]
        if total == 1:
            connection_styles.append("arc3,rad=0.0")
        else:
            k_seen = pair_seen.get(pair, 0)
            pair_seen[pair] = k_seen + 1
            # Spread parallel/opposite edges symmetrically
            offset = (k_seen - (total - 1) / 2.0) * 0.18
            rad = offset if u <= w else -offset
            if abs(rad) < 1e-6:
                rad = 0.0
            connection_styles.append(f"arc3,rad={rad:.3f}")

    # Node positions
    if pos is None:
        pos = _compute_non_overlapping_pos(G)

    # Classify nodes and create labels
    tanks_set = set(net.Ir)
    tank_v_map = {tank_node: v_arr[r_idx] for r_idx, tank_node in enumerate(net.Ir)}

    if color_by_values:
        h_min = float(np.min(h_arr)) if len(h_arr) else 0.0
        h_max = float(np.max(h_arr)) if len(h_arr) else 1.0
        if np.isclose(h_min, h_max):
            h_max = h_min + 1.0
        node_norm = Normalize(vmin=h_min, vmax=h_max)
        node_cmap = plt.cm.coolwarm

    node_colors = []
    node_annotations = {}

    for i in range(net.num_nodes):
        node_id = i + 1
        hi = h_arr[i]
        info_lines = [f"Node {node_id}", f"h = {hi:.2f} m"]

        if i in tanks_set:
            v_val = tank_v_map[i]
            info_lines.append(f"Res: {v_val*1000:+.2f} L/s")
            default_color = "#4dabf7"
        elif i in net.demands and abs(net.demands[i]) > 1e-9:
            dem_val = abs(net.demands[i])
            info_lines.append(f"Dem: {dem_val*1000:.2f} L/s")
            default_color = "#ff922b"
        else:
            default_color = "#69db7c"

        node_colors.append(node_cmap(node_norm(hi)) if color_by_values else default_color)
        node_annotations[node_id] = "\n".join(info_lines)

    # Draw nodes
    nx.draw_networkx_nodes(
        G, pos, ax=ax,
        node_color=node_colors,
        node_size=node_size,
        edgecolors="#343a40",
        linewidths=2.0 if n <= 15 else 1.4
    )

    # Draw node numbers inside node markers (auto-contrast when colored by head)
    if color_by_values:
        for i in range(net.num_nodes):
            node_id = i + 1
            r, g_c, b_c, _ = node_colors[i]
            lum = 0.299 * r + 0.587 * g_c + 0.114 * b_c
            txt_color = "white" if lum < 0.45 else "#212529"
            nx.draw_networkx_labels(
                G, pos, ax=ax,
                labels={node_id: str(node_id)},
                font_size=node_font_size,
                font_weight="bold",
                font_color=txt_color
            )
    else:
        nx.draw_networkx_labels(
            G, pos, ax=ax,
            labels={i: str(i) for i in G.nodes()},
            font_size=node_font_size,
            font_weight="bold",
            font_color="#212529"
        )

    # Annotate node state variables (head, demand, reservoir exchange)
    for node_id, (x, y) in pos.items():
        text = node_annotations[node_id]
        ax.annotate(
            text,
            xy=(x, y),
            xytext=(0, ann_y_offset),
            textcoords="offset points",
            ha="center",
            va="top",
            fontsize=ann_font_size,
            bbox=dict(
                boxstyle="round,pad=0.25",
                facecolor="#f8f9fa",
                edgecolor="#adb5bd",
                alpha=0.9
            )
        )

    # Draw directed edges using explicit edgelist to preserve edge_colors/widths alignment
    nx.draw_networkx_edges(
        G, pos, ax=ax,
        edgelist=edgelist,
        edge_color=edge_colors,
        width=edge_widths,
        arrows=True,
        arrowsize=arrow_size,
        arrowstyle="-|>",
        node_size=node_size,
        connectionstyle=connection_styles
    )

    # Draw edge labels (edge ID + flow rate)
    nx.draw_networkx_edge_labels(
        G, pos, ax=ax,
        edge_labels=edge_labels,
        font_size=edge_font_size,
        connectionstyle=connection_styles,
        bbox=dict(
            boxstyle="round,pad=0.2",
            facecolor="white",
            edgecolor="#ced4da",
            alpha=0.88
        )
    )

    # Custom legend & colorbars
    if color_by_values:
        sm_nodes = ScalarMappable(norm=node_norm, cmap=node_cmap)
        sm_nodes.set_array([])
        sm_edges = ScalarMappable(norm=edge_norm, cmap=edge_cmap)
        sm_edges.set_array([])

        cbar_nodes = fig.colorbar(sm_nodes, ax=ax, fraction=0.025, pad=0.02)
        cbar_nodes.set_label("Hydraulic Head h [m]", fontsize=10, fontweight="bold")

        cbar_edges = fig.colorbar(sm_edges, ax=ax, fraction=0.025, pad=0.06)
        cbar_edges.set_label("Flow Rate |Q| [L/s]", fontsize=10, fontweight="bold")

        h_mid = 0.5 * (h_min + h_max)
        q_mid = 0.5 * (q_min + q_max)
        legend_elements = [
            Line2D([0], [0], marker="o", color="w", label=f"Min Head: {h_min:.2f} m",
                   markerfacecolor=node_cmap(0.0), markeredgecolor="#343a40", markersize=11),
            Line2D([0], [0], marker="o", color="w", label=f"Mid Head: {h_mid:.2f} m",
                   markerfacecolor=node_cmap(0.5), markeredgecolor="#343a40", markersize=11),
            Line2D([0], [0], marker="o", color="w", label=f"Max Head: {h_max:.2f} m",
                   markerfacecolor=node_cmap(1.0), markeredgecolor="#343a40", markersize=11),
            Line2D([0], [0], color=edge_cmap(0.0), lw=2.2, label=f"Min |Q|: {q_min:.2f} L/s"),
            Line2D([0], [0], color=edge_cmap(0.5), lw=2.2, label=f"Mid |Q|: {q_mid:.2f} L/s"),
            Line2D([0], [0], color=edge_cmap(1.0), lw=2.2, label=f"Max |Q|: {q_max:.2f} L/s"),
        ]
        ax.legend(handles=legend_elements, loc="upper left", framealpha=0.92, fontsize=8.5, title="State Scales")
    else:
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

    ax.set_title(title, fontsize=14, fontweight="bold", pad=10)
    ax.margins(0.12 if n <= 15 else 0.06)
    ax.axis("off")
    plt.tight_layout(pad=0.6)

    if show:
        plt.show()

    return fig, ax


def animate_network(
    net: Network,
    T,
    Q,
    H,
    V,
    pos: dict | None = None,
    ax: plt.Axes | None = None,
    interval: int = 200,
    repeat: bool = True,
    show: bool = True,
    save_path: str | None = None,
    title: str = "Hydraulic Network Evolution"
):
    """
    Animates the time evolution of a hydraulic network from solve_dynamic() outputs (T, Q, H, V).
    Edges are colored by flow rate magnitude |Q| and nodes by hydraulic head h,
    with colorbars and a legend. Edge labels are omitted and node labels show only the node ID.

    Parameters
    ----------
    net : Network
        Network object containing nodes and edges.
    T : array-like
        Time instants [s].
    Q : array-like
        Sequence of edge flow rate arrays [m³/s] for each time step.
    H : array-like
        Sequence of nodal hydraulic head arrays [m] for each time step.
    V : array-like
        Sequence of reservoir flow arrays [m³/s] for each time step.
    pos : dict, optional
        Dictionary mapping 1-based node IDs to (x, y) coordinates.
        If None, a non-overlapping layout is computed once and reused for all frames.
    ax : matplotlib.axes.Axes, optional
        Axes object on which to draw. If None, a new figure is created.
    interval : int, default=200
        Delay between frames in milliseconds.
    repeat : bool, default=True
        Whether the animation repeats when the sequence of frames is completed.
    show : bool, default=True
        Whether to call plt.show() after creating the animation.
    save_path : str, optional
        If provided, saves the animation to this path (e.g., 'anim.gif' or 'anim.mp4').
    title : str, default="Hydraulic Network Evolution"
        Base title for the animation.

    Returns
    -------
    fig : matplotlib.figure.Figure
    ax : matplotlib.axes.Axes
    anim : matplotlib.animation.FuncAnimation
    """
    T_arr = np.asarray(T, dtype=float)
    Q_arr = np.asarray(Q, dtype=float)
    H_arr = np.asarray(H, dtype=float)
    _ = np.asarray(V, dtype=float)

    num_frames = len(T_arr)
    if num_frames == 0:
        raise ValueError("T, Q, H, V must contain at least one time step.")

    n = net.num_nodes
    if ax is None:
        if n > 15:
            fig_w = min(24.0, 11.0 + 0.18 * n)
            fig_h = min(16.0, 7.0 + 0.13 * n)
            fig, ax = plt.subplots(figsize=(fig_w, fig_h))
        else:
            fig, ax = plt.subplots(figsize=(13, 8))
    else:
        fig = ax.figure

    node_size = 1200 if n <= 12 else max(380, int(1200 * np.sqrt(12.0 / n)))
    node_font_size = 12 if n <= 12 else max(7.5, 12.0 * (12.0 / n) ** 0.25)
    arrow_size = 18 if n <= 12 else max(11, int(18 * (12.0 / n) ** 0.25))

    G = nx.MultiDiGraph()
    for i in range(1, n + 1):
        G.add_node(i)

    edgelist = []
    edge_widths = []
    for idx, edge in enumerate(net.edges):
        u = edge.origin + 1
        w = edge.destiny + 1
        key = G.add_edge(u, w, index=idx + 1)
        edgelist.append((u, w, key))
        edge_widths.append(2.8 if edge.has_pump else 2.0)

    pair_counts = {}
    for u, w, _ in edgelist:
        pair = (min(u, w), max(u, w))
        pair_counts[pair] = pair_counts.get(pair, 0) + 1

    pair_seen = {}
    connection_styles = []
    for u, w, _ in edgelist:
        pair = (min(u, w), max(u, w))
        total = pair_counts[pair]
        if total == 1:
            connection_styles.append("arc3,rad=0.0")
        else:
            k_seen = pair_seen.get(pair, 0)
            pair_seen[pair] = k_seen + 1
            offset = (k_seen - (total - 1) / 2.0) * 0.18
            rad = offset if u <= w else -offset
            if abs(rad) < 1e-6:
                rad = 0.0
            connection_styles.append(f"arc3,rad={rad:.3f}")

    if pos is None:
        pos = _compute_non_overlapping_pos(G)

    # Global scales across all time steps so colors are comparable over time
    Q_abs_lps = np.abs(Q_arr) * 1000.0
    q_min = float(np.min(Q_abs_lps))
    q_max = float(np.max(Q_abs_lps))
    if np.isclose(q_min, q_max):
        q_max = q_min + 1.0
    edge_norm = Normalize(vmin=q_min, vmax=q_max)
    edge_cmap = plt.cm.plasma

    h_min = float(np.min(H_arr))
    h_max = float(np.max(H_arr))
    if np.isclose(h_min, h_max):
        h_max = h_min + 1.0
    node_norm = Normalize(vmin=h_min, vmax=h_max)
    node_cmap = plt.cm.coolwarm

    def _frame_colors(frame: int):
        n_colors = [node_cmap(node_norm(H_arr[frame, i])) for i in range(n)]
        e_colors = [edge_cmap(edge_norm(Q_abs_lps[frame, idx])) for idx in range(len(net.edges))]
        return n_colors, e_colors

    init_node_colors, init_edge_colors = _frame_colors(0)

    nodes_artist = nx.draw_networkx_nodes(
        G, pos, ax=ax,
        node_color=init_node_colors,
        node_size=node_size,
        edgecolors="#343a40",
        linewidths=2.0 if n <= 15 else 1.4
    )

    label_texts = nx.draw_networkx_labels(
        G, pos, ax=ax,
        labels={i: str(i) for i in G.nodes()},
        font_size=node_font_size,
        font_weight="bold",
        font_color="#212529"
    )
    for i in range(n):
        r, g_c, b_c, _ = init_node_colors[i]
        lum = 0.299 * r + 0.587 * g_c + 0.114 * b_c
        label_texts[i + 1].set_color("white" if lum < 0.45 else "#212529")

    edge_patches = nx.draw_networkx_edges(
        G, pos, ax=ax,
        edgelist=edgelist,
        edge_color=init_edge_colors,
        width=edge_widths,
        arrows=True,
        arrowsize=arrow_size,
        arrowstyle="-|>",
        node_size=node_size,
        connectionstyle=connection_styles
    )

    sm_nodes = ScalarMappable(norm=node_norm, cmap=node_cmap)
    sm_nodes.set_array([])
    sm_edges = ScalarMappable(norm=edge_norm, cmap=edge_cmap)
    sm_edges.set_array([])

    cbar_nodes = fig.colorbar(sm_nodes, ax=ax, fraction=0.025, pad=0.02)
    cbar_nodes.set_label("Hydraulic Head h [m]", fontsize=10, fontweight="bold")

    cbar_edges = fig.colorbar(sm_edges, ax=ax, fraction=0.025, pad=0.06)
    cbar_edges.set_label("Flow Rate |Q| [L/s]", fontsize=10, fontweight="bold")

    h_mid = 0.5 * (h_min + h_max)
    q_mid = 0.5 * (q_min + q_max)
    legend_elements = [
        Line2D([0], [0], marker="o", color="w", label=f"Min Head: {h_min:.2f} m",
               markerfacecolor=node_cmap(0.0), markeredgecolor="#343a40", markersize=11),
        Line2D([0], [0], marker="o", color="w", label=f"Mid Head: {h_mid:.2f} m",
               markerfacecolor=node_cmap(0.5), markeredgecolor="#343a40", markersize=11),
        Line2D([0], [0], marker="o", color="w", label=f"Max Head: {h_max:.2f} m",
               markerfacecolor=node_cmap(1.0), markeredgecolor="#343a40", markersize=11),
        Line2D([0], [0], color=edge_cmap(0.0), lw=2.2, label=f"Min |Q|: {q_min:.2f} L/s"),
        Line2D([0], [0], color=edge_cmap(0.5), lw=2.2, label=f"Mid |Q|: {q_mid:.2f} L/s"),
        Line2D([0], [0], color=edge_cmap(1.0), lw=2.2, label=f"Max |Q|: {q_max:.2f} L/s"),
    ]
    ax.legend(handles=legend_elements, loc="upper left", framealpha=0.92, fontsize=8.5, title="State Scales")

    use_hours = T_arr[-1] >= 3600.0
    def _format_time(t_sec: float) -> str:
        return f"t = {t_sec / 3600.0:.2f} h" if use_hours else f"t = {t_sec:.0f} s"

    title_obj = ax.set_title(f"{title} ({_format_time(T_arr[0])})", fontsize=14, fontweight="bold", pad=10)
    ax.margins(0.12 if n <= 15 else 0.06)
    ax.axis("off")
    plt.tight_layout(pad=0.6)

    def _update(frame: int):
        n_colors, e_colors = _frame_colors(frame)
        nodes_artist.set_facecolor(n_colors)
        for i in range(n):
            r, g_c, b_c, _ = n_colors[i]
            lum = 0.299 * r + 0.587 * g_c + 0.114 * b_c
            label_texts[i + 1].set_color("white" if lum < 0.45 else "#212529")
        for idx, patch in enumerate(edge_patches):
            patch.set_color(e_colors[idx])
        title_obj.set_text(f"{title} ({_format_time(T_arr[frame])})")
        return [nodes_artist, title_obj, *label_texts.values(), *edge_patches]

    anim = FuncAnimation(fig, _update, frames=num_frames, interval=interval, repeat=repeat, blit=False)

    if save_path is not None:
        anim.save(save_path)

    if show:
        plt.show()

    return fig, ax, anim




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