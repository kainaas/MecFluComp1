import sys
sys.path.append("./../../src")

import numpy as np
import matplotlib.pyplot as plt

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
        self.demands = {} #index of each node (keys) to the demand (value)

    def add_edge(self, edge: Edge):
        self.edges.append(edge)
        self.num_edges = self.num_edges + 1

    def add_tank(self, index:int, head:float):
        self.Ir.append(index-1)
        self.HR.append(head)

    def add_demand(self, index: int, demand:float):
        self.demands[index-1] = demand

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
        

    def solve_network(self):
        self.assemble()
        m = self.num_edges
        n = self.num_nodes
        x0 = np.concatenate([0.01 * np.ones(m), np.full(n, np.array(self.HR).mean()), np.zeros(len(self.Ir))])
        sol = root(self.residue, x0, method='hybr', tol=1.0e-12)
        q, h, v = sol.x[:m], sol.x[m:m+n], sol.x[m+n:]
        print(sol.success, np.abs(self.residue(sol.x)).max())
        return q, h, v
    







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

    net.add_tank(1, 200.0)
    net.add_tank(7, 210.0)

    # -------------------------------------------------
    # DEMANDS [m³/s]
    # -------------------------------------------------

    net.add_demand(3, -10e-3)
    net.add_demand(4, -10e-3)
    net.add_demand(5, -15e-3)
    net.add_demand(6, -10e-3)

    # -------------------------------------------------
    # SOLVE
    # -------------------------------------------------

    q, h, v = net.solve_network()

    # -------------------------------------------------
    # RESULTS
    # -------------------------------------------------

    print("\nFLOW RATES")
    for i, qi in enumerate(q, start=1):
        print(f"Edge {i}: {qi:.6f} m³/s = {qi*1000:.3f} L/s")

    print("\nHYDRAULIC HEADS")
    for i, hi in enumerate(h, start=1):
        print(f"Node {i}: {hi:.4f} m")

    print("\nRESERVOIR FLOWS")
    for i, vi in enumerate(v, start=1):
        print(f"Reservoir {i}: {vi:.6f} m³/s")
