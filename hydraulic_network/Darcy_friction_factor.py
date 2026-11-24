import numpy as np
from scipy.optimize import fixed_point
import matplotlib.pyplot as plt

def Swamee_Jain(Re: float, epsD: float):
    return 0.25 / (np.log10(epsD /  3.7 + 5.74 / Re**0.9))**2

def Haaland(Re: float, epsD: float):
    tmp = -1.8 * np.log10(6.9/Re + (epsD/3.7)**1.11)
    return 1.0 / tmp**2

def Colebrook_White(Re: float, epsD: float):
    g = lambda x: -2.0 * np.log10(epsD/3.7 + (2.51 * x) / Re)
    iterations = 0
    def g_wrap(x):
        nonlocal iterations
        iterations += 1
        return g(x)
    tmp = fixed_point(g_wrap, 1.0 / np.sqrt(Swamee_Jain(Re, epsD)), xtol= 1e-10, maxiter=500, method="iteration")
    return 1.0 / tmp**2, iterations


if __name__ == "__main__":
    lstRe = np.linspace(1.0e4, 1.0e7, 200)
    lstepsD = [1.0e-5, 1.0e-4, 1.0e-3, 1.0e-2]

    fig, ax = plt.subplots(2,2)

    for i, epsD in enumerate(lstepsD):

        error_SJ = []
        error_H = []
        for j, Re in enumerate(lstRe):
            SJ = Swamee_Jain(Re, epsD)
            H = Haaland(Re, epsD)
            CB = Colebrook_White(Re, epsD)
            if j==100 or j==199:
                print(CB[1])
            error_H.append(np.abs(H-CB[0]))
            error_SJ.append(np.abs(SJ-CB[0]))

        
        ax[i//2, i%2].loglog(lstRe, error_H, label="Haaland error")
        ax[i//2, i%2].loglog(lstRe, error_SJ, label="Swamee-Jain error")
        ax[i//2, i%2].legend()
        ax[i//2, i%2].set_title(rf"Errors with $\varepsilon / D = {epsD}$")
        ax[i//2, i%2].set_ylabel("Error")
        ax[i//2, i%2].set_xlabel("Re")
    plt.show()