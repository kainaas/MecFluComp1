import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize._numdiff import approx_derivative
import scipy.optimize as optm
from tabulate import tabulate

# Garantir importação dos módulos em src
src_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "src"))
if src_path not in sys.path:
    sys.path.append(src_path)

from droplet import *
from droplet_optimization import *

# Diretório para salvar imagens e relatórios
imgs_dir = os.path.join(os.path.dirname(__file__), "imgs")
os.makedirs(imgs_dir, exist_ok=True)

# ==============================================================================
# Parâmetros Físicos Adotados (instrucoes_trabalho_2_sme0251.pdf)
# ==============================================================================
g = 9.81             # m/s²
rho = 998.0          # kg/m³
gamma = 0.072        # N/m
a = 0.001            # m (raio da agulha = 1 mm)
Bond = rho * g * (a**2) / gamma  # ~ 0.1359775

# Volume máximo determinado na Parte I
V_star = 35.07136
V1 = V_star / 3.0       # ~ 11.6905
V2 = 2.0 * V_star / 3.0 # ~ 23.3809

report_lines = []
report_lines.append("=" * 80)
report_lines.append("TRABALHO 2 - PARTE III: GOTA PENDENTE POR MINIMIZAÇÃO DE ENERGIA")
report_lines.append(f"Parâmetros adotados: a = {a*1000:.1f} mm, g = {g} m/s², rho = {rho} kg/m³, gamma = {gamma} N/m")
report_lines.append(f"Número de Bond: B = {Bond:.6e}")
report_lines.append(f"Volume Máximo da Parte I: V* = {V_star:.5f} (V*/3 = {V1:.5f}, 2V*/3 = {V2:.5f})")
report_lines.append("=" * 80)

# ==============================================================================
# PARTE 1: Comparação EDOs vs Minimização para V*/3 e 2V*/3 (n = 8, 16, 32, 64)
# ==============================================================================
print("\n" + "="*80)
print("1. COMPARAÇÃO EDOs vs MINIMIZAÇÃO (V*/3 e 2V*/3 com n = 8, 16, 32, 64)")
print("="*80)

Nlst = [8, 16, 32, 64]
V_targets = [(V1, r"V^*/3", "V1"), (V2, r"2V^*/3", "V2")]

edo_solutions = {}
optm_solutions = {}

for V_target, lbl, key in V_targets:
    print(f"\n>>> Calculando EDO para {lbl} (V = {V_target:.4f}) ...")
    # Shooting para encontrar A tal que V = V_target
    if V_target <= 15.0:
        A_guess_min, A_guess_max = 1.4, 1.7
    else:
        A_guess_min, A_guess_max = 1.2, 1.4
        
    A_edo = shooting(V_target, A_guess_min, A_guess_max, Bond, a)
    drops = find_droplets(A_edo, Bond, a, 5.0 * np.pi, 0.001)
    if len(drops) >= 2:
        drops = drops[:2]
    d_edo = min(drops, key=lambda d: abs(d.V - V_target))
    
    # Altura e multiplicador teórico da EDO
    height_edo = d_edo.get_height()
    lambda_edo = (A_edo - Bond * height_edo) / np.pi
    
    edo_solutions[key] = {
        "A": A_edo,
        "droplet": d_edo,
        "height": height_edo,
        "lambda": lambda_edo,
        "V": d_edo.V
    }
    
    print(f"EDO {lbl}: A = {A_edo:.5f}, d = {height_edo:.5f}, lambda = {lambda_edo:.5f}")
    
    optm_solutions[key] = {"d": [], "lambda": [], "diff_d": [], "diff_lambda": [], "drops": []}
    
    print(f">>> Otimização de energia para {lbl} (convergência de malha n in {Nlst}) ...")
    for N in Nlst:
        # points_num = N + 1 segmentos
        drop_opt, lamb_opt = find_droplet_optimization(V_target, a, Bond, N + 1, verbose=False)
        h_opt = drop_opt.get_height()
        diff_d = abs(h_opt - height_edo)
        diff_l = abs(lamb_opt - lambda_edo)
        
        optm_solutions[key]["d"].append(h_opt)
        optm_solutions[key]["lambda"].append(lamb_opt)
        optm_solutions[key]["diff_d"].append(diff_d)
        optm_solutions[key]["diff_lambda"].append(diff_l)
        optm_solutions[key]["drops"].append(drop_opt)
        print(f"  n = {N:2d}: d_min = {h_opt:.5f} (erro = {diff_d:.5e}), lambda_min = {lamb_opt:.5f} (erro = {diff_l:.5e})")

# Tabelas de convergência
for V_target, lbl, key in V_targets:
    t_header = [f"n ({lbl})", "d (EDO)", "d (Min)", "|d - d_EDO|", "lambda (EDO)", "lambda (Min)", "|lambda - lambda_EDO|"]
    t_rows = []
    sol = optm_solutions[key]
    for i, N in enumerate(Nlst):
        t_rows.append([
            N,
            f"{edo_solutions[key]['height']:.5f}",
            f"{sol['d'][i]:.5f}",
            f"{sol['diff_d'][i]:.5e}",
            f"{edo_solutions[key]['lambda']:.5f}",
            f"{sol['lambda'][i]:.5f}",
            f"{sol['diff_lambda'][i]:.5e}"
        ])
    table_str = tabulate(t_rows, headers=t_header, tablefmt="grid")
    print("\n" + table_str)
    report_lines.append(f"\n--- Tabela de Convergência: {lbl} (V = {V_target:.4f}) ---")
    report_lines.append(table_str)

# Plot Comparativo dos Perfis (EDO vs Minimização n=64)
fig_comp, (ax_c1, ax_c2) = plt.subplots(1, 2, figsize=(11, 6))

for ax, (V_target, lbl, key) in zip([ax_c1, ax_c2], V_targets):
    ax.set_aspect("equal")
    d_edo = edo_solutions[key]["droplet"]
    d_opt64 = optm_solutions[key]["drops"][-1]
    
    # Plot EDO
    d_edo.plot(ax, label="EDO (RK4)")
    
    # Plot Minimização (n=64)
    x_opt, z_opt = d_opt64.get_plot_vecs()
    ax.plot(x_opt, z_opt, "--", color="red", linewidth=2.0, label=f"Minimização ($n=64$)")
    
    # Agulha em z = 0
    ax.plot([-1.0, -1.0], [0.0, 1.0], color="black", linewidth=2.5)
    ax.plot([1.0, 1.0], [0.0, 1.0], color="black", linewidth=2.5, label="Agulha")
    ax.axhline(0, color="gray", linestyle=":", linewidth=1.0)
    
    ax.set_title(f"Gota {lbl} ($V = {V_target:.2f}$)\n$|\\Delta d| = {optm_solutions[key]['diff_d'][-1]:.2e}$, $|\\Delta \\hat{{\\lambda}}| = {optm_solutions[key]['diff_lambda'][-1]:.2e}$")
    ax.set_xlabel(r"$r / a$")
    ax.set_ylabel(r"$z / a$")
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.legend(loc="lower left", fontsize=8)

fig_comp.tight_layout()
comp_img_path = os.path.join(imgs_dir, "optm_comparison_V1_V2.png")
fig_comp.savefig(comp_img_path, dpi=300)
print(f"\nSalvo gráfico comparativo: {comp_img_path}")
plt.close(fig_comp)

# ==============================================================================
# PARTE 2: Aumento Gradual de Volume e Limite de Convergência vs V*
# ==============================================================================
print("\n" + "="*80)
print("2. AUMENTO GRADUAL DO VOLUME: LIMITE DE ESTABILIDADE vs V*")
print("="*80)

# Varredura de volume em passos finos partindo de ramo estável
V_sweep = np.linspace(15.0, 35.0, 41)
V_sweep = np.append(V_sweep, np.linspace(35.0, 36.0, 21)[1:])
V_conv = []
lambda_conv = []
d_conv = []
V_last_stable = None
V_failed = None

N_cont = 32

for V_val in V_sweep:
    try:
        drop_cur, lamb_cur = find_droplet_optimization(V_val, a, Bond, N_cont + 1, verbose=False)
        h_cur = drop_cur.get_height()
        
        # Testar se a solução pertence ao ramo físico estável (altura suave e d < 7)
        if h_cur < 5.5 and lamb_cur > 0.10:
            V_conv.append(V_val)
            lambda_conv.append(lamb_cur)
            d_conv.append(h_cur)
            V_last_stable = V_val
        else:
            if V_failed is None:
                V_failed = V_val
            print(f"  V = {V_val:.2f}: Otimização bifurcou/perdeu estabilidade física (d = {h_cur:.2f}, lambda = {lamb_cur:.4f})")
    except Exception as e:
        if V_failed is None:
            V_failed = V_val
        print(f"  V = {V_val:.2f}: Falha na otimização ({e})")

print(f"\n• Volume Máximo Teórico das EDOs:      V* = {V_star:.4f}")
print(f"• Último Volume Estável na Minimização: V_conv = {V_last_stable:.4f}")
if V_failed:
    print(f"• Volume em que a Otimização Bifurcou:  V_inst = {V_failed:.4f}")

part2_text = f"""
------------------------------------------------------------------------------
LIMITE DE CONVERGÊNCIA DA OTIMIZAÇÃO (ESTABILIDADE):
• Volume Máximo Teórico das EDOs (Parte I): V* = {V_star:.5f}
• Último volume estável convergido (Minimização): V_conv = {V_last_stable:.5f}
• Diferença percentual: {abs(V_last_stable - V_star)/V_star * 100:.2f}%
------------------------------------------------------------------------------"""
print(part2_text)
report_lines.append(part2_text)

# Plot Lambda x V e d x V da Continuação
fig_cont, (ax_l, ax_d) = plt.subplots(1, 2, figsize=(11, 4.5))

# Subplot 1: Lambda vs V
ax_l.plot(V_conv, lambda_conv, "o-", color="purple", markersize=4, label=r"Minimização ($\hat{\lambda}$)")
ax_l.axvline(V_star, color="red", linestyle="--", label=f"$V^* = {V_star:.2f}$ (EDO)")
ax_l.set_title(r"Multiplicador $\hat{\lambda}$ vs Volume $V$")
ax_l.set_xlabel("Volume Adimensional ($V$)")
ax_l.set_ylabel(r"Multiplicador de Lagrange $\hat{\lambda}$")
ax_l.grid(True, linestyle="--", alpha=0.5)
ax_l.legend()

# Subplot 2: d vs V
ax_d.plot(V_conv, d_conv, "s-", color="teal", markersize=4, label=r"Minimização ($d$)")
ax_d.axvline(V_star, color="red", linestyle="--", label=f"$V^* = {V_star:.2f}$ (EDO)")
ax_d.set_title(r"Altura $d$ vs Volume $V$")
ax_d.set_xlabel("Volume Adimensional ($V$)")
ax_d.set_ylabel("Altura Adimensional ($d$)")
ax_d.grid(True, linestyle="--", alpha=0.5)
ax_d.legend()

fig_cont.tight_layout()
cont_img_path = os.path.join(imgs_dir, "optm_continuation_Vstar.png")
fig_cont.savefig(cont_img_path, dpi=300)
print(f"Salvo gráfico de continuação: {cont_img_path}")
plt.close(fig_cont)

# ==============================================================================
# PARTE 3: Gotas com Obstáculos em V = 2V*/3 (Tubo r <= 1.5 e Piso z >= -3.2)
# ==============================================================================
print("\n" + "="*80)
print("3. RESTRIÇÕES GEOMÉTRICAS EM V = 2V*/3 (TUBO r <= 1.5 E PISO z >= -3.2)")
print("="*80)

def solve_droplet_with_custom_constraint(
    V_val: float,
    constraint_type: str, # "none", "tube", "floor"
    param_val: float = 0.0,
    points_num: int = 33
):
    def volume(h):
        return np.pi * (h + 2/3 * (h**3 + (1 + h**2)**1.5))
    def dvolume(h):
        return np.pi * (np.sqrt(1 + h**2) + h)**2
    h = optm.newton(lambda h: volume(h) - V_val, x0=0.0, fprime=dvolume, tol=1e-12)
    R = np.sqrt(1 + h**2)
    center = point(0.0, -h)
    arc = Arc(point(1.0, 0.0), point(0.0, -h - R), center, True, False)
    ctr = Contour(1.0)
    ctr.add_component(arc)
    ctr.discretize_n_lines(points_num - 1)
    Lpoints0 = np.hstack([ctr.Lmatrix.copy()[0:2, :], np.reshape(ctr.Lmatrix.copy()[3:5, -1], (2,1))])
    M = Lpoints0.shape[1]
    
    v = lambda x: volume_droplet(x, Lpoints0, center)
    energy = lambda x: potential_energy(x, Lpoints0, center, Bond)
    vol_c = optm.NonlinearConstraint(v, V_val, V_val)
    
    constraints = [vol_c]
    
    if constraint_type == "tube":
        # r_i <= r_max  ==>  Lpoints0[0, i] + x_i * (Lpoints0[0, i] - center[0]) <= r_max
        r_max = param_val
        coeffs = Lpoints0[0, :] - center[0]
        A_mat = np.diag(coeffs)
        lb_lin = np.full(M, -np.inf)
        ub_lin = r_max - Lpoints0[0, :]
        constraints.append(optm.LinearConstraint(A_mat, lb_lin, ub_lin))
    elif constraint_type == "floor":
        # z_i >= z_min  ==>  Lpoints0[1, i] + x_i * (Lpoints0[1, i] - center[1]) >= z_min
        z_min = param_val
        coeffs = Lpoints0[1, :] - center[1]
        A_mat = np.diag(coeffs)
        lb_lin = z_min - Lpoints0[1, :]
        ub_lin = np.full(M, np.inf)
        constraints.append(optm.LinearConstraint(A_mat, lb_lin, ub_lin))
        
    lb = np.full(M, -1.0 + 1e-8)
    ub = np.full(M, np.inf)
    lb[0] = 0.0
    ub[0] = 0.0
    
    res = optm.minimize(
        energy,
        np.zeros(M),
        method='SLSQP',
        constraints=constraints,
        bounds=optm.Bounds(lb, ub),
        options={'maxiter': 1000, 'ftol': 1e-12, 'disp': False}
    )
    
    res_pts, _ = deform_droplet(res.x, Lpoints0, center)
    r = np.flip(res_pts[0, :])
    # Origem no plano da agulha: z = 0 na agulha
    z = np.flip(res_pts[1, :]) - res_pts[1, 0]
    
    grad_E = approx_derivative(energy, res.x).ravel()[1:]
    grad_V = approx_derivative(v, res.x).ravel()[1:]
    lamb = np.dot(grad_V, grad_E) / np.dot(grad_V, grad_V)
    
    drop = Droplet(r, z, V_val, None, a, None, adimensional=True)
    return drop, lamb, res

print(f"\n>>> Resolvendo gota para V = 2V*/3 ({V2:.4f}) nas 3 configurações ...")

# 1. Gota Livre
drop_free, lamb_free, _ = solve_droplet_with_custom_constraint(V2, "none", points_num=33)
r_max_free = np.max(drop_free.r)
z_min_free = np.min(drop_free.z)
print(f"• Gota Livre:          r_max = {r_max_free:.4f}, z_min = {z_min_free:.4f}, lambda = {lamb_free:.5f}")

# 2. Restrição de Tubo (r <= 1.5)
drop_tube, lamb_tube, _ = solve_droplet_with_custom_constraint(V2, "tube", param_val=1.5, points_num=33)
r_max_tube = np.max(drop_tube.r)
z_min_tube = np.min(drop_tube.z)
print(f"• Tubo (r <= 1.5):     r_max = {r_max_tube:.4f}, z_min = {z_min_tube:.4f}, lambda = {lamb_tube:.5f}")

# 3. Restrição de Piso (z >= -3.2)
drop_floor, lamb_floor, _ = solve_droplet_with_custom_constraint(V2, "floor", param_val=-3.2, points_num=33)
r_max_floor = np.max(drop_floor.r)
z_min_floor = np.min(drop_floor.z)
print(f"• Piso (z >= -3.2):    r_max = {r_max_floor:.4f}, z_min = {z_min_floor:.4f}, lambda = {lamb_floor:.5f}")

obst_summary = f"""
------------------------------------------------------------------------------
EFEITO DOS OBSTÁCULOS EM V = 2V*/3 (V = {V2:.5f}):
• Gota Livre:        r_max = {r_max_free:.4f},  z_min = {z_min_free:.4f},  lambda = {lamb_free:.5f}
• Tubo (r <= 1.5):   r_max = {r_max_tube:.4f},  z_min = {z_min_tube:.4f},  lambda = {lamb_tube:.5f}
• Piso (z >= -3.2):  r_max = {r_max_floor:.4f},  z_min = {z_min_floor:.4f},  lambda = {lamb_floor:.5f}
------------------------------------------------------------------------------"""
print(obst_summary)
report_lines.append(obst_summary)

# Plot das Gotas com Obstáculos
fig_obs, ax_o = plt.subplots(figsize=(7, 7))
ax_o.set_aspect("equal")

# Gota Livre
x_f, z_f = drop_free.get_plot_vecs()
ax_o.plot(x_f, z_f, label=f"Livre ($\\hat{{\\lambda}}={lamb_free:.3f}$)", color="tab:blue", linewidth=2.0)

# Gota Tubo
x_t, z_t = drop_tube.get_plot_vecs()
ax_o.plot(x_t, z_t, "--", label=f"Tubo $r \\leq 1.5$ ($\\hat{{\\lambda}}={lamb_tube:.3f}$)", color="tab:green", linewidth=2.0)

# Gota Piso
x_p, z_p = drop_floor.get_plot_vecs()
ax_o.plot(x_p, z_p, "-.", label=f"Piso $z \\geq -3.2$ ($\\hat{{\\lambda}}={lamb_floor:.3f}$)", color="tab:red", linewidth=2.0)

# Desenhar Parede do Tubo (r = +- 1.5)
ax_o.axvline(1.5, color="dimgray", linestyle=":", linewidth=1.5, label="Parede do tubo ($r = 1.5$)")
ax_o.axvline(-1.5, color="dimgray", linestyle=":", linewidth=1.5)

# Desenhar Piso (z = -3.2)
ax_o.axhline(-3.2, color="brown", linestyle="--", linewidth=1.5, label="Piso ($z = -3.2$)")

# Agulha em z = 0
ax_o.plot([-1.0, -1.0], [0.0, 1.0], color="black", linewidth=2.5)
ax_o.plot([1.0, 1.0], [0.0, 1.0], color="black", linewidth=2.5, label="Agulha ($a=1$)")
ax_o.axhline(0, color="gray", linestyle="-", linewidth=0.8)

ax_o.set_title(f"Gotas em Equilíbrio com Obstáculos ($V = 2V^*/3 = {V2:.2f}$)\n$a = 1.0$ mm, $B = {Bond:.4e}$")
ax_o.set_xlabel(r"$r / a$")
ax_o.set_ylabel(r"$z / a$")
ax_o.set_xlim(-2.2, 2.2)
ax_o.set_ylim(-4.6, 1.2)
ax_o.grid(True, linestyle="--", alpha=0.5)
ax_o.legend(loc="lower left", fontsize=8.5)

fig_obs.tight_layout()
obst_img_path = os.path.join(imgs_dir, "optm_obstacles_2Vstar3.png")
fig_obs.savefig(obst_img_path, dpi=300)
print(f"Salvo gráfico de obstáculos: {obst_img_path}")
plt.close(fig_obs)

# Salvar relatório consolidado
report_file = os.path.join(imgs_dir, "optm_results.txt")
with open(report_file, "w", encoding="utf-8") as f:
    f.write("\n".join(report_lines))

print(f"\nRelatório completo gravado com sucesso em: {report_file}")
