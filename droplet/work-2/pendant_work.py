import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import minimize_scalar, root_scalar

# Garantir importação dos módulos em src
src_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "src"))
if src_path not in sys.path:
    sys.path.append(src_path)

from droplet import *

# Diretório para salvar imagens
imgs_dir = os.path.join(os.path.dirname(__file__), "imgs")
os.makedirs(imgs_dir, exist_ok=True)

# ==============================================================================
# Parâmetros Físicos (instrucoes_trabalho_2_sme0251.pdf)
# ==============================================================================
g = 9.81             # m/s²
rho = 998.0          # kg/m³
gamma = 0.072        # N/m
delta_rho = rho      # rho_l - rho_g approx rho_l
capillary_length = np.sqrt(gamma / (delta_rho * g)) # ~ 2.71 mm

cases = [
    {
        "name": "a = 1.0 mm",
        "file_tag": "1mm",
        "a": 0.001,
        "max_s": 4.0 * np.pi,
        "ds": 0.002,
        "A_range": np.linspace(0.05, 3.0, 500),
        "bracket_Vstar": (1.15, 1.25),
    },
    {
        "name": "a = 0.1 mm",
        "file_tag": "0.1mm",
        "a": 0.0001,
        "max_s": 12.0 * np.pi,
        "ds": 0.005,
        "A_range": np.linspace(0.15, 3.0, 500),
        "bracket_Vstar": (0.205, 0.5),
    }
]

report_lines = []
report_lines.append("=" * 72)
report_lines.append("TRABALHO 2 - PARTE I: GOTA PENDENTE PELAS EDOs")
report_lines.append(f"Parâmetros adotados: g = {g} m/s², rho = {rho} kg/m³, gamma = {gamma} N/m")
report_lines.append(f"Comprimento capilar: lc = {capillary_length*1000:.4f} mm")
report_lines.append("=" * 72)

for case in cases:
    a = case["a"]
    name = case["name"]
    file_tag = case["file_tag"]
    max_s = case["max_s"]
    ds = case["ds"]
    
    # Número de Bond
    Bond = delta_rho * g * (a**2) / gamma
    
    # Lei de Tate
    V_tate_dim = (2.0 * np.pi * a * gamma) / (delta_rho * g) # m³
    V_tate_adim = 2.0 * np.pi / Bond                        # V_tate / a³
    
    print(f"\n>>> Processando {name} (Bond = {Bond:.6e}) ...")
    
    # --------------------------------------------------------------------------
    # 1. Determinação Precisa do Volume Máximo V*
    # --------------------------------------------------------------------------
    def V_droplet(A):
        return max_V_droplet(A, Bond, a, max_s, ds)
    
    tol = 1.0e-11
    
    A_min = case["bracket_Vstar"][0]
    A_max = case["bracket_Vstar"][1]
    while A_max - A_min > tol:
        A_l = A_min + (A_max - A_min) / 3
        A_r = A_max - (A_max - A_min) / 3

        V_l = V_droplet(A_l)
        V_r = V_droplet(A_r)

        if V_l.V < V_r.V:
            A_min = A_l
        else:
            A_max = A_r

    A_star = (A_min + A_max) / 2.0
    d_star_drop = V_droplet(A_star)
    V_star_adim = d_star_drop.V
    d_star_adim = d_star_drop.get_height()
    theta_star = d_star_drop.theta
  
    ratio_tate = V_star_adim / V_tate_adim
    diff_tate_pct = (1.0 - ratio_tate) * 100.0

    # --------------------------------------------------------------------------
    # 2. Coleta da Família de Equilíbrios para as Curvas V x d e A x V
    # --------------------------------------------------------------------------
    list_V = []
    list_d = []
    list_A = []
    
    for A_val in case["A_range"]:
        drops = find_droplets(A_val, Bond, a, max_s, ds)
        for dr in drops:
            list_V.append(dr.V)
            list_d.append(dr.get_height())
            list_A.append(A_val)
            
    list_V = np.array(list_V)
    list_d = np.array(list_d)
    list_A = np.array(list_A)

    # --------------------------------------------------------------------------
    # 3. Formas das Gotas em V*/3, 2V*/3 e V*
    # --------------------------------------------------------------------------
    V_targets = [V_star_adim / 3.0, 2.0 * V_star_adim / 3.0, V_star_adim]
    target_labels = [r"$V^*/3$", r"$2V^*/3$", r"$V^*$"]
    selected_droplets = []
    
    # Encontrar as gotas correspondentes aos volumes alvo no ramo estável
    for V_t, lbl in zip(V_targets, target_labels):
        if abs(V_t - V_star_adim) < 1e-4:
            selected_droplets.append((d_star_drop, lbl, V_star_adim))
        else:
            # Selecionar no ramo físico (duas primeiras interseções apenas)
            best_match = None
            best_match_A = 0.0
            best_err = float("inf")
            # Para a = 1mm, A varia de A_star até ~2.05 no ramo físico
            # Para a = 0.1mm, A varia de A_star até ~2.05
            search_A = np.linspace(0.15, 1.95, 100)
            for A_val in search_A:
                drops = find_droplets(A_val, Bond, a, max_s, ds)
                # Apenas as primeiras 2 interseções pertencem à família física principal
                physical_drops = drops[:2] if len(drops) >= 2 else drops
                for dr in physical_drops:
                    err = abs(dr.V - V_t)
                    if err < best_err:
                        best_err = err
                        best_match = dr
                        best_match_A = A_val
            
            if best_match:
                A = shooting(V_t, best_match_A, best_match_A + 0.02, Bond, a,max_iter=100, max_s=max_s)
                ld = find_droplets(A, Bond, a, max_s, ds)
                if len(ld) >= 2:
                    ld = ld[:2]
                best_match = sorted(ld, key=lambda d: abs(d.V - V_t))[0]
            
            selected_droplets.append((best_match, lbl, best_match.V if best_match else V_t))


    # --------------------------------------------------------------------------
    # Registro dos Resultados
    # --------------------------------------------------------------------------
    case_summary = f"""
----------------------------------------------------------------------
Caso: {name} (a = {a*1000} mm, B = {Bond:.6e})
----------------------------------------------------------------------
• Volume Máximo (V*):
  - Adimensional: V* = {V_star_adim:.10f}
• Parâmetros no Volume Máximo:
  - Curvatura no ápice: A* = {A_star:.10f}
  - Altura da gota:     d* = {d_star_adim:.5f} (adimensional)
  - Ângulono no bocal:  theta_L = {theta_star}
• Comparação com a Lei de Tate:
  - V_Tate (adimensional): {V_tate_adim:.5f}
  - Razão V* / V_Tate:     {ratio_tate:.5f} ({ratio_tate*100:.2f}%)
  - Diferença relativa:    {diff_tate_pct:.5f}% menor que a Lei de Tate
----------------------------------------------------------------------"""
    print(case_summary)
    report_lines.append(case_summary)

    # --------------------------------------------------------------------------
    # Gráfico 1: Curva V x d (adimensional)
    # --------------------------------------------------------------------------
    fig_vd, ax_vd = plt.subplots(figsize=(7, 6))
    if name == "a = 0.1 mm":
        ax_vd.set_xscale('log')
    ax_vd.scatter(list_V, list_d, s=12, alpha=0.7, color="tab:blue", label="Soluções de equilíbrio")
    ax_vd.plot([V_star_adim], [d_star_adim], "ro", markersize=8, label=f"$V^* = {V_star_adim:.2f}, d^* = {d_star_adim:.2f}$")
    ax_vd.set_title(f"Gota Pendente ({name}): Altura $d$ vs Volume $V$\n($B = {Bond:.4e}$)")
    ax_vd.set_xlabel("Volume Adimensional ($V$)")
    ax_vd.set_ylabel("Altura Adimensional ($d$)")
    ax_vd.grid(True, linestyle="--", alpha=0.5)
    ax_vd.legend(loc="lower right")
    fig_vd.tight_layout()
    vxd_path = os.path.join(imgs_dir, f"pendant_Vxd_{file_tag}.png")
    fig_vd.savefig(vxd_path, dpi=300)
    print(f"Salvo: {vxd_path}")
    plt.close(fig_vd)

    # --------------------------------------------------------------------------
    # Gráfico 2: Diagrama A x V (adimensional)
    # --------------------------------------------------------------------------
    fig_av, ax_av = plt.subplots(figsize=(7, 6))
    if name == "a = 0.1 mm":
        ax_av.set_xscale('log')
    ax_av.scatter(list_V, list_A, s=12, alpha=0.7, color="tab:purple", label="Soluções de equilíbrio")
    ax_av.plot([V_star_adim], [A_star], "ro", markersize=8, label=f"Dobra em $V^* = {V_star_adim:.2f}, A^* = {A_star:.3f}$")
    ax_av.axvline(V_star_adim, color="red", linestyle=":", alpha=0.6, label="Limite estável ($V^*$)")
    ax_av.set_title(f"Gota Pendente ({name}): Diagrama Pressão-Volume ($A \\times V$)\n($B = {Bond:.4e}$)")
    ax_av.set_xlabel("Volume Adimensional ($V$)")
    ax_av.set_ylabel("Pressão no Ápice Adimensional ($A$)")
    ax_av.grid(True, linestyle="--", alpha=0.5)
    ax_av.legend(loc="upper right")
    fig_av.tight_layout()
    vxa_path = os.path.join(imgs_dir, f"pendant_VxA_{file_tag}.png")
    fig_av.savefig(vxa_path, dpi=300)
    print(f"Salvo: {vxa_path}")
    plt.close(fig_av)

    # --------------------------------------------------------------------------
    # Gráfico 3: Formas das Gotas (V*/3, 2V*/3 e V*) em escala com agulha
    # --------------------------------------------------------------------------
    fig_shapes, ax_s = plt.subplots(figsize=(6, 7))
    ax_s.set_aspect("equal")
    colors = ["tab:green", "tab:orange", "tab:red"]
    
    for (dr, lbl, v_act), col in zip(selected_droplets, colors):
        if dr is not None:
            x_p, z_p = dr.get_plot_vecs()
            ax_s.plot(x_p, z_p, label=f"{lbl} ($V={v_act:.2f}$)", color=col, linewidth=2.0)
            
    # Borda e tubo da agulha (r = 1, z >= 0)
    ax_s.plot([-1.0, -1.0], [0.0, 1.5], color="black", linewidth=2.5)
    ax_s.plot([1.0, 1.0], [0.0, 1.5], color="black", linewidth=2.5, label="Agulha")
    ax_s.axhline(0, color="dimgray", linestyle=":", linewidth=1.0)
    
    ax_s.set_title(f"Formas das Gotas em Equilíbrio ({name})\n($V^*/3, 2V^*/3, V^*$)")
    ax_s.set_xlabel(r"$r / a$")
    ax_s.set_ylabel(r"$z / a$")
    ax_s.grid(True, linestyle="--", alpha=0.5)
    ax_s.legend(loc="lower left", fontsize=9)
    fig_shapes.tight_layout()
    shapes_path = os.path.join(imgs_dir, f"pendant_shapes_{file_tag}.png")
    fig_shapes.savefig(shapes_path, dpi=300)
    print(f"Salvo: {shapes_path}")
    plt.close(fig_shapes)

# Salvar relatório consolidado
report_text = "\n".join(report_lines)
report_file = os.path.join(imgs_dir, "pendant_results.txt")
with open(report_file, "w", encoding="utf-8") as f:
    f.write(report_text)
print(f"\nResultados gravados com sucesso em: {report_file}")
