import os
import sys
import numpy as np
import matplotlib.pyplot as plt

# Garantir importação dos módulos em src
src_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "src"))
if src_path not in sys.path:
    sys.path.append(src_path)

from droplet import *

# Diretório para salvar imagens e resultados
imgs_dir = os.path.join(os.path.dirname(__file__), "imgs")
os.makedirs(imgs_dir, exist_ok=True)

# ==============================================================================
# Parâmetros Físicos Adotados (instrucoes_trabalho_2_sme0251.pdf)
# ==============================================================================
g = 9.81             # m/s²
rho = 998.0          # kg/m³
gamma = 0.072        # N/m
delta_rho = rho      # rho_l - rho_g approx rho_l
lc = np.sqrt(gamma / (delta_rho * g)) # Comprimento capilar (~ 2.7119 mm)

# Na adimensionalização da gota apoiada, a escala de comprimento é lc, logo B = 1.0
B = 1.0
ds = 0.001
max_s = 10.0 * np.pi

thetas_deg = [60.0, 120.0]
A_values = [100.0, 4.0, 1.5, 0.6, 0.15, 0.01]


report_lines = []
report_lines.append("=" * 78)
report_lines.append("TRABALHO 2 - PARTE II: GOTA APOIADA PELAS EDOs")
report_lines.append(f"Parâmetros adotados: g = {g} m/s², rho = {rho} kg/m³, gamma = {gamma} N/m")
report_lines.append(f"Comprimento capilar: lc = {lc*1000:.4f} mm")
report_lines.append(f"Escala de adimensionalização: a = lc  ==>  B = 1.0")
report_lines.append("=" * 78)

results_dict = {}

for th_deg in thetas_deg:
    th_rad = np.radians(th_deg)
    results_dict[th_deg] = []
    
    # Limite teórico de gota grande (poça infinita): h_inf = 2 * sin(theta_c / 2)
    h_puddle_adim = 2.0 * np.sin(th_rad / 2.0)
    
    header_theta = f"""
------------------------------------------------------------------------------
ÂNGULO DE CONTATO: theta_c = {th_deg:.1f}° ({th_rad:.4f} rad)
Limite de poça infinita (gota grande): h_inf = {h_puddle_adim:.4f}
------------------------------------------------------------------------------
"""
    print(header_theta)
    report_lines.append(header_theta)
    
    # Cabeçalho da tabela de resultados
    table_header = (
        f"{'A':>6} | {'R (adim)':>9} | {'R_peq (adim)':>12} | "
        f"{'h (adim)':>9} | {'h_peq (adim)':>12} | {'V (adim)':.9}"
    )
    separator = "-" * len(table_header)
    print(table_header)
    print(separator)
    report_lines.append(table_header)
    report_lines.append(separator)
    
    # Figura individual para o ângulo atual
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.set_aspect("equal")
    
    # Desenhar o substrato sólido horizontal em z = 0
    ax.axhline(0, color="dimgray", linestyle="-", linewidth=1.5, label="Substrato sólido ($z=0$)")
    
    for idx, A in enumerate(A_values):
        drops = find_droplets(A, B, lc, max_s, ds, stop_val=th_rad, d_type="sessile")
        if not drops:
            print(f"A={A:4.2f}: nenhuma gota encontrada!")
            continue
            
        drop = drops[0]
        R_adim = drop.r[-1]
        h_adim = drop.get_height()
        V_adim = drop.V
        
        # Limites teóricos para gota pequena (calota esférica, A >> 1)
        R_small_adim = (2.0 / A) * np.sin(th_rad)
        h_small_adim = (2.0 / A) * (1.0 - np.cos(th_rad))
        
        results_dict[th_deg].append({
            "A": A,
            "R_adim": R_adim,
            "R_small_adim": R_small_adim,
            "h_adim": h_adim,
            "h_small_adim": h_small_adim,
            "h_puddle_adim": h_puddle_adim,
            "V_adim": V_adim,
            "droplet": drop
        })
        
        row_str = (
            f"{A:6.2f} | {R_adim:9.4f} | {R_small_adim:12.4f} | "
            f"{h_adim:9.4f} | {h_small_adim:12.4f} | {V_adim:9.4f}"
        )
        print(row_str)
        report_lines.append(row_str)
        
        # Plot da gota
        x_plot, z_plot = drop.get_plot_vecs()
        ax.plot(x_plot, z_plot, label=f"$A = {A}$ ($R={R_adim:.2f}, h={h_adim:.2f}$)", linewidth=2.0)
                
    # Linha tracejada do limite de poça infinita
    ax.axhline(h_puddle_adim, color="crimson", linestyle="--", linewidth=1.2,
               label=f"Limite de poça $h_\\infty = {h_puddle_adim:.2f}$")
               
    ax.set_title(f"Perfis de Gotas Apoiadas ($\\theta_c = {th_deg:.0f}^\\circ$)\n$B = 1.0$ (unidades de $\\ell_c$)")
    ax.set_xlabel(r"$r / \ell_c$")
    ax.set_ylabel(r"$z / \ell_c$")
    ax.set_ylim(-0.1, 4.0)
    ax.set_xlim(-7.0, 7.0)
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.legend(loc="upper right", ncols=2, fontsize=9)
    fig.tight_layout()
    
    img_name = f"sessile_drops_theta_{int(th_deg)}.png"
    img_path = os.path.join(imgs_dir, img_name)
    fig.savefig(img_path, dpi=300)
    print(f"\nSalvo gráfico individual: {img_path}")
    plt.close(fig)

# ==============================================================================
# Gráfico Comparativo Combinado (Lado a Lado para Relatório LaTeX)
# ==============================================================================
fig_comb, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 5), sharey=True)

for ax, th_deg in zip([ax1, ax2], thetas_deg):
    th_rad = np.radians(th_deg)
    h_puddle_adim = 2.0 * np.sin(th_rad / 2.0)
    
    ax.set_aspect("equal")
    ax.axhline(0, color="dimgray", linestyle="-", linewidth=1.5, label="Substrato ($z=0$)")
    
    for idx, item in enumerate(results_dict[th_deg]):
        drop = item["droplet"]
        A = item["A"]
        R_adim = item["R_adim"]
        h_adim = item["h_adim"]
        x_plot, z_plot = drop.get_plot_vecs()
        ax.plot(x_plot, z_plot, label=f"$A={A}$ ($R={R_adim:.2f}, h={h_adim:.2f}$)", linewidth=1.8)
                
    ax.axhline(h_puddle_adim, color="crimson", linestyle="--", linewidth=1.2,
               label=f"$h_\\infty = {h_puddle_adim:.2f}$")
    ax.set_title(f"$\\theta_c = {th_deg:.0f}^\\circ$")
    ax.set_xlabel(r"$r / \ell_c$")
    ax.set_ylim(-0.1, 4.0)
    ax.set_xlim(-7.0, 7.0)
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.legend(loc="upper right", ncols=2, fontsize=8)

ax1.set_ylabel(r"$z / \ell_c$")
fig_comb.tight_layout()
comb_img_path = os.path.join(imgs_dir, "sessile_comparison.png")
fig_comb.savefig(comb_img_path, dpi=300)
print(f"Salvo gráfico comparativo: {comb_img_path}")
plt.close(fig_comb)


report_text = "\n".join(report_lines)
txt_path = os.path.join(imgs_dir, "sessile_results.txt")
with open(txt_path, "w", encoding="utf-8") as f:
    f.write(report_text)
print(f"Resultados detalhados gravados em: {txt_path}\n")
