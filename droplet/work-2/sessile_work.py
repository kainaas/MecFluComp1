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
A_values = [4.0, 1.5, 0.6, 0.15]

# Paleta de cores para os diferentes tamanhos de gota
colors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"]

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
    h_puddle_dim = h_puddle_adim * lc
    
    header_theta = f"""
------------------------------------------------------------------------------
ÂNGULO DE CONTATO: theta_c = {th_deg:.1f}° ({th_rad:.4f} rad)
Limite de poça infinita (gota grande): h_inf = {h_puddle_adim:.4f} lc = {h_puddle_dim*1000:.4f} mm
------------------------------------------------------------------------------
"""
    print(header_theta)
    report_lines.append(header_theta)
    
    # Cabeçalho da tabela de resultados
    table_header = (
        f"{'A':>6} | {'R (adim)':>9} {'R (mm)':>9} | {'R_peq (adim)':>12} | "
        f"{'h (adim)':>9} {'h (mm)':>9} | {'h_peq (adim)':>12} | {'V (adim)':>9} {'V (mm³)':>9}"
    )
    separator = "-" * len(table_header)
    print(table_header)
    print(separator)
    report_lines.append(table_header)
    report_lines.append(separator)
    
    # Figura individual para o ângulo atual
    fig, ax = plt.subplots(figsize=(7, 3.8))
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
        
        R_dim = R_adim * lc
        h_dim = h_adim * lc
        V_dim = V_adim * (lc**3)
        
        # Limites teóricos para gota pequena (calota esférica, A >> 1)
        R_small_adim = (2.0 / A) * np.sin(th_rad)
        h_small_adim = (2.0 / A) * (1.0 - np.cos(th_rad))
        
        results_dict[th_deg].append({
            "A": A,
            "R_adim": R_adim,
            "R_dim": R_dim,
            "R_small_adim": R_small_adim,
            "h_adim": h_adim,
            "h_dim": h_dim,
            "h_small_adim": h_small_adim,
            "h_puddle_adim": h_puddle_adim,
            "V_adim": V_adim,
            "V_dim": V_dim,
            "droplet": drop
        })
        
        row_str = (
            f"{A:6.2f} | {R_adim:9.4f} {R_dim*1000:9.4f} | {R_small_adim:12.4f} | "
            f"{h_adim:9.4f} {h_dim*1000:9.4f} | {h_small_adim:12.4f} | {V_adim:9.4f} {V_dim*1e9:9.4f}"
        )
        print(row_str)
        report_lines.append(row_str)
        
        # Plot da gota
        x_plot, z_plot = drop.get_plot_vecs()
        ax.plot(x_plot, z_plot, label=f"$A = {A}$ ($R={R_adim:.2f}, h={h_adim:.2f}$)",
                color=colors[idx], linewidth=2.0)
                
    # Linha tracejada do limite de poça infinita
    ax.axhline(h_puddle_adim, color="crimson", linestyle="--", linewidth=1.2,
               label=f"Limite de poça $h_\\infty = {h_puddle_adim:.2f}$")
               
    ax.set_title(f"Perfis de Gotas Apoiadas ($\\theta_c = {th_deg:.0f}^\\circ$)\n$B = 1.0$ (unidades de $\\ell_c$)")
    ax.set_xlabel(r"$r / \ell_c$")
    ax.set_ylabel(r"$z / \ell_c$")
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.legend(loc="upper right", fontsize=9)
    fig.tight_layout()
    
    img_name = f"sessile_drops_theta_{int(th_deg)}.png"
    img_path = os.path.join(imgs_dir, img_name)
    fig.savefig(img_path, dpi=300)
    print(f"\nSalvo gráfico individual: {img_path}")
    plt.close(fig)

# ==============================================================================
# Gráfico Comparativo Combinado (Lado a Lado para Relatório LaTeX)
# ==============================================================================
fig_comb, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 3.8), sharey=True)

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
        ax.plot(x_plot, z_plot, label=f"$A={A}$ ($R={R_adim:.2f}, h={h_adim:.2f}$)",
                color=colors[idx], linewidth=1.8)
                
    ax.axhline(h_puddle_adim, color="crimson", linestyle="--", linewidth=1.2,
               label=f"$h_\\infty = {h_puddle_adim:.2f}$")
    ax.set_title(f"$\\theta_c = {th_deg:.0f}^\\circ$")
    ax.set_xlabel(r"$r / \ell_c$")
    ax.set_ylim(-0.1, 2.0)
    ax.set_xlim(-3.8, 3.8)
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.legend(loc="upper right", fontsize=8)

ax1.set_ylabel(r"$z / \ell_c$")
fig_comb.tight_layout()
comb_img_path = os.path.join(imgs_dir, "sessile_comparison.png")
fig_comb.savefig(comb_img_path, dpi=300)
print(f"Salvo gráfico comparativo: {comb_img_path}")
plt.close(fig_comb)

# ==============================================================================
# Gravação do Relatório Textual (.txt)
# ==============================================================================
report_lines.append("\n" + "=" * 78)
report_lines.append("OBSERVAÇÕES E DISCUSSÃO DOS LIMITES FÍSICOS:")
report_lines.append("1. Limite de Gota Pequena (A >> 1, ex: A = 4.0):")
report_lines.append("   A gravidade é desprezível frente à capilaridade. A gota comporta-se como")
report_lines.append("   uma calota esférica de raio R_0 = 2/A, com:")
report_lines.append("   R = (2/A) * sin(theta_c),   h = (2/A) * (1 - cos(theta_c)).")
report_lines.append("   Os valores numéricos de R e h convergem diretamente para essa fórmula analítica.")
report_lines.append("")
report_lines.append("2. Limite de Gota Grande (A << 1, ex: A = 0.15):")
report_lines.append("   A gota espalha-se radialmente sob a ação do peso (formando uma poça).")
report_lines.append("   A curvatura no ápice tende a zero e a altura da poça atinge a cota assintótica:")
report_lines.append("   h_inf = 2 * sin(theta_c / 2),")
report_lines.append("   comprovada numericamente nos gráficos (h se aproxima da linha tracejada h_inf).")
report_lines.append("")
report_lines.append("3. Inexistência de Volume Máximo na Gota Apoiada:")
report_lines.append("   Diferentemente da gota pendente (onde a gravidade atua puxando o líquido para")
report_lines.append("   baixo contra a linha de contato da agulha, causando estrangulamento e quebra),")
report_lines.append("   na gota apoiada o substrato sólido horizontal fornece suporte mecânico contínuo.")
report_lines.append("   Conforme o volume aumenta indefinidamente, a gota simplesmente espalha-se em")
report_lines.append("   uma poça cada vez mais larga (R -> inf) com espessura constante assintótica h_inf,")
report_lines.append("   sem nunca perder o equilíbrio estático.")
report_lines.append("=" * 78)

report_text = "\n".join(report_lines)
txt_path = os.path.join(imgs_dir, "sessile_results.txt")
with open(txt_path, "w", encoding="utf-8") as f:
    f.write(report_text)
print(f"Resultados detalhados gravados em: {txt_path}\n")
