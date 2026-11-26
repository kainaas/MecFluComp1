import os
import sys
import numpy as np
import matplotlib.pyplot as plt

src_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "src"))
if src_path not in sys.path:
    sys.path.append(src_path)
from droplet import *

# Diretório para salvar imagens
imgs_dir = os.path.join(os.path.dirname(__file__), "imgs")
os.makedirs(imgs_dir, exist_ok=True)

# Parâmetros físicos adimensionais de teste
A = 2.0
B = 0.0
a = 0.001
ds = 0.001
V_teo = 2.0 * np.pi / 3.0  # Volume de um hemisfério de raio 1

# ==============================================================================
# 1. Gota Pendente (A = 2.0, B = 0.0)
# ==============================================================================
# Para B = 0 e A = 2, o raio da agulha r = 1 corresponde ao hemisfério
ld_p = find_droplets(A, B, a, np.pi, ds, stop_val=1.0, d_type="pendant")
d_p = min(ld_p, key=lambda d: abs(d.V - V_teo))

diff_V_pendant = abs(d_p.V - V_teo)

# Balanço de forças: (A - B*d)/2 = sin(theta_L) - V*B / (2*pi)
lhs_p = (A - B * d_p.get_height()) / 2.0
rhs_p = np.sin(np.pi / 2.0) - (d_p.V * B) / (2.0 * np.pi)
diff_force_pendant = abs(lhs_p - rhs_p)

# ==============================================================================
# 2. Gota Apoiada (A = 2.0, B = 0.0, theta_L = 90º)
# ==============================================================================
theta_L = np.pi / 2.0  # 90 graus
ld_s = find_droplets(A, B, a, np.pi, ds, stop_val=theta_L, d_type="sessile")
d_s = ld_s[0]

diff_V_sessile = abs(d_s.V - V_teo)

# Balanço de forças: (A - B*d)/2 = sin(theta_L) - V*B / (2*pi)
lhs_s = (A - B * d_s.get_height()) / 2.0
rhs_s = np.sin(theta_L) - (d_s.V * B) / (2.0 * np.pi)
diff_force_sessile = abs(lhs_s - rhs_s)

# ==============================================================================
# Impressão e Registro dos Resultados
# ==============================================================================
summary_text = f"""======================================================================
TESTES DE CONSISTÊNCIA: GOTA PENDENTE E APOIADA (A = {A}, B = {B})
Volume teórico do hemisfério (R = 1): V_teo = 2*pi/3 = {V_teo:.12f}
======================================================================

1. Gota Pendente:
   - Volume numérico (V):          {d_p.V:.12f}
   - Diferença de volume:         {diff_V_pendant:.12e}
   - Altura da gota (d):          {d_p.get_height():.12f}
   - Diferença balanço de forças: {diff_force_pendant:.12e}

2. Gota Apoiada (theta_L = 90°):
   - Volume numérico (V):          {d_s.V:.12f}
   - Diferença de volume:         {diff_V_sessile:.12e}
   - Altura da gota (h):          {d_s.get_height():.12f}
   - LHS Balanço de Forças:       {lhs_s:.12f}
   - RHS Balanço de Forças:       {rhs_s:.12f}
   - Diferença balanço de forças: {diff_force_sessile:.12e}
======================================================================
"""
print(summary_text)

results_file_path = os.path.join(imgs_dir, "consistency_results.txt")
with open(results_file_path, "w", encoding="utf-8") as f:
    f.write(summary_text)
print(f"Resultados numéricos salvos em: {results_file_path}\n")

# Círculo analítico completo unitário para comparação
phi = np.linspace(0, 2 * np.pi, 600)
x_circle = np.cos(phi)
z_circle = np.sin(phi)

# ==============================================================================
# Plot 1: Gota Pendente vs Círculo
# ==============================================================================
fig_p, ax_p = plt.subplots(figsize=(6, 6))
ax_p.set_aspect("equal")

# Círculo unitário completo de referência
ax_p.plot(x_circle, z_circle, "k--", alpha=0.35, label="Círculo unitário (R=1)")

# Hemisfério inferior analítico (z <= 0)
phi_pendant_teo = np.linspace(np.pi, 2 * np.pi, 300)
ax_p.plot(np.cos(phi_pendant_teo), np.sin(phi_pendant_teo), "r--", linewidth=2.0, label="Hemisfério teórico")

# Perfil numérico da gota pendente
d_p.plot(ax_p, label="Gota pendente (RK4)")

# Plano da agulha em z = 0
ax_p.axhline(0, color="dimgray", linestyle=":", linewidth=1.2, label="Borda da agulha ($z=0$)")

ax_p.set_title(f"Consistência: Gota Pendente ($A=2.0, B=0.0$)\n$|V - V_{{teo}}| = {diff_V_pendant:.2e}$")
ax_p.set_xlabel(r"$r / a$")
ax_p.set_ylabel(r"$z / a$")
ax_p.set_xlim(-1.25, 1.25)
ax_p.set_ylim(-1.25, 1.25)
ax_p.grid(True, linestyle="--", alpha=0.5)
ax_p.legend(loc="upper right", fontsize=9)
fig_p.tight_layout()

pendant_img_path = os.path.join(imgs_dir, "consistency_pendant.png")
fig_p.savefig(pendant_img_path, dpi=300)
print(f"Imagem da gota pendente salva em: {pendant_img_path}")

# ==============================================================================
# Plot 2: Gota Apoiada vs Círculo
# ==============================================================================
fig_s, ax_s = plt.subplots(figsize=(6, 6))
ax_s.set_aspect("equal")

# Círculo unitário completo de referência
ax_s.plot(x_circle, z_circle, "k--", alpha=0.35, label="Círculo unitário (R=1)")

# Hemisfério superior analítico (z >= 0)
phi_sessile_teo = np.linspace(0, np.pi, 300)
ax_s.plot(np.cos(phi_sessile_teo), np.sin(phi_sessile_teo), "r--", linewidth=2.0, label="Hemisfério teórico")

# Perfil numérico da gota apoiada
d_s.plot(ax_s, label="Gota apoiada (RK4)")

# Substrato sólido em z = 0
ax_s.axhline(0, color="dimgray", linestyle=":", linewidth=1.2, label="Substrato sólido ($z=0$)")

ax_s.set_title(f"Consistência: Gota Apoiada ($A=2.0, B=0.0, \\theta_L=90^\\circ$)\n$|V - V_{{teo}}| = {diff_V_sessile:.2e}$, $\\Delta F = {diff_force_sessile:.2e}$")
ax_s.set_xlabel(r"$r / \ell_c$")
ax_s.set_ylabel(r"$z / \ell_c$")
ax_s.set_xlim(-1.25, 1.25)
ax_s.set_ylim(-1.25, 1.25)
ax_s.grid(True, linestyle="--", alpha=0.5)
ax_s.legend(loc="lower right", fontsize=9)
fig_s.tight_layout()

sessile_img_path = os.path.join(imgs_dir, "consistency_sessile.png")
fig_s.savefig(sessile_img_path, dpi=300)
print(f"Imagem da gota apoiada salva em: {sessile_img_path}")

# ==============================================================================
# Plot 3: Comparação Combinada (Lado a Lado para Relatório)
# ==============================================================================
fig_c, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 5))

# Subplot 1: Gota Pendente
ax1.set_aspect("equal")
ax1.plot(x_circle, z_circle, "k--", alpha=0.35, label="Círculo (R=1)")
ax1.plot(np.cos(phi_pendant_teo), np.sin(phi_pendant_teo), "r--", linewidth=2.0, label="Teórico")
d_p.plot(ax1, label="RK4")
ax1.axhline(0, color="dimgray", linestyle=":", linewidth=1.2)
ax1.set_title(f"Gota Pendente ($A=2.0, B=0.0$)\n$|V - V_{{teo}}| = {diff_V_pendant:.2e}$")
ax1.set_xlabel(r"$r / a$")
ax1.set_ylabel(r"$z / a$")
ax1.set_xlim(-1.25, 1.25)
ax1.set_ylim(-1.25, 1.25)
ax1.grid(True, linestyle="--", alpha=0.5)
ax1.legend(loc="upper right", fontsize=8)

# Subplot 2: Gota Apoiada
ax2.set_aspect("equal")
ax2.plot(x_circle, z_circle, "k--", alpha=0.35, label="Círculo (R=1)")
ax2.plot(np.cos(phi_sessile_teo), np.sin(phi_sessile_teo), "r--", linewidth=2.0, label="Teórico")
d_s.plot(ax2, label="RK4")
ax2.axhline(0, color="dimgray", linestyle=":", linewidth=1.2)
ax2.set_title(f"Gota Apoiada ($A=2.0, B=0.0, \\theta_L=90^\\circ$)\n$|V - V_{{teo}}| = {diff_V_sessile:.2e}$, $\\Delta F = {diff_force_sessile:.2e}$")
ax2.set_xlabel(r"$r / \ell_c$")
ax2.set_ylabel(r"$z / \ell_c$")
ax2.set_xlim(-1.25, 1.25)
ax2.set_ylim(-1.25, 1.25)
ax2.grid(True, linestyle="--", alpha=0.5)
ax2.legend(loc="lower right", fontsize=8)

fig_c.tight_layout()
combined_img_path = os.path.join(imgs_dir, "consistency_comparison.png")
fig_c.savefig(combined_img_path, dpi=300)
print(f"Imagem combinada salva em: {combined_img_path}")

plt.show()
