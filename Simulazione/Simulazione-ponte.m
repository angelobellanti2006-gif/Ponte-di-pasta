clear; clc; close all;

L         = 1000;
H         = 500;
N_campate = 8;

E      = 3500;
d_spag = 1.75;
A_spag = pi * (d_spag / 2)^2;
I_spag = pi * (d_spag^4) / 64;

n_arco = 25;
n_imp  = 20;
n_vert = 6;
n_diag = 6;

F_tot  = -90;

dx    = L / N_campate;
x_imp = (0:dx:L)';
y_imp = zeros(size(x_imp));

x_arco = x_imp(2:end-1);
y_arco = 4 * H * (x_arco / L) .* (1 - x_arco / L);

Nodi   = [x_imp, y_imp; x_arco, y_arco];
n_nodi = size(Nodi, 1);

idx_arco   = (N_campate + 2) : n_nodi;
n_arco_seq = [1, idx_arco, N_campate + 1];
meta       = N_campate / 2;

aste_imp  = [(1:N_campate)', (2:N_campate+1)'];
aste_arco = [n_arco_seq(1:end-1)', n_arco_seq(2:end)'];
aste_vert = [(2:N_campate)', idx_arco'];
aste_diag = [(2:meta)', idx_arco(2:meta)'; ...
             ((meta+2):N_campate)', idx_arco(meta:(N_campate-2))'];

Aste = [
    aste_imp,  repmat([n_imp  * A_spag, n_imp  * I_spag], size(aste_imp,  1), 1);
    aste_arco, repmat([n_arco * A_spag, n_arco * I_spag], size(aste_arco, 1), 1);
    aste_vert, repmat([n_vert * A_spag, n_vert * I_spag], size(aste_vert, 1), 1);
    aste_diag, repmat([n_diag * A_spag, n_diag * I_spag], size(aste_diag, 1), 1)
];
n_aste = size(Aste, 1);

dx_e = Nodi(Aste(:,2), 1) - Nodi(Aste(:,1), 1);
dy_e = Nodi(Aste(:,2), 2) - Nodi(Aste(:,1), 2);
Le   = hypot(dx_e, dy_e);
c    = dx_e ./ Le;
s    = dy_e ./ Le;

gdof = 2 * n_nodi;
K    = zeros(gdof);

for e = 1:n_aste
    ke = (E * Aste(e, 3) / Le(e)) * [
         c(e)^2,      c(e)*s(e), -c(e)^2,     -c(e)*s(e);
         c(e)*s(e),   s(e)^2,    -c(e)*s(e),  -s(e)^2;
        -c(e)^2,     -c(e)*s(e),  c(e)^2,      c(e)*s(e);
        -c(e)*s(e),  -s(e)^2,     c(e)*s(e),   s(e)^2
    ];
    dofs = [2*Aste(e,1)-1, 2*Aste(e,1), 2*Aste(e,2)-1, 2*Aste(e,2)];
    K(dofs, dofs) = K(dofs, dofs) + ke;
end

F = zeros(gdof, 1);
nodo_centro = meta + 1;
F(2 * (nodo_centro + (-1:1))) = F_tot * [0.25; 0.50; 0.25];

vincoli = [1, 2, 2*(N_campate + 1)];
liberi  = setdiff(1:gdof, vincoli);

U = zeros(gdof, 1);
U(liberi) = K(liberi, liberi) \ F(liberi);

N_forza = zeros(n_aste, 1);
FS_buck = inf(n_aste, 1);
P_crit  = (pi^2 * E .* Aste(:, 4)) ./ (Le.^2);

for e = 1:n_aste
    dofs = [2*Aste(e,1)-1, 2*Aste(e,1), 2*Aste(e,2)-1, 2*Aste(e,2)];
    delta_L    = [-c(e), -s(e), c(e), s(e)] * U(dofs);
    N_forza(e) = (E * Aste(e, 3) / Le(e)) * delta_L;
    if N_forza(e) < 0
        FS_buck(e) = P_crit(e) / abs(N_forza(e));
    end
end
sigma = N_forza ./ Aste(:, 3);

freccia_max       = min(U(2:2:end));
[max_traz, idx_t] = max(N_forza);
[max_comp, idx_c] = min(N_forza);
[min_fs_b, idx_b] = min(FS_buck);

fprintf('====================================================\n');
fprintf(' RISULTATI SIMULAZIONE FEM 2D - PONTE AD ARCO\n');
fprintf('====================================================\n');
fprintf('Carico applicato:            %.2f N (%.2f kg)\n', abs(F_tot), abs(F_tot)/9.81);
fprintf('Freccia massima impalcato:   %.2f mm\n', abs(freccia_max));
fprintf('Max Trazione (Asta %d):      +%.2f N (+%.2f MPa)\n', idx_t, max_traz, sigma(idx_t));
fprintf('Max Compressione (Asta %d):  %.2f N (%.2f MPa)\n', idx_c, max_comp, sigma(idx_c));
fprintf('Min FS Buckling (Asta %d):   %.2f (P_cr = %.2f N)\n', idx_b, min_fs_b, P_crit(idx_b));
fprintf('====================================================\n');

fig = figure('Color', 'w', 'Position', [100, 100, 1100, 520]);
ax  = axes(fig, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');
hold(ax, 'on'); grid(ax, 'on'); axis(ax, 'equal');

scala_def = 20;
Nodi_def  = Nodi + scala_def * reshape(U, 2, n_nodi)';

for e = 1:n_aste
    plot(ax, Nodi(Aste(e,1:2), 1), Nodi(Aste(e,1:2), 2), '--', ...
        'Color', [0.75 0.75 0.75], 'LineWidth', 1.2, 'HandleVisibility', 'off');
end

N_max = max(abs(N_forza));
for e = 1:n_aste
    if N_forza(e) > 0.1
        col = [0.05, 0.45, 0.85];
    elseif N_forza(e) < -0.1
        col = [0.85, 0.15, 0.15];
    else
        col = [0.4, 0.4, 0.4];
    end
    lw = 1.2 + 2.8 * (abs(N_forza(e)) / N_max);
    plot(ax, Nodi_def(Aste(e,1:2), 1), Nodi_def(Aste(e,1:2), 2), '-', ...
        'Color', col, 'LineWidth', lw, 'HandleVisibility', 'off');
end

plot(ax, Nodi_def(:,1), Nodi_def(:,2), 'ko', 'MarkerFaceColor', 'w', ...
    'MarkerSize', 5, 'HandleVisibility', 'off');

plot(ax, nan, nan, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.2, 'DisplayName', 'Indeformata');
plot(ax, nan, nan, '-',  'Color', [0.85 0.15 0.15], 'LineWidth', 2.2, 'DisplayName', 'Compressione');
plot(ax, nan, nan, '-',  'Color', [0.05 0.45 0.85], 'LineWidth', 2.2, 'DisplayName', 'Trazione');
legend(ax, 'Location', 'northeast', 'TextColor', 'k', 'Color', 'w');

title(ax, sprintf('Deformata (amplificata %dx) — Freccia max: %.2f mm', scala_def, abs(freccia_max)), 'Color', 'k');
xlabel(ax, 'x [mm]'); ylabel(ax, 'y [mm]');
xlim(ax, [-50, L + 50]);
ylim(ax, [-60, H + 40]);
