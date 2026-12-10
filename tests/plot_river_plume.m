% Plot FVCOM-Lag river-plume example output (run from repository root)
% Usage:
%   ./fvcom_lag examples/river_plume/river_plume.nml
%   matlab -batch "run('tests/plot_river_plume.m')"
clear; clc;

repo_root = fileparts(fileparts(mfilename('fullpath')));
f_for     = fullfile(repo_root, 'examples', 'river_plume', 'river_plume_forcing.nc');
f_lag     = fullfile(repo_root, 'build', 'river_plume_lag.nc');
out_png   = fullfile(repo_root, 'build', 'river_plume_overview.png');

if ~isfile(f_lag)
    error('Output file "%s" not found. Run "./fvcom_lag examples/river_plume/river_plume.nml" first.', f_lag);
end

% Read FVCOM grid & Day-20 surface salinity background
gx  = double(ncread(f_for, 'x')) / 1e3;
gy  = double(ncread(f_for, 'y')) / 1e3;
nv  = double(ncread(f_for, 'nv'));
if size(nv, 1) == 3 && size(nv, 2) ~= 3, nv = nv'; end
sal_bg = double(ncread(f_for, 'salinity')); % [node, siglay, time]

% Read FVCOM-Lag particle trajectories
t   = double(ncread(f_lag, 'time'));        % days (5..20)
px  = double(ncread(f_lag, 'x')) / 1e3;     % km
py  = double(ncread(f_lag, 'y')) / 1e3;     % km
pu  = double(ncread(f_lag, 'u'));           % m/s
pv  = double(ncread(f_lag, 'v'));           % m/s
ps  = double(ncread(f_lag, 'salinity'));    % PSU
[nlag, ~] = size(px);

% Along-transect transport metrics
y0_km    = py(:, 1);
net_km   = hypot(px(:, end) - px(:, 1), py(:, end) - py(:, 1));
spd_mean = mean(hypot(pu, pv), 2);
spd_max  = max(hypot(pu, pv), [], 2);

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [40 40 1480 800]);
tl  = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% --- Panel (a): Full Basin Surface Salinity & 20 Particle Trajectories ---
ax1 = nexttile(tl, 1, [1 2]);
hold(ax1, 'on');
s_end = sal_bg(:, 1, end);
patch(ax1, 'Faces', nv, 'Vertices', [gx, gy], 'FaceVertexCData', s_end, ...
    'FaceColor', 'interp', 'EdgeColor', 'none');
colormap(ax1, parula(256));
clim(ax1, [15 30]);
cb1 = colorbar(ax1, 'eastoutside');
cb1.Label.String = 'Surface Salinity at Day 20 (PSU)';
cb1.FontSize = 10;

plot(ax1, [0 800], [0 0], '-', 'Color', [0.15 0.15 0.15], 'LineWidth', 2.2);
plot(ax1, [0 0], [0 400], '-', 'Color', [0.15 0.15 0.15], 'LineWidth', 2.0);
h_obc = plot(ax1, [800 800], [0 400], '--', 'Color', [0.88 0.18 0.15], 'LineWidth', 2.2);
h_riv = plot(ax1, 200, 0, 'p', 'MarkerSize', 13, 'MarkerFaceColor', [0.0 0.85 1.0], ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1.1);

cols = turbo(nlag);
for i = 1:nlag
    plot(ax1, px(i,:), py(i,:), '-', 'Color', [1 1 1 0.85], 'LineWidth', 2.4);
    plot(ax1, px(i,:), py(i,:), '-', 'Color', cols(i,:), 'LineWidth', 1.5);
end
h_st  = plot(ax1, px(:,1), py(:,1), 'o', 'MarkerSize', 4.8, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k');
h_end = plot(ax1, px(:,end), py(:,end), '^', 'MarkerSize', 6.0, 'MarkerFaceColor', [0.90 0.15 0.10], 'MarkerEdgeColor', 'k');

for k = [1 5 10 15 20]
    if k <= nlag
        text(ax1, px(k,1) - 10, py(k,1), sprintf('#%d', k), 'FontSize', 8.3, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'right', 'Color', 'k', 'BackgroundColor', [1 1 1 0.78], 'Margin', 0.8);
    end
end

axis(ax1, 'equal'); xlim(ax1, [0 808]); ylim(ax1, [-10 210]);
xlabel(ax1, 'x (km)', 'FontSize', 10.5);
ylabel(ax1, 'y (km)', 'FontSize', 10.5);
title(ax1, '(a) Surface Salinity (Day 20) & 20 Particle Trajectories (Day 5 \rightarrow Day 20)', ...
    'FontSize', 12, 'FontWeight', 'bold');
legend(ax1, [h_riv h_st h_end h_obc], { ...
    'River inflow (x = 200 km, y = 0)', ...
    'Release transect (Day 5, y_0 = 5–100 km)', ...
    'Final position (Day 20)', ...
    'Eastern open boundary (x = 800 km)'}, ...
    'Location', 'northeast', 'FontSize', 9);
grid(ax1, 'on'); box(ax1, 'on'); set(ax1, 'Layer', 'top', 'FontSize', 9.5);

% --- Panel (b): Along-Track Salinity Evolution ---
ax2 = nexttile(tl, 3);
hold(ax2, 'on');
sel = [1 2 3 5 8 12 20];
sel = sel(sel <= nlag);
leg_s = cell(numel(sel), 1);
for j = 1:numel(sel)
    k = sel(j);
    plot(ax2, t, ps(k,:), '-', 'Color', cols(k,:), 'LineWidth', 1.9);
    leg_s{j} = sprintf('#%d (y_0 = %d km)', k, round(y0_km(k)));
end
xlim(ax2, [t(1) t(end)]); ylim(ax2, [0 31.5]);
xlabel(ax2, 'Model Time (days)', 'FontSize', 10);
ylabel(ax2, 'Interpolated Salinity (PSU)', 'FontSize', 10);
title(ax2, '(b) Salinity Along Selected Trajectories (out\_salinity = .true.)', ...
    'FontSize', 11.5, 'FontWeight', 'bold');
legend(ax2, leg_s, 'Location', 'southeast', 'NumColumns', 2, 'FontSize', 8.5);
grid(ax2, 'on'); box(ax2, 'on'); set(ax2, 'FontSize', 9.5);

% --- Panel (c): Coastal-Jet Transport vs Release Offshore Distance ---
ax3 = nexttile(tl, 4);
hold(ax3, 'on');
yyaxis(ax3, 'left');
hb = bar(ax3, y0_km, net_km, 0.72, 'FaceColor', [0.22 0.55 0.78], 'EdgeColor', 'none', 'FaceAlpha', 0.82);
ylabel(ax3, '15-Day Net Displacement (km)', 'FontSize', 10);
ylim(ax3, [0 390]);
ax3.YColor = [0.10 0.38 0.62];

yyaxis(ax3, 'right');
hp1 = plot(ax3, y0_km, spd_mean, '-o', 'Color', [0.85 0.22 0.14], 'LineWidth', 1.7, ...
    'MarkerSize', 4.5, 'MarkerFaceColor', [0.85 0.22 0.14]);
hp2 = plot(ax3, y0_km, spd_max,  '--s', 'Color', [0.55 0.12 0.48], 'LineWidth', 1.3, ...
    'MarkerSize', 3.8, 'MarkerFaceColor', 'w');
ylabel(ax3, 'Horizontal Speed Along Track (m/s)', 'FontSize', 10);
ylim(ax3, [0 0.78]);
ax3.YColor = [0.75 0.16 0.12];

xlim(ax3, [0 105]);
xlabel(ax3, 'Initial Offshore Distance from River Mouth, y_0 (km)', 'FontSize', 10);
title(ax3, '(c) Plume Coastal-Jet Transport vs. Release Position', ...
    'FontSize', 11.5, 'FontWeight', 'bold');
legend(ax3, [hb hp1 hp2], {'Net displacement (km)', 'Mean speed (m/s)', 'Peak speed (m/s)'}, ...
    'Location', 'northeast', 'FontSize', 8.5);
grid(ax3, 'on'); box(ax3, 'on'); set(ax3, 'FontSize', 9.5);

sgtitle(tl, 'FVCOM-Lag River-Plume Example — 15-Day Tracking (Cartesian, OBC & Salinity Enabled)', ...
    'FontSize', 13, 'FontWeight', 'bold');

exportgraphics(fig, out_png, 'Resolution', 200);
fprintf('Saved %s\n', out_png);
