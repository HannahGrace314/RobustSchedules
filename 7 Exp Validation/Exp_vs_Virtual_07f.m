%% Compare experimental ultrasound to virtual-cohort predictions
% Original Source: Anderson et al. (2026) - "Robust schedules of adoptive
% cell therapy in a virtual murine cohort of bladder cancer with
% experimental validation"
%
% Description: Overlays mean experimental tumor volume (± SEM) on virtual
% cohort means, plots experimental vs all-virtual Kaplan-Meier, and
% compares Kaplan-Meier curves to a Monte Carlo sample of virtual mice
% (same n as each experimental arm). Experimental death days come from
% BladderData_NewSchedules_07. Virtual death is the first NaN if the mouse
% was already censored (per ValidationStats_07e.m, first NaN is either when
% virtual mouse's surpasses their personal death threshold or surpasses
% endpoint_vol, showing mouse would've needed to be sac'd according to
% experimental protocol).
%
% Run VC_NumSim_07d.m then ValidationStats_07e.m first so pull_vcnumsim,
% Timedata, and endpoint_vol are in the workspace. 
%
% INPUTS
%   pull_vcnumsim - virtual total tumor at ultrasound days
%                   (cohort x time x virtual mouse), from ValidationStats_07e
%   BladderData_NewSchedules_07.m, Figure_Aesthetics_03.m, KaplanMeier_07c.m
%
% OUTPUTS
%   mean tumor-volume figure (experimental vs virtual), one tile per arm
%   within_sem - count of ultrasound days the virtual mean sits inside
%                the experimental SEM band (one value per cohort)
%   Kaplan-Meier figure: experimental (tile 1) vs all virtual mice (tile 2)
%   top_km_schedule - 3 x nTimes cell: Timedata, top virtual
%                     schedule name(s), top experimental schedule name(s)
%   worst_km_schedule - same layout for the lowest % survival
%   Kaplan-Meier figure with virtual mean ± 1 SD and ± 2 SD bands

if ~exist('pull_vcnumsim', 'var')
    error('Exp_vs_Virtual_07f:MissingVirtual', ...
        ['Run VC_NumSim_07d.m and ValidationStats_07e.m, or load vc_numsim_newschedules.mat,' ...
         'so pull_vcnumsim is in the workspace.']);
end


%% Data

% Experimental 
use_endpt_vol = 1; 
BladderData_NewSchedules_07

[nCohorts, ~, nMiceMax_exp] = size(exp_individual);
nVirtual = size(pull_vcnumsim, 3);

meanTumor = mean(exp_individual, 3, 'omitnan');
nMiceAtTime = sum(~isnan(exp_individual), 3);
semTumor = std(exp_individual, 0, 3, 'omitnan') ./ sqrt(nMiceAtTime);

% Virtual 
vc_at_endpt = pull_vcnumsim; 
vc_at_endpt(isnan(vc_at_endpt)) = endpoint_vol; % Keep dead virtual mice at endpoint as we do for experimental means
mean_vc = mean(vc_at_endpt, 3, 'omitnan');

% Aesthetics
Figure_Aesthetics_03
nCohorts_plot = nCohorts - 1; % removing digital twin cohort from plots

%% Mean tumor volume figure with SEM

within_sem = zeros(nCohorts_plot, 1);

figure
mtv_ev = tiledlayout(1, nCohorts_plot, 'TileSpacing', 'compact', 'Padding', 'compact');
for d = 1:nCohorts_plot
    c = cohort_order(d);
    ax = nexttile;
    hold(ax, 'on')

    errorbar(ax, Timedata, meanTumor(c, :), semTumor(c, :), '-o', ...
        'Color', ec_color2, 'LineWidth', lineWidth, ...
        'MarkerSize', markerSize, 'MarkerFaceColor', ec_color2);
    plot(ax, Timedata, mean_vc(c, :), '--', ...
        'Color', colors(c, :), 'LineWidth', lineWidth + 1.5);

    in_band = mean_vc(c, :) >= meanTumor(c, :) - semTumor(c, :) & ...
        mean_vc(c, :) <= meanTumor(c, :) + semTumor(c, :);
    within_sem(d) = nnz(in_band); % number of data points that have prediction within experimental sem

    ylim(ax, [0, endpoint_vol])
    xlim(ax, [0, Timedata(end)])
    grid(ax, 'on')
    ax.FontSize = fs - 2;
    title(ax, cohort_names{c}, 'FontSize', fs - 2)
    if d > 1
        ax.YTickLabel = [];
    end
    if d == nCohorts_plot
        h_exp = plot(ax, nan, nan, '-', 'Color', 'k', 'LineWidth', 2);
        h_sim = plot(ax, nan, nan, '--', 'Color', 'k', 'LineWidth', 2);
        legend(ax, [h_exp, h_sim], {'Experimental', 'Virtual'}, ...
            'FontSize', fs, 'Location', 'eastoutside');
    end
end
xlabel(mtv_ev, 'Days', 'FontSize', fs)
ylabel(mtv_ev, 'Mean Tumor Volume (mm^3)', 'FontSize', fs)
set(gcf, 'Position', [2366 92 1028 245])


%% Kaplan-Meier: experimental vs all virtual mice

x_exp_km = cell(nCohorts_plot, 1);
y_exp_km = cell(nCohorts_plot, 1);
x_vc_km = cell(nCohorts_plot, 1);
y_vc_km = cell(nCohorts_plot, 1);
for d = 1:nCohorts_plot
    c = cohort_order(d);
    keep = isfinite(km_day_all(c, :));
    [x_exp_km{d}, y_exp_km{d}] = KaplanMeier_07c( ...
        km_day_all(c, keep)', km_censored_all(c, keep)', Timedata(end));
    [t_sim, cens_sim] = survival_times_from_volume(squeeze(pull_vcnumsim(c, :, :)), Timedata);
    [x_vc_km{d}, y_vc_km{d}] = KaplanMeier_07c(t_sim, cens_sim, Timedata(end));
end

figure
km_all = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

ax = nexttile;
hold(ax, 'on')
for d = 1:nCohorts_plot
    c = cohort_order(d);
    plot(ax, x_exp_km{d}, 100 * y_exp_km{d}, '-', 'Color', colors(c, :), 'LineWidth', 2);
end
ylim(ax, [0, 100])
xlim(ax, [0, Timedata(end)])
grid(ax, 'on')
ax.FontSize = fs - 2;
title(ax, 'Experimental', 'FontSize', fs - 2)

ax = nexttile;
hold(ax, 'on')
legendHandles = gobjects(nCohorts_plot, 1);
for d = 1:nCohorts_plot
    c = cohort_order(d);
    plot(ax, x_vc_km{d}, 100 * y_vc_km{d}, '-', 'Color', colors(c, :), 'LineWidth', 2);
    legendHandles(d) = plot(ax, nan, nan, '-', 'Color', colors(c, :), 'LineWidth', 2);
end
ylim(ax, [0, 100])
xlim(ax, [0, Timedata(end)])
grid(ax, 'on')
ax.FontSize = fs - 2;
ax.YTickLabel = [];
title(ax, 'Virtual', 'FontSize', fs - 2)
legend(ax, legendHandles, cohort_names(cohort_order(1:nCohorts_plot)), ...
    'FontSize', fs, 'Location', 'eastoutside');

xlabel(km_all, 'Days', 'FontSize', fs)
ylabel(km_all, '% Survival', 'FontSize', fs)
set(gcf, 'Position', [2366 92 700 245])

%% Best and worst schedule by KM % survival from each Timedata until the next
% Row 1: Timedata (start of interval)
% Row 2: virtual schedule name(s)
% Row 3: experimental schedule name(s)
% Ties: all matching names, comma-separated, in cohort_order

cohort_abbrev = {'Original','10','1','5'};

nT = numel(Timedata);
sched_plot = cohort_abbrev(cohort_order(1:nCohorts_plot));
surv_exp = nan(nCohorts_plot, nT);
surv_vc = nan(nCohorts_plot, nT);
for d = 1:nCohorts_plot
    for k = 1:nT
        ie = find(x_exp_km{d} <= Timedata(k), 1, 'last');
        iv = find(x_vc_km{d} <= Timedata(k), 1, 'last');
        surv_exp(d, k) = y_exp_km{d}(ie);
        surv_vc(d, k) = y_vc_km{d}(iv);
    end
end

top_km_schedule = cell(3, nT);
worst_km_schedule = cell(3, nT);
for k = 1:nT
    top_km_schedule{1, k} = Timedata(k);
    worst_km_schedule{1, k} = Timedata(k);
    top_exp = sched_plot(surv_exp(:, k) >= max(surv_exp(:, k)) - 1e-12);
    top_vc = sched_plot(surv_vc(:, k) >= max(surv_vc(:, k)) - 1e-12);
    worst_exp = sched_plot(surv_exp(:, k) <= min(surv_exp(:, k)) + 1e-12);
    worst_vc = sched_plot(surv_vc(:, k) <= min(surv_vc(:, k)) + 1e-12);
    top_km_schedule{2, k} = strjoin(top_vc, ', ');
    top_km_schedule{3, k} = strjoin(top_exp, ', ');
    worst_km_schedule{2, k} = strjoin(worst_vc, ', ');
    worst_km_schedule{3, k} = strjoin(worst_exp, ', ');
end


%% Kaplan-Meier: experimental vs Monte Carlo virtual samples

nRepeats = 1000;

figure
km_ev = tiledlayout(1, nCohorts_plot, 'TileSpacing', 'compact', 'Padding', 'compact');
for d = 1:nCohorts_plot
    c = cohort_order(d);
    nSample = nmpc(c);
    ax = nexttile;
    hold(ax, 'on')

    keep = isfinite(km_day_all(c, :)); 
    [x_exp, y_exp] = KaplanMeier_07c(km_day_all(c, keep)', km_censored_all(c, keep)', Timedata(end)); 

    KM_virtual = zeros(numel(Timedata) + 1, nRepeats);
    for r = 1:nRepeats
        idx = randperm(nVirtual, nSample);
        [t_sim, cens_sim] = survival_times_from_volume(squeeze(pull_vcnumsim(c, :, idx)), Timedata); 
        [x_sim, y_sim] = KaplanMeier_07c(t_sim, cens_sim, Timedata(end));
        KM_virtual(1, r) = 1; % gives 100% survival at time 0 
        for k = 1:numel(Timedata)
            ind = find(x_sim <= Timedata(k), 1, 'last');
            KM_virtual(k + 1, r) = y_sim(ind);
        end
    end

    meanKM = mean(KM_virtual, 2);
    sdKM = std(KM_virtual, 0, 2);
    xVals = [0; Timedata]; % in case Timedata doesn't start with time 0

    fill(ax, [xVals; flipud(xVals)], ...
        100 * [min(meanKM + 2 * sdKM, 1); flipud(max(meanKM - 2 * sdKM, 0))], ...
        colors(c, :), 'FaceAlpha', 0.1, 'EdgeColor', 'none');
    fill(ax, [xVals; flipud(xVals)], ...
        100 * [min(meanKM + sdKM, 1); flipud(max(meanKM - sdKM, 0))], ...
        colors(c, :), 'FaceAlpha', 0.25, 'EdgeColor', 'none');
    plot(ax, xVals, 100 * meanKM, '--', 'Color', colors(c, :), 'LineWidth', 2);
    plot(ax, x_exp, 100 * y_exp, '-', 'Color', ec_color3, 'LineWidth', 2);

    ylim(ax, [0, 100])
    xlim(ax, [0, Timedata(end)])
    grid(ax, 'on')
    ax.FontSize = fs - 2;
    title(ax, cohort_names{c}, 'FontSize', fs - 2)
    if d > 1
        ax.YTickLabel = [];
    end
    if d == nCohorts_plot
        hShade2 = fill(ax, nan, nan, 'k', 'FaceAlpha', 0.1, 'EdgeColor', 'none');
        hShade = fill(ax, nan, nan, 'k', 'FaceAlpha', 0.25, 'EdgeColor', 'none');
        hSim = plot(ax, nan, nan, '--', 'Color', 'k', 'LineWidth', 2);
        hExp = plot(ax, nan, nan, '-', 'Color', 'k', 'LineWidth', 2);
        legend(ax, [hExp, hSim, hShade, hShade2], ...
            {'Experimental', 'Virtual Mean', 'Virtual \pm1 SD', 'Virtual \pm2 SD'}, ...
            'Location', 'eastoutside', 'FontSize', fs);
    end
end
xlabel(km_ev, 'Days', 'FontSize', fs)
ylabel(km_ev, '% Survival', 'FontSize', fs)
set(gcf, 'Position', [2366 92 1028 245])


function [death_time, censored] = survival_times_from_volume(vol, Timedata)
    % vol is time x mice. Death at first NaN; no event => censored at end.

    nMice = size(vol, 2);
    death_time = nan(nMice, 1);
    censored = ones(nMice, 1);
    for m = 1:nMice
        v = vol(:, m);
        i_nan = find(isnan(v), 1, 'first');
        if isempty(i_nan)
            death_time(m) = Timedata(end)+1;
            censored(m) = 1;
        else
            death_time(m) = Timedata(i_nan);
            censored(m) = 0;
        end
    end
    keep = isfinite(death_time);
    death_time = death_time(keep);
    censored = censored(keep);
end
