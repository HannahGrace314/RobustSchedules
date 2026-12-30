%% Death-volume distributions and survival under two death-volume sets
% Original Source: Anderson et al. (2026) - "Robust schedules of adoptive
% cell therapy in a virtual murine cohort of bladder cancer with
% experimental validation"
%
% Description: Plots kernel-density estimates of experimental tumor volume
% at death for experiment 1 (original schedules) and experiment 2 (new
% schedules). Then simulates the virtual cohort on the four experimentally
% tested new schedules and draws Kaplan-Meier curves comparing experimental
% survival with Monte Carlo samples of virtual mice (same n as each arm).
% Virtual death is the first ultrasound day at which total tumor reaches
% the mouse's personal death volume or the experimental endpoint volume.
% The virtual Kaplan-Meier comparison is repeated twice: once with death
% volumes sample from experiment 1's distribution and once with death 
% volumes from experiment 2's distribution.
%
% Uses: virtualcohort.mat, death_vols.mat, BladderData_NewSchedules_07.m,
% Figure_Aesthetics_03.m, BladderFunc_01.m, Evaluate_NumSim_01c.m, and
% KaplanMeier_07c.m
%
% OUTPUTS
%   death-volume density figure for the two experiments
%   Kaplan-Meier figure: experimental vs virtual mean ±1 SD and ±2 SD,
%   one row per death-volume experiment and one tile per tested schedule

% Load Virtual Cohort
load('virtualcohort.mat')
nVirtual = size(vc_param, 1);

% Load Death Volumes - from experiment 1 (prior data) and 2 (validation data)
load('death_vols.mat')
death_vols_virtual = [death_vols_virtual_exp1, death_vols_virtual_exp2];

% Aesthetics
Figure_Aesthetics_03
exp_color(1,:) = palette(end-1,:);
exp_color(2,:) = palette(3,:); 

% Data
use_endpt_vol = 2;
BladderData_NewSchedules_07
nCohorts = 4; % experimentally tested schedules (excludes digital twin)
nCohorts_plot = nCohorts;


%% ODE evaluation 

timerange = [6, 100];
numsim_times = timerange(1):0.1:timerange(2);

ODEFunc = @BladderFunc_01;
n = length(vc_param);

% cohort x cell type (C, T, M, total) x time x mouse
vc_numsim = nan(nCohorts + 1, 4, length(numsim_times), n);

for cohort = 1:nCohorts
    dose = [cohort_dose_ot1(cohort, :); cohort_dose_gem(cohort, :)];
    parfor mouse = 1:n
        pull_numsim = Evaluate_NumSim_01c(ODEFunc, vc_param(mouse, :), ...
            vc_initialcondition(mouse, :), timerange, dose, dose_times);
        vc_numsim(cohort, :, :, mouse) = [pull_numsim{1}, sum(pull_numsim{1}, 2)]';
    end
end


%% Summary Statistics of Virtual Cohort under Death Vols from Exp 1 or 2's Distribution

expcomp_vcnumsim = cell(2,1);

[~, idx] = ismember(Timedata, numsim_times);

for exp = 1:2
    expcomp_vcnumsim{exp} = squeeze(vc_numsim(:,4,idx,:)); % index 4 to grab total tumor size
    for mouse = 1:size(vc_numsim,4)
        grab_matrix = expcomp_vcnumsim{exp}(:,:,mouse);
        grab_matrix(grab_matrix>=min(death_vols_virtual(mouse,exp),endpoint_vol))=NaN; % death occurs if tumor surpasses personal death threshold or surpasses experiment endpoint volume (sac'd)
        expcomp_vcnumsim{exp}(:,:,mouse) = grab_matrix;
    end
end


%% Death Volume Distribution

figure
hold on

% Kernel density estimates
[f1, x1] = ksdensity(death_vols_exp1);
[f2, x2] = ksdensity(death_vols_exp2);

% Plot distributions
plot(x1, f1, 'LineWidth', 2,'Color', exp_color(1,:))
plot(x2, f2, 'LineWidth', 2, 'Color', exp_color(2,:))

% Remove y-axis numbers
yticks([])
set(gca,'FontSize', fs - 2)

% Axis limits
xlim([0 300])

% Axis labels and title
xlabel('Tumor Volume at Death', 'FontSize', fs)
ylabel('Probability Density', 'FontSize', fs)

title('Death Volume Distributions', 'FontSize', fs)

%title(["Death Volume", "Distributions"], 'FontSize', fs)

% Make axis tick labels larger
set(gcf,'Position', [1222, 510, 238, 356])

% Legend
lgd = legend('Original Exp Distribution', 'New Exp Distribution', 'Location', 'southoutside', 'FontSize', fs-1);
title(lgd, 'Death Volumes', 'FontSize',fs-1)

hold off

%% Kaplan-Meier: experimental vs Monte Carlo virtual samples

nRepeats = 1000;

figure
km_ev = tiledlayout(2, nCohorts_plot, 'TileSpacing', 'compact', 'Padding', 'compact');
for exp = 1:2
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
            [t_sim, cens_sim] = survival_times_from_volume(squeeze(expcomp_vcnumsim{exp}(c, :, idx)), Timedata); 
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
            exp_color(exp,:), 'FaceAlpha', 0.1, 'EdgeColor', 'none');
        fill(ax, [xVals; flipud(xVals)], ...
            100 * [min(meanKM + sdKM, 1); flipud(max(meanKM - sdKM, 0))], ...
            exp_color(exp,:), 'FaceAlpha', 0.25, 'EdgeColor', 'none');
        plot(ax, xVals, 100 * meanKM, '--', 'Color', exp_color(exp,:), 'LineWidth', 2);
        plot(ax, x_exp, 100 * y_exp, '-', 'Color', ec_color3, 'LineWidth', 2);
    
        ylim(ax, [0, 100])
        xlim(ax, [0, Timedata(end)])
        grid(ax, 'on')
        ax.FontSize = fs - 2;
        if exp == 1 
            title(ax, cohort_names{c}, 'FontSize', fs)
            if d == nCohorts_plot
                hShade2 = fill(ax, nan, nan, 'k', 'FaceAlpha', 0.1, 'EdgeColor', 'none');
                hShade = fill(ax, nan, nan, 'k', 'FaceAlpha', 0.25, 'EdgeColor', 'none');
                hSim = plot(ax, nan, nan, '--', 'Color', 'k', 'LineWidth', 2);
                hExp = plot(ax, nan, nan, '-', 'Color', 'k', 'LineWidth', 2);
                legend(ax, [hExp, hSim, hShade, hShade2], ...
                    {'Experimental', 'Virtual Mean', 'Virtual \pm1 SD', 'Virtual \pm2 SD'}, ...
                    'Location', 'eastoutside', 'FontSize', fs-1);
            end
        end
        if d > 1
            ax.YTickLabel = [];
        end
    end
end
xlabel(km_ev, 'Days', 'FontSize', fs)
ylabel(km_ev, '% Survival', 'FontSize', fs)
set(gcf, 'Position', [451 326 1045 464])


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
