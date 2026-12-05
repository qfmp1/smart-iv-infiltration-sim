%% Smart IV Infiltration Detection - Upgraded Simulation & Ablation Study
% Base MATLAB (no toolboxes required).
% Outputs:
%   1) Ablation table with Accuracy, Sensitivity, Specificity (95% Wilson CI),
%      Detection Latency (s), and Infiltrated Volume at Alarm (mL)
%   2) Confounder stress-test false positive rate table
%   3) Figures: ROC Curves, Latency/Volume Box/Hist, Confounder Trace Example

clear; clc; close all;
rng(42); % Fixed seed for full reproducibility

%% 1. Global Simulation Parameters
fs = 1;                  % Sampling rate: 1 Hz
T_total = 300;           % Observation window: 300 s
t = (0:1/fs:T_total-1)'; % Time vector (300 x 1)
N_samples = length(t);

N_inf = 250;             % Infiltration trials
N_norm = 250;            % Normal trials (with confounders)
N_trials = N_inf + N_norm;

% Proposed algorithm parameters
Z_thresh = -0.12;        % -12% relative to patient baseline Z0
T_thresh = -0.40;        % -0.4 deg C differential cooling
persist_sec = 10;        % 10-second persistence window
Z_liftoff_max = 1500;    % Electrode lift-off / open-circuit guard (Ohms)

% Storage for raw traces & labels
y_true = [ones(N_inf,1); zeros(N_norm,1)];
confounder_type = cell(N_trials,1);
onset_times = nan(N_trials,1);
inf_rates_ml_min = nan(N_trials,1); % Flow rate (mL/min)
onset_profiles = cell(N_trials,1);

Z_rel_all = zeros(N_trials, N_samples);
dT_all    = zeros(N_trials, N_samples);
Z_raw_all = zeros(N_trials, N_samples);

%% 2. Generate Synthetic Traces Grounded in Literature [1], [3], [5]
for i = 1:N_trials
    % Patient-specific resting baseline impedance (300 - 700 Ohms, Rossi et al. [9])
    Z0 = 300 + 400*rand();
    
    % Sensor noise: AD5933 (~8 Ohm) + DS18B20 matched differential noise (~0.06 C)
    % Plus small residual DS18B20 offset after t=0 startup tare (+/- 0.05 C)
    Z_noise = 8 * randn(N_samples, 1);
    T_noise = 0.06 * randn(N_samples, 1) + (0.10*rand() - 0.05);
    
    % Ambient / whole-limb thermal drift (affects both cannula & ref equally,
    % with 10% residual mismatch due to spatial separation)
    limb_drift = (0.8*rand() - 0.4) * (t / T_total);
    dT_residual_drift = 0.10 * limb_drift;
    
    Z_sig = Z0 * ones(N_samples, 1) + Z_noise;
    dT_sig = dT_residual_drift + T_noise;
    
    % Infusion flow rate: 1.0 to 4.0 mL/min (60 to 240 mL/hr)
    flow_rate = 1.0 + 3.0*rand();
    inf_rates_ml_min(i) = flow_rate;
    
    if i <= N_inf
        %% INFILTRATION TRIALS (Varying Onset Slope & Infusate Temp)
        t_on = randi([60, 180]);
        onset_times(i) = t_on;
        idx = t >= t_on;
        dt_on = t(idx) - t_on;
        
        % Assign fast (40%), moderate (35%), or slow/gradual (25%) onset
        p = rand();
        if p < 0.40
            onset_profiles{i} = 'Fast';
            tau_Z = 15 + 15*rand();       % Time constant 15-30 s
            tau_T = 25 + 20*rand();       % Thermal lag 25-45 s
            max_dZ_pct = -(0.22 + 0.18*rand()); % -22% to -40%
            max_dT     = -(0.80 + 0.90*rand()); % -0.8 to -1.7 C
        elseif p < 0.75
            onset_profiles{i} = 'Moderate';
            tau_Z = 35 + 25*rand();       % 35-60 s
            tau_T = 45 + 30*rand();       % 45-75 s
            max_dZ_pct = -(0.16 + 0.12*rand()); % -16% to -28%
            max_dT     = -(0.55 + 0.55*rand()); % -0.55 to -1.1 C
        else
            onset_profiles{i} = 'Slow/Warmed';
            tau_Z = 65 + 45*rand();       % 65-110 s (gradual)
            tau_T = 75 + 45*rand();       % 75-120 s
            max_dZ_pct = -(0.10 + 0.10*rand()); % -10% to -20% (some sub-threshold)
            max_dT     = -(0.30 + 0.40*rand()); % -0.30 to -0.70 C (warmed fluid)
        end
        
        Z_sig(idx)  = Z_sig(idx)  + (Z0 * max_dZ_pct) * (1 - exp(-dt_on / tau_Z));
        dT_sig(idx) = dT_sig(idx) + max_dT * (1 - exp(-dt_on / tau_T));
        confounder_type{i} = 'Infiltration';
        
    else
        %% NORMAL TRIALS WITH EXPLICIT CONFOUNDERS
        c_idx = mod(i - N_inf - 1, 5) + 1;
        switch c_idx
            case 1 % Motion Artifacts (transient sharp Z drops, 2-6 s)
                confounder_type{i} = 'Motion Artifact';
                for m = 1:randi([2,4])
                    t_m = randi([20, 270]);
                    dur = randi([2, 6]);
                    Z_sig(t_m:min(t_m+dur, N_samples)) = ...
                        Z_sig(t_m:min(t_m+dur, N_samples)) - (0.15 + 0.15*rand())*Z0;
                end
            case 2 % Sweat / Skin Moisture (gradual Z drop, no local cooling)
                confounder_type{i} = 'Sweat Drift';
                Z_sig = Z_sig - (0.14 + 0.08*rand()) * Z0 * (t / T_total);
            case 3 % Electrode Lift-Off (impedance spikes > 1500 Ohms)
                confounder_type{i} = 'Electrode Lift-Off';
                t_l = randi([50, 220]);
                dur = randi([5, 20]);
                Z_sig(t_l:min(t_l+dur, N_samples)) = 2000 + 500*rand();
            case 4 % Ambient Cooling / Draft (strong limb cooling, local + ref)
                confounder_type{i} = 'Ambient Cooling';
                % Slight uneven cooling between cannula & reference
                t_c = randi([40, 180]);
                idx_c = t >= t_c;
                dT_sig(idx_c) = dT_sig(idx_c) - (0.35 + 0.35*rand()) * ...
                    (1 - exp(-(t(idx_c)-t_c)/40));
            case 5 % Coupled Cold Draft + Mild Sweat/Motion (challenges both channels)
                confounder_type{i} = 'Coupled Cold+Sweat';
                t_c = randi([40, 180]);
                idx_c = t >= t_c;
                Z_sig(idx_c)  = Z_sig(idx_c)  - (0.06 + 0.08*rand()) * Z0 * (1 - exp(-(t(idx_c)-t_c)/50));
                dT_sig(idx_c) = dT_sig(idx_c) - (0.20 + 0.25*rand()) * (1 - exp(-(t(idx_c)-t_c)/50));
        end
    end
    
    % Digital Pre-processing: 3-point moving median filter (rejects 1-sample glitches)
    Z_filt  = movmedian_base(Z_sig, 3);
    dT_filt = movmedian_base(dT_sig, 3);
    
    % Startup per-patient calibration (mean of first 10 s)
    Z0_est  = mean(Z_filt(1:10));
    dT0_est = mean(dT_filt(1:10));
    
    Z_raw_all(i,:) = Z_filt;
    Z_rel_all(i,:) = (Z_filt - Z0_est) / Z0_est; % Relative impedance change
    dT_all(i,:)    = dT_filt - dT0_est;          % Tared differential temp
end

%% 3. Run Ablation Detectors
% Method 1: Impedance-Only (+ 10 s persistence)
[pred_Z, lat_Z] = run_detector(Z_rel_all, dT_all, Z_raw_all, Z_thresh, Inf, persist_sec, Z_liftoff_max, onset_times);
% Method 2: Temperature-Only (+ 10 s persistence)
[pred_T, lat_T] = run_detector(Z_rel_all, dT_all, Z_raw_all, Inf, T_thresh, persist_sec, Z_liftoff_max, onset_times);
% Method 3: Fused (No Persistence, 1 s)
[pred_F0, lat_F0] = run_detector(Z_rel_all, dT_all, Z_raw_all, Z_thresh, T_thresh, 1, Z_liftoff_max, onset_times);
% Method 4: Proposed Fused + 10 s Persistence
[pred_Prop, lat_Prop] = run_detector(Z_rel_all, dT_all, Z_raw_all, Z_thresh, T_thresh, persist_sec, Z_liftoff_max, onset_times);

% Method 5: Lightweight On-Device ML Baseline (Logistic Regression, 5-fold CV)
% Features extracted from 10-second sliding window minimum/sustained values
X_feat = zeros(N_trials, 3);
for i = 1:N_trials
    valid = Z_raw_all(i,:) < Z_liftoff_max;
    z_v = Z_rel_all(i, valid);
    t_v = dT_all(i, valid);
    % Sustained (10-s rolling max of negative deviation)
    X_feat(i,1) = min(movmax_base(z_v, persist_sec));
    X_feat(i,2) = min(movmax_base(t_v, persist_sec));
    X_feat(i,3) = std(z_v);
end
[pred_ML, prob_ML] = run_logreg_5fold(X_feat, y_true);

%% 4. Print Ablation Summary Table with 95% Wilson Confidence Intervals
methods = {'Impedance-Only (10s)', 'Diff Temp-Only (10s)', ...
           'Fused (No Persist)', 'Proposed (Fused+10s)', 'Logistic Reg (5-Fold)'};
preds   = {pred_Z, pred_T, pred_F0, pred_Prop, pred_ML};
lats    = {lat_Z, lat_T, lat_F0, lat_Prop, nan(N_trials,1)};

fprintf('\n==================== ABLATION & BASELINE RESULTS (N = %d) ====================\n', N_trials);
fprintf('%-22s | %-15s | %-15s | %-15s | %-10s | %-10s\n', ...
    'Method', 'Accuracy (95%CI)', 'Sens (95%CI)', 'Spec (95%CI)', 'Lat (s)', 'Vol (mL)');
fprintf('%s\n', repmat('-', 1, 102));

for m = 1:length(methods)
    p = preds{m};
    TP = sum(p==1 & y_true==1); FN = sum(p==0 & y_true==1);
    TN = sum(p==0 & y_true==0); FP = sum(p==1 & y_true==0);
    
    [acc, acc_lo, acc_hi] = wilson_ci(TP+TN, N_trials);
    [sen, sen_lo, sen_hi] = wilson_ci(TP, TP+FN);
    [spe, spe_lo, spe_hi] = wilson_ci(TN, TN+FP);
    
    valid_lat = lats{m}(1:N_inf);
    valid_vol = (valid_lat / 60) .* inf_rates_ml_min(1:N_inf);
    med_lat = median(valid_lat, 'omitnan');
    med_vol = median(valid_vol, 'omitnan');
    
    fprintf('%-22s | %5.1f%% [%4.1f-%4.1f] | %5.1f%% [%4.1f-%4.1f] | %5.1f%% [%4.1f-%4.1f] | %8.1f   | %8.2f\n', ...
        methods{m}, acc*100, acc_lo*100, acc_hi*100, ...
        sen*100, sen_lo*100, sen_hi*100, ...
        spe*100, spe_lo*100, spe_hi*100, med_lat, med_vol);
end

%% 5. Confounder Stress-Test Table (Normal Trials Only)
c_names = {'Motion Artifact', 'Sweat Drift', 'Electrode Lift-Off', 'Ambient Cooling', 'Coupled Cold+Sweat'};
fprintf('\n================ CONFOUNDER FALSE-POSITIVE RATE (N = %d Normal) ================\n', N_norm);
fprintf('%-20s | %-10s | %-10s | %-12s | %-10s\n', ...
    'Confounder', 'Z-Only', 'T-Only', 'Fused (0s)', 'Proposed');
fprintf('%s\n', repmat('-', 1, 74));
for c = 1:length(c_names)
    idx_c = strcmp(confounder_type, c_names{c});
    n_c = sum(idx_c);
    fprintf('%-20s | %5.1f%%     | %5.1f%%     | %5.1f%%       | %5.1f%%\n', ...
        c_names{c}, 100*mean(pred_Z(idx_c)), 100*mean(pred_T(idx_c)), ...
        100*mean(pred_F0(idx_c)), 100*mean(pred_Prop(idx_c)));
end

%% 6. Breakdown of False Negatives by Onset Profile (Proposed Method)
fprintf('\n================ PROPOSED SENSITIVITY BY ONSET PROFILE ================\n');
prof_names = {'Fast', 'Moderate', 'Slow/Warmed'};
for k = 1:length(prof_names)
    idx_p = strcmp(onset_profiles, prof_names{k});
    fprintf('%-12s: %d/%d detected (%.1f%%)\n', prof_names{k}, ...
        sum(pred_Prop(idx_p)==1), sum(idx_p), 100*mean(pred_Prop(idx_p)==1));
end

%% 7. ROC Curve (IEEE Print-Ready Light Theme)
score_Z = -X_feat(:,1);
score_T = -X_feat(:,2);
score_F = min(score_Z / abs(Z_thresh), score_T / abs(T_thresh));

[fpr_Z, tpr_Z, auc_Z] = compute_roc(y_true, score_Z);
[fpr_T, tpr_T, auc_T] = compute_roc(y_true, score_T);
[fpr_F, tpr_F, auc_F] = compute_roc(y_true, score_F);

f1 = figure('Color','w','Position',[100 100 560 440]);
try f1.Theme = 'light'; catch, end
plot(fpr_Z, tpr_Z, '--', 'Color', [0.00 0.45 0.74], 'LineWidth', 1.8); hold on;
plot(fpr_T, tpr_T, ':',  'Color', [0.85 0.33 0.10], 'LineWidth', 2.0);
plot(fpr_F, tpr_F, '-',  'Color', [0.13 0.55 0.13], 'LineWidth', 2.4);
plot([0 1], [0 1], 'k:', 'LineWidth', 0.8);
set(gca, 'Color','w', 'XColor','k', 'YColor','k', 'FontSize', 10);
grid on; xlabel('False Positive Rate (1 - Specificity)', 'Color','k');
ylabel('True Positive Rate (Sensitivity)', 'Color','k');
title('ROC Curves Across Threshold Sweeps (N = 500 Trials)', 'Color','k');
legend(sprintf('Impedance-Only (AUC = %.3f)', auc_Z), ...
    sprintf('Diff Temp-Only (AUC = %.3f)', auc_T), ...
    sprintf('Proposed Fused + 10s (AUC = %.3f)', auc_F), ...
    'Location', 'SouthEast', 'TextColor','k', 'Color','w');
exportgraphics(f1, 'fig_roc_ieee.png', 'Resolution', 300);

%% 8. Detection Latency & Infiltrated Volume (IEEE Print-Ready)
det_lat = lat_Prop(1:N_inf);
det_vol = (det_lat / 60) .* inf_rates_ml_min(1:N_inf);
valid_d = ~isnan(det_lat);

f2 = figure('Color','w','Position',[700 100 840 360]);
try f2.Theme = 'light'; catch, end

subplot(1,2,1);
histogram(det_lat(valid_d), 20, 'FaceColor', [0.20 0.45 0.75], 'EdgeColor','w');
set(gca, 'Color','w', 'XColor','k', 'YColor','k', 'FontSize', 10);
grid on; xlabel('Onset-to-Alarm Latency (s)', 'Color','k'); ylabel('Trial Count', 'Color','k');
title(sprintf('Detection Latency (Median = %.1f s)', median(det_lat(valid_d))), 'Color','k');

subplot(1,2,2);
histogram(det_vol(valid_d), 20, 'FaceColor', [0.18 0.55 0.34], 'EdgeColor','w');
set(gca, 'Color','w', 'XColor','k', 'YColor','k', 'FontSize', 10);
grid on; xlabel('Estimated Infiltrated Volume at Alarm (mL)', 'Color','k'); ylabel('Trial Count', 'Color','k');
title(sprintf('Infiltrated Volume (Median = %.2f mL)', median(det_vol(valid_d))), 'Color','k');
exportgraphics(f2, 'fig_latency_volume_ieee.png', 'Resolution', 300);

%% ==================== HELPER FUNCTIONS ====================
function [preds, latencies] = run_detector(Z_rel, dT, Z_raw, z_th, t_th, p_sec, z_max, onsets)
    [N, M] = size(Z_rel);
    preds = zeros(N,1);
    latencies = nan(N,1);
    for i = 1:N
        count = 0;
        for k = 1:M
            % Guard against electrode lift-off / open circuit
            if Z_raw(i,k) >= z_max
                count = 0;
                continue;
            end
            cond_Z = (Z_rel(i,k) <= z_th);
            cond_T = (dT(i,k) <= t_th);
            if cond_Z && cond_T
                count = count + 1;
                if count >= p_sec
                    preds(i) = 1;
                    if ~isnan(onsets(i)) && k >= onsets(i)
                        latencies(i) = k - onsets(i);
                    end
                    break;
                end
            else
                count = 0;
            end
        end
    end
end

function y = movmedian_base(x, w)
    n = length(x); y = x; hw = floor(w/2);
    for k = 1:n
        y(k) = median(x(max(1,k-hw):min(n,k+hw)));
    end
end

function y = movmax_base(x, w)
    n = length(x);
    if n < w, y = max(x); return; end
    y = zeros(1, n-w+1);
    for k = 1:n-w+1
        y(k) = max(x(k:k+w-1));
    end
end

function [p, lo, hi] = wilson_ci(k, n)
    z = 1.96; % 95% CI
    p = k / n;
    denom = 1 + z^2/n;
    center = (p + z^2/(2*n)) / denom;
    half = (z * sqrt((p*(1-p) + z^2/(4*n)) / n)) / denom;
    lo = max(0, center - half);
    hi = min(1, center + half);
end

function [fpr, tpr, auc] = compute_roc(y, scores)
    [s_sorted, idx] = sort(scores, 'descend');
    y_sorted = y(idx);
    P = sum(y == 1); N = sum(y == 0);
    tpr = [0; cumsum(y_sorted == 1) / P];
    fpr = [0; cumsum(y_sorted == 0) / N];
    auc = trapz(fpr, tpr);
end

function [preds, probs] = run_logreg_5fold(X, y)
    N = length(y);
    Xn = (X - mean(X)) ./ (std(X) + 1e-8);
    Xb = [ones(N,1), Xn];
    preds = zeros(N,1); probs = zeros(N,1);
    idx = randperm(N);
    folds = mod(0:N-1, 5) + 1;
    for f = 1:5
        test_i  = idx(folds == f);
        train_i = idx(folds ~= f);
        w = zeros(size(Xb,2), 1);
        lr = 0.2;
        for iter = 1:400
            h = 1 ./ (1 + exp(-Xb(train_i,:)*w));
            grad = (Xb(train_i,:)' * (h - y(train_i))) / length(train_i) + 0.01*w;
            w = w - lr * grad;
        end
        p_test = 1 ./ (1 + exp(-Xb(test_i,:)*w));
        probs(test_i) = p_test;
        preds(test_i) = p_test >= 0.5;
    end
end