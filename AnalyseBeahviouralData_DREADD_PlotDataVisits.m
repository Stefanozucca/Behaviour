%% ========================================================================
%  STATISTICAL ANALYSIS & 4-PANEL PLOT FOR ZONE VISIT COUNTS
%  Requires outputs from EvaluateFrequency.m:
%  AllFreqUni_Zone_cum_M, AllFreqMul_Zone_cum_M,
%  AllFreqUni_Zone_cum_D, AllFreqMul_Zone_cum_D, TimeIntervals
%  ========================================================================

% 1. Extract dimensions, bin endpoint timestamps, and session-end visit counts
nMC   = size(AllFreqMul_Zone_cum_M, 1);
nDR   = size(AllFreqMul_Zone_cum_D, 1);
nBins = size(AllFreqMul_Zone_cum_M, 2);

% Each bin b in EvaluateFrequency spans [TimeIntervals(b), TimeIntervals(b+1))
binEndTimes = TimeIntervals(2:nBins+1);
endTimeLabel = binEndTimes(end); % Typically 600 s

% Cumulative difference in visits (Multimodal - Unimodal) per animal across bins
deltaVisits_M   = AllFreqMul_Zone_cum_M - AllFreqUni_Zone_cum_M;
deltaVisits_D   = AllFreqMul_Zone_cum_D - AllFreqUni_Zone_cum_D;
deltaVisits_All = [deltaVisits_M; deltaVisits_D];

% Final session endpoint (600 s) visit counts per animal
V_multi_mC = AllFreqMul_Zone_cum_M(:, end);
V_uni_mC   = AllFreqUni_Zone_cum_M(:, end);
V_multi_DR = AllFreqMul_Zone_cum_D(:, end);
V_uni_DR   = AllFreqUni_Zone_cum_D(:, end);

% Normalized Visit Preference Index & Total Visits at session endpoint
TotVis_mC = V_multi_mC + V_uni_mC;
TotVis_DR = V_multi_DR + V_uni_DR;

PI_vis_mC = (V_multi_mC - V_uni_mC) ./ max(TotVis_mC, eps);
PI_vis_DR = (V_multi_DR - V_uni_DR) ./ max(TotVis_DR, eps);
PI_vis_mC(TotVis_mC == 0) = 0;
PI_vis_DR(TotVis_DR == 0) = 0;

% 2. Run Repeated-Measures, Between-Group & Variance Statistics
Group = categorical([repmat({'mCherry'}, nMC, 1); repmat({'DREADD'}, nDR, 1)]);

% (A) Cumulative visit-difference trajectory RM ANOVA (Group x TimeBin)
T_trajV = array2table(deltaVisits_All, 'VariableNames', compose('Bin_%d', 1:nBins));
T_trajV.Group = Group;
rmTrajV  = fitrm(T_trajV, sprintf('Bin_1-Bin_%d ~ Group', nBins), ...
    'WithinDesign', table((1:nBins)', 'VariableNames', {'TimeBin'}));
ranTrajV = ranova(rmTrajV, 'WithinModel', 'TimeBin');
p_vtraj_grp  = ranTrajV.pValue(2);
p_vtraj_time = ranTrajV.pValue(4);
p_vtraj_int  = ranTrajV.pValue(5);

% Area Under the Curve (AUC) of cumulative visit difference
aucVis_mC = trapz(binEndTimes, deltaVisits_M, 2);
aucVis_DR = trapz(binEndTimes, deltaVisits_D, 2);
[~, p_auc_t] = ttest2(aucVis_mC, aucVis_DR, 'Vartype', 'unequal');
p_auc_u      = ranksum(aucVis_mC, aucVis_DR);

% (B) Endpoint 2x2 Mixed RM ANOVA (Group x Stimulus) on Visit Counts
T_endV = table(Group, [V_uni_mC; V_uni_DR], [V_multi_mC; V_multi_DR], ...
    'VariableNames', {'Group', 'Unimodal', 'Multimodal'});
rmEndV  = fitrm(T_endV, 'Unimodal-Multimodal ~ Group', ...
    'WithinDesign', table(categorical({'Unimodal'; 'Multimodal'}), 'VariableNames', {'Stimulus'}));
betEndV = anova(rmEndV);
ranEndV = ranova(rmEndV, 'WithinModel', 'Stimulus');
mcEndV  = multcompare(rmEndV, 'Stimulus', 'By', 'Group', 'ComparisonType', 'bonferroni');

F_v_grp  = betEndV.F(2);      p_v_grp  = betEndV.pValue(2);
F_v_stim = ranEndV.F(4);      p_v_stim = ranEndV.pValue(4);
F_v_int  = ranEndV.F(5);      p_v_int  = ranEndV.pValue(5);

p_vmc_bonf = mcEndV.pValue(strcmp(string(mcEndV.Group), 'mCherry') & strcmp(string(mcEndV.Stimulus_1), 'Multimodal'));
p_vdr_bonf = mcEndV.pValue(strcmp(string(mcEndV.Group), 'DREADD')  & strcmp(string(mcEndV.Stimulus_1), 'Multimodal'));

% Paired Wilcoxon signed-rank tests (appropriate for discrete counts)
w_vmc_pair = signrank(V_multi_mC, V_uni_mC);
w_vdr_pair = signrank(V_multi_DR, V_uni_DR);

% (C) Normalized Visit Preference Index (PI_visits) & Dispersion Tests
[~, p_vpi_mC0] = ttest(PI_vis_mC, 0);
w_vpi_mC0      = signrank(PI_vis_mC, 0);
[~, p_vpi_DR0] = ttest(PI_vis_DR, 0);
w_vpi_DR0      = signrank(PI_vis_DR, 0);

[~, p_vpi_t]   = ttest2(PI_vis_mC, PI_vis_DR);
[~, p_vpi_w]   = ttest2(PI_vis_mC, PI_vis_DR, 'Vartype', 'unequal');
p_vpi_u        = ranksum(PI_vis_mC, PI_vis_DR);

% Brown-Forsythe variance tests across groups
p_bf_vPI   = vartestn([PI_vis_mC; PI_vis_DR], Group, 'TestType', 'BrownForsythe', 'Display', 'off');
p_bf_vUni  = vartestn([V_uni_mC; V_uni_DR],   Group, 'TestType', 'BrownForsythe', 'Display', 'off');
p_bf_vMul  = vartestn([V_multi_mC; V_multi_DR], Group, 'TestType', 'BrownForsythe', 'Display', 'off');

% (D) Total Visits between groups
[~, p_totV_t] = ttest2(TotVis_mC, TotVis_DR);
p_totV_u      = ranksum(TotVis_mC, TotVis_DR);

% 3. Print Complete Statistical Summary to Command Window
fprintf('\n====================================================================\n');
fprintf('ZONE VISIT FREQUENCY STATISTICS (Endpoint = %g s)\n', endTimeLabel);
fprintf('====================================================================\n');
fprintf('[1] Cumulative Delta-Visits Trajectory RM-ANOVA:\n');
fprintf('    Group: F(1,%d)=%.3f, p=%.4f | Time: F(1,%d)=%.3f, p=%.4e | Group x Time: F(1,%d)=%.3f, p=%.4f\n', ...
    nMC+nDR-2, ranTrajV.F(2), p_vtraj_grp, nMC+nDR-2, ranTrajV.F(4), p_vtraj_time, nMC+nDR-2, ranTrajV.F(5), p_vtraj_int);
fprintf('    Cumulative Curve AUC: Welch t-test p=%.4f | Mann-Whitney U p=%.4f\n', p_auc_t, p_auc_u);

fprintf('\n[2] Endpoint 2x2 RM-ANOVA (Group x Stimulus) on Visit Counts:\n');
fprintf('    Group (Total Visits): F(1,%d)=%.3f, p=%.4f\n', nMC+nDR-2, F_v_grp, p_v_grp);
fprintf('    Stimulus (Multi vs Uni): F(1,%d)=%.3f, p=%.4f\n', nMC+nDR-2, F_v_stim, p_v_stim);
fprintf('    Group x Stimulus Interaction: F(1,%d)=%.3f, p=%.4f\n', nMC+nDR-2, F_v_int, p_v_int);
fprintf('    mCherry Multi vs Uni: %.1f +/- %.1f vs %.1f +/- %.1f (Bonferroni p=%.4f | Wilcoxon p=%.4f)\n', ...
    mean(V_multi_mC), std(V_multi_mC)/sqrt(nMC), mean(V_uni_mC), std(V_uni_mC)/sqrt(nMC), p_vmc_bonf, w_vmc_pair);
fprintf('    DREADD  Multi vs Uni: %.1f +/- %.1f vs %.1f +/- %.1f (Bonferroni p=%.4f | Wilcoxon p=%.4f)\n', ...
    mean(V_multi_DR), std(V_multi_DR)/sqrt(nDR), mean(V_uni_DR), std(V_uni_DR)/sqrt(nDR), p_vdr_bonf, w_vdr_pair);

fprintf('\n[3] Visit Preference Index (PI_visits) & Brown-Forsythe Dispersion:\n');
fprintf('    mCherry PI_visits: %.3f +/- %.3f (vs 0: t-test p=%.4f, signrank p=%.4f)\n', ...
    mean(PI_vis_mC), std(PI_vis_mC)/sqrt(nMC), p_vpi_mC0, w_vpi_mC0);
fprintf('    DREADD  PI_visits: %.3f +/- %.3f (vs 0: t-test p=%.4f, signrank p=%.4f)\n', ...
    mean(PI_vis_DR), std(PI_vis_DR)/sqrt(nDR), p_vpi_DR0, w_vpi_DR0);
fprintf('    Between-Group PI_visits: Student t p=%.4f | Welch t p=%.4f | Mann-Whitney U p=%.4f\n', ...
    p_vpi_t, p_vpi_w, p_vpi_u);
fprintf('    Brown-Forsythe Variance: PI_visits p=%.4f | Unimodal visits p=%.4f | Multimodal visits p=%.4f\n', ...
    p_bf_vPI, p_bf_vUni, p_bf_vMul);

fprintf('\n[4] Total Zone Visits (Multi + Uni):\n');
fprintf('    mCherry: %.1f +/- %.1f | DREADD: %.1f +/- %.1f (t-test p=%.4f | Mann-Whitney U p=%.4f)\n', ...
    mean(TotVis_mC), std(TotVis_mC)/sqrt(nMC), mean(TotVis_DR), std(TotVis_DR)/sqrt(nDR), p_totV_t, p_totV_u);

% Optional check at 300 s (5 min) if present in binEndTimes
idx300 = find(binEndTimes == 300, 1);
if ~isempty(idx300)
    pi300_mC = (AllFreqMul_Zone_cum_M(:,idx300) - AllFreqUni_Zone_cum_M(:,idx300)) ./ ...
               max(AllFreqMul_Zone_cum_M(:,idx300) + AllFreqUni_Zone_cum_M(:,idx300), eps);
    pi300_DR = (AllFreqMul_Zone_cum_D(:,idx300) - AllFreqUni_Zone_cum_D(:,idx300)) ./ ...
               max(AllFreqMul_Zone_cum_D(:,idx300) + AllFreqUni_Zone_cum_D(:,idx300), eps);
    [~, p300_w] = ttest2(pi300_mC, pi300_DR, 'Vartype', 'unequal');
    p300_u      = ranksum(pi300_mC, pi300_DR);
    fprintf('\n[5] Mid-Session (300 s / 5 min) Visit PI Check:\n');
    fprintf('    mCherry PI_300s = %.3f +/- %.3f | DREADD PI_300s = %.3f +/- %.3f (Welch p=%.4f | U p=%.4f)\n', ...
        mean(pi300_mC), std(pi300_mC)/sqrt(nMC), mean(pi300_DR), std(pi300_DR)/sqrt(nDR), p300_w, p300_u);
end
fprintf('====================================================================\n\n');

% 4. Build 4-Panel Publication Figure for Zone Visits
colMC = [0.22, 0.34, 0.54]; % Slate blue for mCherry controls
colDR = [0.80, 0.26, 0.24]; % Crimson red for DREADD

figV = figure('Color', 'w', 'Position', [100, 100, 1480, 390], ...
    'Name', 'ILA DREADD Zone Visit Frequency Summary');

% --- PANEL A: Cumulative Visit Difference Trajectory ---
subplot(1, 4, 1); hold on;
plot(binEndTimes, deltaVisits_M', '-', 'Color', [colMC, 0.22], 'LineWidth', 0.9, 'HandleVisibility', 'off');
plot(binEndTimes, deltaVisits_D', '-', 'Color', [colDR, 0.22], 'LineWidth', 0.9, 'HandleVisibility', 'off');

hMC = plotShadedSEM(binEndTimes, deltaVisits_M, colMC, sprintf('mCherry (n=%d)', nMC));
hDR = plotShadedSEM(binEndTimes, deltaVisits_D, colDR, sprintf('DREADD (n=%d)', nDR));
yline(0, 'k--', 'LineWidth', 1.0, 'HandleVisibility', 'off');

xlabel('Session Time (s)', 'FontWeight', 'bold');
ylabel('Cumulative \DeltaVisits (Multi - Uni)', 'FontWeight', 'bold');
title('A. Cumulative Visit Trajectory', 'FontSize', 11);
legend([hMC, hDR], 'Location', 'northwest', 'Box', 'off', 'FontSize', 9);
text(0.04, 0.08, sprintf('RM-ANOVA:\nGroup p = %.3f | Time p = %.1e\nGroup\\timesTime p = %.3f', ...
    p_vtraj_grp, p_vtraj_time, p_vtraj_int), 'Units', 'normalized', 'FontSize', 8, ...
    'BackgroundColor', [1 1 1 0.8], 'EdgeColor', [0.85 0.85 0.85]);
xlim([min(binEndTimes), max(binEndTimes)]);
set(gca, 'TickDir', 'out', 'Box', 'off', 'FontSize', 9.5);

% --- PANEL B: Endpoint Visit Counts (Group x Stimulus Interaction) ---
subplot(1, 4, 2); hold on;
for i = 1:nMC
    plot([1, 2], [V_uni_mC(i), V_multi_mC(i)], '-', 'Color', [colMC, 0.35], 'LineWidth', 1.0);
end
for i = 1:nDR
    plot([3.2, 4.2], [V_uni_DR(i), V_multi_DR(i)], '-', 'Color', [colDR, 0.35], 'LineWidth', 1.0);
end

scatter(ones(nMC, 1),     V_uni_mC,   28, colMC, 'filled', 'MarkerFaceAlpha', 0.75);
scatter(2*ones(nMC, 1),   V_multi_mC, 28, colMC, 'filled', 'MarkerFaceAlpha', 0.75);
scatter(3.2*ones(nDR, 1), V_uni_DR,   28, colDR, 'filled', 'MarkerFaceAlpha', 0.75);
scatter(4.2*ones(nDR, 1), V_multi_DR, 28, colDR, 'filled', 'MarkerFaceAlpha', 0.75);

errorbar([0.82, 2.18], [mean(V_uni_mC), mean(V_multi_mC)], ...
    [std(V_uni_mC)/sqrt(nMC), std(V_multi_mC)/sqrt(nMC)], 'o-', ...
    'Color', colMC*0.7, 'MarkerFaceColor', colMC, 'LineWidth', 1.8, 'CapSize', 5);
errorbar([3.02, 4.38], [mean(V_uni_DR), mean(V_multi_DR)], ...
    [std(V_uni_DR)/sqrt(nDR), std(V_multi_DR)/sqrt(nDR)], 'o-', ...
    'Color', colDR*0.7, 'MarkerFaceColor', colDR, 'LineWidth', 1.8, 'CapSize', 5);

yMaxB = max([V_uni_mC; V_multi_mC; V_uni_DR; V_multi_DR]) * 1.20;
ylim([0, max(yMaxB, 5)]);
addSigBracket(1, 2, yMaxB*0.86, sprintf('Bonf p=%.3f (W p=%.3f)', p_vmc_bonf, w_vmc_pair));
addSigBracket(3.2, 4.2, yMaxB*0.86, sprintf('Bonf p=%.3f (W p=%.3f)', p_vdr_bonf, w_vdr_pair));

set(gca, 'XTick', [1, 2, 3.2, 4.2], 'XTickLabel', {'Uni', 'Multi', 'Uni', 'Multi'}, ...
    'TickDir', 'out', 'Box', 'off', 'FontSize', 9.5);
xlim([0.4, 4.8]);
ylabel(sprintf('Number of Visits at %g s', endTimeLabel), 'FontWeight', 'bold');
title(sprintf('B. Zone Visits (Group\\timesStim p = %.3f)', p_v_int), 'FontSize', 11);
text(1.5, -yMaxB*0.12, 'mCherry', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', colMC);
text(3.7, -yMaxB*0.12, 'DREADD',  'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', colDR);

% --- PANEL C: Normalized Visit Preference Index & Variance ---
subplot(1, 4, 3); hold on;
rng(42);
jitMC = (rand(nMC, 1) - 0.5) * 0.22;
jitDR = (rand(nDR, 1) - 0.5) * 0.22;

bar(1, mean(PI_vis_mC), 0.52, 'FaceColor', colMC, 'FaceAlpha', 0.22, 'EdgeColor', colMC, 'LineWidth', 1.3);
bar(2, mean(PI_vis_DR), 0.52, 'FaceColor', colDR, 'FaceAlpha', 0.22, 'EdgeColor', colDR, 'LineWidth', 1.3);
scatter(1 + jitMC, PI_vis_mC, 36, colMC, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.6);
scatter(2 + jitDR, PI_vis_DR, 36, colDR, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.6);
errorbar([1, 2], [mean(PI_vis_mC), mean(PI_vis_DR)], ...
    [std(PI_vis_mC)/sqrt(nMC), std(PI_vis_DR)/sqrt(nDR)], 'k.', 'LineWidth', 1.6, 'CapSize', 6);
yline(0, 'k--', 'LineWidth', 1.0);

ylim([-0.65, 1.05]);
xlim([0.4, 2.6]);
addSigBracket(1, 2, 0.82, sprintf('Mean p=%.3f | BF Var p=%.3f', p_vpi_w, p_bf_vPI));
text(1, -0.52, sprintf('vs 0: t p=%.3f\n(W: p=%.3f)', p_vpi_mC0, w_vpi_mC0), ...
    'HorizontalAlignment', 'center', 'FontSize', 8, 'Color', colMC*0.8);
text(2, -0.52, sprintf('vs 0: t p=%.3f\n(W: p=%.3f)', p_vpi_DR0, w_vpi_DR0), ...
    'HorizontalAlignment', 'center', 'FontSize', 8, 'Color', colDR*0.8);

set(gca, 'XTick', [1, 2], 'XTickLabel', {'mCherry', 'DREADD'}, ...
    'TickDir', 'out', 'Box', 'off', 'FontSize', 9.5);
ylabel('Visit Preference Index (PI_{visits})', 'FontWeight', 'bold');
title('C. Visit Preference & Dispersion', 'FontSize', 11);

% --- PANEL D: Total Zone Visits (Exploratory Activity Control) ---
subplot(1, 4, 4); hold on;
bar(1, mean(TotVis_mC), 0.52, 'FaceColor', colMC, 'FaceAlpha', 0.22, 'EdgeColor', colMC, 'LineWidth', 1.3);
bar(2, mean(TotVis_DR), 0.52, 'FaceColor', colDR, 'FaceAlpha', 0.22, 'EdgeColor', colDR, 'LineWidth', 1.3);
scatter(1 + jitMC, TotVis_mC, 36, colMC, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.6);
scatter(2 + jitDR, TotVis_DR, 36, colDR, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.6);
errorbar([1, 2], [mean(TotVis_mC), mean(TotVis_DR)], ...
    [std(TotVis_mC)/sqrt(nMC), std(TotVis_DR)/sqrt(nDR)], 'k.', 'LineWidth', 1.6, 'CapSize', 6);

yMaxD = max([TotVis_mC; TotVis_DR]) * 1.22;
ylim([0, max(yMaxD, 5)]);
xlim([0.4, 2.6]);
addSigBracket(1, 2, yMaxD*0.88, sprintf('t p=%.3f | U p=%.3f', p_totV_t, p_totV_u));

set(gca, 'XTick', [1, 2], 'XTickLabel', {'mCherry', 'DREADD'}, ...
    'TickDir', 'out', 'Box', 'off', 'FontSize', 9.5);
ylabel('Total Zone Visits (Multi + Uni)', 'FontWeight', 'bold');
title('D. Total Arm Entries', 'FontSize', 11);

sgtitle('ILA Chemogenetic Inhibition: Zone Visit Frequency & Preference Analysis', ...
    'FontSize', 12, 'FontWeight', 'bold');

%% ========================================================================
%  LOCAL HELPER FUNCTIONS (Place at the very bottom of your .m script)
%  ========================================================================
function hLine = plotShadedSEM(x, mat, col, dispName)
    x   = x(:)';
    mu  = mean(mat, 1, 'omitnan');
    sem = std(mat, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(mat), 1));
    fill([x, fliplr(x)], [mu + sem, fliplr(mu - sem)], col, ...
        'FaceAlpha', 0.20, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    hLine = plot(x, mu, '-', 'Color', col, 'LineWidth', 2.2, 'DisplayName', dispName);
end

function addSigBracket(x1, x2, y, labelStr)
    dy = range(ylim) * 0.025;
    plot([x1, x1, x2, x2], [y - dy, y, y, y - dy], 'k-', 'LineWidth', 1.1, 'HandleVisibility', 'off');
    text(mean([x1, x2]), y + dy*0.6, labelStr, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontSize', 8.0, 'FontWeight', 'bold');
end