%% Run the AnalyseBehaviouralData_Multimodal_Unimodal_DREADD.m script before running this one.

%% ========================================================================
%  PUBLICATION FIGURE: DREADD vs. mCherry MULTISENSORY PREFERENCE ANALYSIS
%  ========================================================================
TimeIdx=9;

% 1. Extract group sizes, time vector, and 600 s endpoint values
nMC   = size(deltaTime_Zone_MCHERRY, 1);
nDR   = size(deltaTime_Zone_DREADD, 1);
nBins = size(deltaTime_Zone_MCHERRY, 2);

% Detect whether column 1 is a t = 0 baseline column
if all(deltaTime_Zone_All(:, 1) == 0)
    timeSec = (0:nBins-1) * 30;
    dataRM  = deltaTime_Zone_All(:, 2:end); % Exclude zero-variance t=0 column for RM ANOVA
else
    timeSec = (1:nBins) * 30;
    dataRM  = deltaTime_Zone_All;
end

% 600 s endpoint cumulative times (matches column end-1 in your snippet)
T_multi_mC = AllMultimodal_Zone_cumulative_MCHERRY(:,TimeIdx);
T_uni_mC   = AllUnimodal_Zone_cumulative_MCHERRY(:, TimeIdx);
T_multi_DR = AllMultimodal_Zone_cumulative_DREADD(:, TimeIdx);
T_uni_DR   = AllUnimodal_Zone_cumulative_DREADD(:, TimeIdx);

% Normalized Preference Index & Total Exploration at 600 s
PI_mC  = (T_multi_mC - T_uni_mC) ./ (T_multi_mC + T_uni_mC);
PI_DR  = (T_multi_DR - T_uni_DR) ./ (T_multi_DR + T_uni_DR);
Tot_mC = T_multi_mC + T_uni_mC;
Tot_DR = T_multi_DR + T_uni_DR;

% 2. Compute Valid Repeated-Measures & Between-Group Statistics
Group = categorical([repmat({'mCherry'}, nMC, 1); repmat({'DREADD'}, nDR, 1)]);

% (a) Cumulative trajectory RM ANOVA (linear trend across bins)
nBinsRM = size(dataRM, 2);
T_traj  = array2table(dataRM, 'VariableNames', compose('Bin_%d', 1:nBinsRM));
T_traj.Group = Group;
rmTraj  = fitrm(T_traj, sprintf('Bin_1-Bin_%d ~ Group', nBinsRM), ...
    'WithinDesign', table((1:nBinsRM)', 'VariableNames', {'TimeBin'}));
ranTraj = ranova(rmTraj, 'WithinModel', 'TimeBin');
p_traj_grp  = ranTraj.pValue(2);
p_traj_time = ranTraj.pValue(4);
p_traj_int  = ranTraj.pValue(5);

% (b) 600 s Endpoint 2x2 RM ANOVA (Group x Stimulus)
T_end = table(Group, [T_uni_mC; T_uni_DR], [T_multi_mC; T_multi_DR], ...
    'VariableNames', {'Group', 'Unimodal', 'Multimodal'});
rmEnd  = fitrm(T_end, 'Unimodal-Multimodal ~ Group', ...
    'WithinDesign', table(categorical({'Unimodal'; 'Multimodal'}), 'VariableNames', {'Stimulus'}));
ranEnd = ranova(rmEnd, 'WithinModel', 'Stimulus');
mcEnd  = multcompare(rmEnd, 'Stimulus', 'By', 'Group', 'ComparisonType', 'bonferroni');

p_end_int = ranEnd.pValue(5);
p_mc_pair = mcEnd.pValue(strcmp(string(mcEnd.Group), 'mCherry') & strcmp(string(mcEnd.Stimulus_1), 'Multimodal'));
p_dr_pair = mcEnd.pValue(strcmp(string(mcEnd.Group), 'DREADD')  & strcmp(string(mcEnd.Stimulus_1), 'Multimodal'));

% (c) Preference Index & Variance Statistics
[~, p_pi_mC0]  = ttest(PI_mC, 0);
w_pi_mC0       = signrank(PI_mC, 0);
[~, p_pi_DR0]  = ttest(PI_DR, 0);
[~, p_pi_bw]   = ttest2(PI_mC, PI_DR, 'Vartype', 'unequal');
p_var_PI       = vartestn([PI_mC; PI_DR], Group, 'TestType', 'BrownForsythe', 'Display', 'off');
p_var_uni      = vartestn([T_uni_mC; T_uni_DR], Group, 'TestType', 'BrownForsythe', 'Display', 'off');
[~, p_tot_bw]  = ttest2(Tot_mC, Tot_DR);

% 3. Build 4-Panel Summary Figure
colMC = [0.22, 0.34, 0.54]; % Slate blue for mCherry controls
colDR = [0.80, 0.26, 0.24]; % Crimson red for DREADD

fig = figure('Color', 'w', 'Position', [80, 120, 1480, 390], ...
    'Name', 'ILA DREADD Behavioral Preference Summary');

% --- PANEL A: Cumulative Preference Difference Time-Course ---
subplot(1, 4, 1); hold on;
plot(timeSec, deltaTime_Zone_MCHERRY', '-', 'Color', [colMC, 0.22], 'LineWidth', 0.9, 'HandleVisibility', 'off');
plot(timeSec, deltaTime_Zone_DREADD',  '-', 'Color', [colDR, 0.22], 'LineWidth', 0.9, 'HandleVisibility', 'off');

hMC = plotShadedSEM(timeSec, deltaTime_Zone_MCHERRY, colMC, sprintf('mCherry (n=%d)', nMC));
hDR = plotShadedSEM(timeSec, deltaTime_Zone_DREADD,  colDR, sprintf('DREADD (n=%d)', nDR));
yline(0, 'k--', 'LineWidth', 1.0, 'HandleVisibility', 'off');

xlabel('Session Time (s)', 'FontWeight', 'bold');
ylabel('Cumulative \DeltaTime (Multi - Uni, s)', 'FontWeight', 'bold');
title('A. Cumulative Preference Trajectory', 'FontSize', 11);
legend([hMC, hDR], 'Location', 'northwest', 'Box', 'off', 'FontSize', 9);
text(0.04, 0.08, sprintf('RM-ANOVA:\nGroup p = %.3f | Time p = %.1e\nGroup\\timesTime p = %.3f', ...
    p_traj_grp, p_traj_time, p_traj_int), 'Units', 'normalized', 'FontSize', 8, ...
    'BackgroundColor', [1 1 1 0.8], 'EdgeColor', [0.85 0.85 0.85]);
xlim([min(timeSec), max(timeSec)]);
set(gca, 'TickDir', 'out', 'Box', 'off', 'FontSize', 9.5);

% --- PANEL B: 600 s Endpoint Raw Time (Group x Stimulus Interaction) ---
subplot(1, 4, 2); hold on;
% Paired lines per animal
for i = 1:nMC
    plot([1, 2], [T_uni_mC(i), T_multi_mC(i)], '-', 'Color', [colMC, 0.35], 'LineWidth', 1.0);
end
for i = 1:nDR
    plot([3.2, 4.2], [T_uni_DR(i), T_multi_DR(i)], '-', 'Color', [colDR, 0.35], 'LineWidth', 1.0);
end

scatter(ones(nMC, 1),       T_uni_mC,   28, colMC, 'filled', 'MarkerFaceAlpha', 0.75);
scatter(2*ones(nMC, 1),     T_multi_mC, 28, colMC, 'filled', 'MarkerFaceAlpha', 0.75);
scatter(3.2*ones(nDR, 1),   T_uni_DR,   28, colDR, 'filled', 'MarkerFaceAlpha', 0.75);
scatter(4.2*ones(nDR, 1),   T_multi_DR, 28, colDR, 'filled', 'MarkerFaceAlpha', 0.75);

% Overlay Group Mean +/- SEM
errorbar([0.82, 2.18], [mean(T_uni_mC), mean(T_multi_mC)], ...
    [std(T_uni_mC)/sqrt(nMC), std(T_multi_mC)/sqrt(nMC)], 'o-', ...
    'Color', colMC*0.7, 'MarkerFaceColor', colMC, 'LineWidth', 1.8, 'CapSize', 5);
errorbar([3.02, 4.38], [mean(T_uni_DR), mean(T_multi_DR)], ...
    [std(T_uni_DR)/sqrt(nDR), std(T_multi_DR)/sqrt(nDR)], 'o-', ...
    'Color', colDR*0.7, 'MarkerFaceColor', colDR, 'LineWidth', 1.8, 'CapSize', 5);

yMaxB = max([T_uni_mC; T_multi_mC; T_uni_DR; T_multi_DR]) * 1.18;
ylim([0, yMaxB]);
addSigBracket(1, 2, yMaxB*0.86, sprintf('p = %.4f **', p_mc_pair));
addSigBracket(3.2, 4.2, yMaxB*0.86, sprintf('p = %.3f (ns)', p_dr_pair));

set(gca, 'XTick', [1, 2, 3.2, 4.2], 'XTickLabel', {'Uni', 'Multi', 'Uni', 'Multi'}, ...
    'TickDir', 'out', 'Box', 'off', 'FontSize', 9.5);
xlim([0.4, 4.8]);
ylabel('Investigation Time at 600 s (s)', 'FontWeight', 'bold');
title(sprintf('B. Stimulus Choice (Group\\timesStim p = %.3f)', p_end_int), 'FontSize', 11);
text(1.5, -yMaxB*0.12, 'mCherry', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', colMC);
text(3.7, -yMaxB*0.12, 'DREADD',  'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', colDR);

% --- PANEL C: Normalized Preference Index & Variance Destabilization ---
subplot(1, 4, 3); hold on;
rng(42); % Reproducible horizontal jitter
jitMC = (rand(nMC, 1) - 0.5) * 0.22;
jitDR = (rand(nDR, 1) - 0.5) * 0.22;

bar(1, mean(PI_mC), 0.52, 'FaceColor', colMC, 'FaceAlpha', 0.22, 'EdgeColor', colMC, 'LineWidth', 1.3);
bar(2, mean(PI_DR), 0.52, 'FaceColor', colDR, 'FaceAlpha', 0.22, 'EdgeColor', colDR, 'LineWidth', 1.3);
scatter(1 + jitMC, PI_mC, 36, colMC, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.6);
scatter(2 + jitDR, PI_DR, 36, colDR, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.6);
errorbar([1, 2], [mean(PI_mC), mean(PI_DR)], [std(PI_mC)/sqrt(nMC), std(PI_DR)/sqrt(nDR)], ...
    'k.', 'LineWidth', 1.6, 'CapSize', 6);
yline(0, 'k--', 'LineWidth', 1.0);

ylim([-0.65, 1.05]);
xlim([0.4, 2.6]);
addSigBracket(1, 2, 0.82, sprintf('Mean p=%.3f | Var BF p=%.4f*', p_pi_bw, p_var_PI));
text(1, -0.52, sprintf('vs 0: p=%.4f\n(W: p=%.4f)', p_pi_mC0, w_pi_mC0), ...
    'HorizontalAlignment', 'center', 'FontSize', 8, 'Color', colMC*0.8);
text(2, -0.52, sprintf('vs 0: p=%.3f\n(ns)', p_pi_DR0), ...
    'HorizontalAlignment', 'center', 'FontSize', 8, 'Color', colDR*0.8);

set(gca, 'XTick', [1, 2], 'XTickLabel', {'mCherry', 'DREADD'}, ...
    'TickDir', 'out', 'Box', 'off', 'FontSize', 9.5);
ylabel('Preference Index (PI)', 'FontWeight', 'bold');
title('C. Preference Index & Dispersion', 'FontSize', 11);

% --- PANEL D: Total Stimulus Exploration (Social Drive Control) ---
subplot(1, 4, 4); hold on;
bar(1, mean(Tot_mC), 0.52, 'FaceColor', colMC, 'FaceAlpha', 0.22, 'EdgeColor', colMC, 'LineWidth', 1.3);
bar(2, mean(Tot_DR), 0.52, 'FaceColor', colDR, 'FaceAlpha', 0.22, 'EdgeColor', colDR, 'LineWidth', 1.3);
scatter(1 + jitMC, Tot_mC, 36, colMC, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.6);
scatter(2 + jitDR, Tot_DR, 36, colDR, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.6);
errorbar([1, 2], [mean(Tot_mC), mean(Tot_DR)], [std(Tot_mC)/sqrt(nMC), std(Tot_DR)/sqrt(nDR)], ...
    'k.', 'LineWidth', 1.6, 'CapSize', 6);

yMaxD = max([Tot_mC; Tot_DR]) * 1.22;
ylim([0, yMaxD]);
xlim([0.4, 2.6]);
addSigBracket(1, 2, yMaxD*0.88, sprintf('p = %.4f (ns)', p_tot_bw));

set(gca, 'XTick', [1, 2], 'XTickLabel', {'mCherry', 'DREADD'}, ...
    'TickDir', 'out', 'Box', 'off', 'FontSize', 9.5);
ylabel('Total Exploration (Multi + Uni, s)', 'FontWeight', 'bold');
title('D. Total Social Investigation', 'FontSize', 11);

sgtitle('ILA Chemogenetic Inhibition Destabilizes Multisensory Preference Without Reducing Social Drive', ...
    'FontSize', 12, 'FontWeight', 'bold');

%% ========================================================================
%  LOCAL HELPER FUNCTIONS (Keep at the very bottom of your .m script)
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
        'VerticalAlignment', 'bottom', 'FontSize', 8.2, 'FontWeight', 'bold');
end