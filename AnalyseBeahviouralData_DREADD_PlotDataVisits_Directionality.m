%% ========================================================================
%  DIRECTIONAL TRAJECTORY & BETWEEN-GROUP VISIT SHIFT ANALYSIS
%  Inputs: V_uni_mC, V_multi_mC (nMC x 1) and V_uni_DR, V_multi_DR (nDR x 1)
%  ========================================================================

nMC = numel(V_uni_mC);
nDR = numel(V_uni_DR);

% 1. Signed paired difference (Multi - Uni) and Visit Preference Index
dVis_mC = V_multi_mC - V_uni_mC;
dVis_DR = V_multi_DR - V_uni_DR;

piVis_mC = dVis_mC ./ max(V_multi_mC + V_uni_mC, eps);
piVis_DR = dVis_DR ./ max(V_multi_DR + V_uni_DR, eps);

% 2. Between-group tests on paired shift (dVis and PI_visits)
[~, p_dVis_t] = ttest2(dVis_mC, dVis_DR);                  % Identical to 2x2 Group x Stim p
[~, p_dVis_w] = ttest2(dVis_mC, dVis_DR, 'Vartype', 'unequal');
p_dVis_u      = ranksum(dVis_mC, dVis_DR);                 % Outlier-resistant rank test

[~, p_piV_t]  = ttest2(piVis_mC, piVis_DR);
[~, p_piV_w]  = ttest2(piVis_mC, piVis_DR, 'Vartype', 'unequal');
p_piV_u       = ranksum(piVis_mC, piVis_DR);
[~, p_piV_ks] = kstest2(piVis_mC, piVis_DR);               % Distribution shape/location shift

% 3. Directional proportion test: Multi > Uni vs. Multi <= Uni
nUp_mC   = sum(dVis_mC > 0);
nDown_mC = sum(dVis_mC <= 0);
nUp_DR   = sum(dVis_DR > 0);
nDown_DR = sum(dVis_DR <= 0);

contTable = [nUp_mC, nDown_mC; nUp_DR, nDown_DR];
[~, p_fisher] = fishertest(contTable);

% 4. Within-group post-hoc p-values from 2x2 RM ANOVA + Wilcoxon
Group = categorical([repmat({'mCherry'}, nMC, 1); repmat({'DREADD'}, nDR, 1)]);
T_v   = table(Group, [V_uni_mC; V_uni_DR], [V_multi_mC; V_multi_DR], ...
    'VariableNames', {'Group', 'Unimodal', 'Multimodal'});
rmV   = fitrm(T_v, 'Unimodal-Multimodal ~ Group', ...
    'WithinDesign', table(categorical({'Unimodal'; 'Multimodal'}), 'VariableNames', {'Stimulus'}));
ranV  = ranova(rmV, 'WithinModel', 'Stimulus');
mcV   = multcompare(rmV, 'Stimulus', 'By', 'Group', 'ComparisonType', 'bonferroni');

p_int_v  = ranV.pValue(5);
p_mc_b   = mcV.pValue(strcmp(string(mcV.Group), 'mCherry') & strcmp(string(mcV.Stimulus_1), 'Multimodal'));
p_dr_b   = mcV.pValue(strcmp(string(mcV.Group), 'DREADD')  & strcmp(string(mcV.Stimulus_1), 'Multimodal'));
w_mc_v   = signrank(V_multi_mC, V_uni_mC);
w_dr_v   = signrank(V_multi_DR, V_uni_DR);

fprintf('\n=== BETWEEN-GROUP VISIT TRAJECTORY TESTS ===\n');
fprintf('2x2 Group x Stimulus Interaction: p = %.4f (Unpaired t-test on dVisits: p = %.4f)\n', p_int_v, p_dVis_t);
fprintf('dVisits (Multi - Uni): mCherry = %+.1f +/- %.1f | DREADD = %+.1f +/- %.1f (Mann-Whitney U p = %.4f)\n', ...
    mean(dVis_mC), std(dVis_mC)/sqrt(nMC), mean(dVis_DR), std(dVis_DR)/sqrt(nDR), p_dVis_u);
fprintf('PI_visits: mCherry = %+.3f +/- %.3f | DREADD = %+.3f +/- %.3f (t p = %.4f | U p = %.4f | KS p = %.4f)\n', ...
    mean(piVis_mC), std(piVis_mC)/sqrt(nMC), mean(piVis_DR), std(piVis_DR)/sqrt(nDR), p_piV_t, p_piV_u, p_piV_ks);
fprintf('Directional Split (Multi > Uni): mCherry = %d/%d (%.0f%%) vs. DREADD = %d/%d (%.0f%%) | Fisher exact p = %.4f\n\n', ...
    nUp_mC, nMC, 100*nUp_mC/nMC, nUp_DR, nDR, 100*nUp_DR/nDR, p_fisher);

% 5. Upgraded 2-Panel Visualization (Direction-Coded Slopegraph + Signed Shift)
colMC = [0.22, 0.34, 0.54];
colDR = [0.80, 0.26, 0.24];

fig = figure('Color', 'w', 'Position', [120, 140, 860, 420]);

% --- LEFT PANEL: Direction-Coded Paired Visits ---
subplot(1, 2, 1); hold on;
for i = 1:nMC
    if dVis_mC(i) > 0
        plot([1, 2], [V_uni_mC(i), V_multi_mC(i)], '-',  'Color', [colMC, 0.45], 'LineWidth', 1.2);
    else
        plot([1, 2], [V_uni_mC(i), V_multi_mC(i)], '--', 'Color', [0.45, 0.45, 0.45, 0.65], 'LineWidth', 1.2);
    end
end
for i = 1:nDR
    if dVis_DR(i) > 0
        plot([3.2, 4.2], [V_uni_DR(i), V_multi_DR(i)], '-',  'Color', [colDR, 0.45], 'LineWidth', 1.2);
    else
        plot([3.2, 4.2], [V_uni_DR(i), V_multi_DR(i)], '--', 'Color', [0.45, 0.45, 0.45, 0.65], 'LineWidth', 1.2);
    end
end

scatter(ones(nMC,1),     V_uni_mC,   30, colMC, 'filled', 'MarkerFaceAlpha', 0.8);
scatter(2*ones(nMC,1),   V_multi_mC, 30, colMC, 'filled', 'MarkerFaceAlpha', 0.8);
scatter(3.2*ones(nDR,1), V_uni_DR,   30, colDR, 'filled', 'MarkerFaceAlpha', 0.8);
scatter(4.2*ones(nDR,1), V_multi_DR, 30, colDR, 'filled', 'MarkerFaceAlpha', 0.8);

% Group Mean +/- SEM overlay
errorbar([0.82, 2.18], [mean(V_uni_mC), mean(V_multi_mC)], ...
    [std(V_uni_mC)/sqrt(nMC), std(V_multi_mC)/sqrt(nMC)], 'o-', ...
    'Color', colMC*0.65, 'MarkerFaceColor', colMC, 'LineWidth', 2.0, 'CapSize', 5);
errorbar([3.02, 4.38], [mean(V_uni_DR), mean(V_multi_DR)], ...
    [std(V_uni_DR)/sqrt(nDR), std(V_multi_DR)/sqrt(nDR)], 'o-', ...
    'Color', colDR*0.65, 'MarkerFaceColor', colDR, 'LineWidth', 2.0, 'CapSize', 5);

yMax = max([V_uni_mC; V_multi_mC; V_uni_DR; V_multi_DR]) * 1.28;
ylim([0, yMax]);
xlim([0.4, 4.8]);

% Non-overlapping inner brackets + top Group x Stimulus bracket
addBracket(1, 2,   yMax*0.80, sprintf('Bonf p=%.2f (W p=%.2f)', p_mc_b, w_mc_v), 7.5);
addBracket(3.2, 4.2, yMax*0.80, sprintf('Bonf p=%.2f (W p=%.2f)', p_dr_b, w_dr_v), 7.5);
addBracket(1.5, 3.7, yMax*0.91, sprintf('Group \\times Stim Interaction: p = %.3f *', p_int_v), 8.5);

set(gca, 'XTick', [1, 2, 3.2, 4.2], 'XTickLabel', {'Uni', 'Multi', 'Uni', 'Multi'}, ...
    'TickDir', 'out', 'Box', 'off', 'FontSize', 9.5);
ylabel('Number of Visits at 600 s', 'FontWeight', 'bold');
title('A. Paired Zone Visits (Solid: Multi > Uni)', 'FontSize', 10.5);

text(1.5, -yMax*0.11, sprintf('mCherry (%d/%d Multi > Uni)', nUp_mC, nMC), ...
    'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', colMC, 'FontSize', 8.5);
text(3.7, -yMax*0.11, sprintf('DREADD (%d/%d Multi > Uni)', nUp_DR, nDR), ...
    'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', colDR, 'FontSize', 8.5);

% --- RIGHT PANEL: Signed Paired Difference (Multi - Uni) per Animal ---
subplot(1, 2, 2); hold on;
rng(42);
jitMC = (rand(nMC,1) - 0.5) * 0.20;
jitDR = (rand(nDR,1) - 0.5) * 0.20;

yline(0, 'k--', 'LineWidth', 1.1);
bar(1, mean(dVis_mC), 0.50, 'FaceColor', colMC, 'FaceAlpha', 0.20, 'EdgeColor', colMC, 'LineWidth', 1.3);
bar(2, mean(dVis_DR), 0.50, 'FaceColor', colDR, 'FaceAlpha', 0.20, 'EdgeColor', colDR, 'LineWidth', 1.3);

scatter(1 + jitMC, dVis_mC, 38, colMC, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.6);
scatter(2 + jitDR, dVis_DR, 38, colDR, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.6);
errorbar([1, 2], [mean(dVis_mC), mean(dVis_DR)], ...
    [std(dVis_mC)/sqrt(nMC), std(dVis_DR)/sqrt(nDR)], 'k.', 'LineWidth', 1.7, 'CapSize', 6);

yLim2 = max(abs([dVis_mC; dVis_DR])) * 1.28;
ylim([-yLim2, yLim2]);
xlim([0.4, 2.6]);
addBracket(1, 2, yLim2*0.85, sprintf('t p = %.3f * | U p = %.3f', p_dVis_t, p_dVis_u), 8.5);

text(2.52,  yLim2*0.12, 'Multi > Uni', 'HorizontalAlignment', 'right', 'FontSize', 8, 'Color', [0.35 0.35 0.35]);
text(2.52, -yLim2*0.12, 'Uni > Multi', 'HorizontalAlignment', 'right', 'FontSize', 8, 'Color', [0.35 0.35 0.35]);

set(gca, 'XTick', [1, 2], 'XTickLabel', {'mCherry', 'DREADD'}, ...
    'TickDir', 'out', 'Box', 'off', 'FontSize', 9.5);
ylabel('\DeltaVisits (Multi - Uni) at 600 s', 'FontWeight', 'bold');
title('B. Within-Animal Choice Shift', 'FontSize', 10.5);

function addBracket(x1, x2, y, str, fsz)
    dy = range(ylim) * 0.022;
    plot([x1, x1, x2, x2], [y - dy, y, y, y - dy], 'k-', 'LineWidth', 1.1);
    text(mean([x1, x2]), y + dy*0.5, str, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontSize', fsz, 'FontWeight', 'bold');
end