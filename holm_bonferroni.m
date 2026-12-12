function p_adj = holm_bonferroni(p)
    [p_sorted, idx] = sort(p(:));
    m = numel(p_sorted);
    adj_sorted = min(1, cummax((m - (1:m)' + 1) .* p_sorted));
    p_adj = zeros(size(p));
    p_adj(idx) = adj_sorted;
end