function [min_val, row_idx, col_idx, in_t_all] = AMPAR_in_t(in_t, dt)
% Zero means no on-clock. Include clocks expiring exactly at the endpoint.
tol = 1e-12 * max(1, dt);
eligible = in_t > 0 & in_t <= dt + tol;
if ~any(eligible(:))
    min_val = []; row_idx = []; col_idx = []; in_t_all = zeros(0,3);
    return
end
min_val = min(in_t(eligible));
[row_idx, col_idx] = find(eligible & abs(in_t-min_val) <= tol);
row_idx=row_idx(:); col_idx=col_idx(:);
min_val = min(min_val, dt);
in_t_all = [row_idx, col_idx, repmat(min_val,numel(row_idx),1)];
end
