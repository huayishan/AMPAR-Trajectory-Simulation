function [t_separation, separation_all] = AMPAR_separation(obs_PDZ, time_left)
% An occupied site with a zero clock is due NOW, never immortal.
tol = 1e-12 * max(1, time_left);
idx = find(obs_PDZ(:,3)>0 & obs_PDZ(:,4)<=time_left+tol);
if isempty(idx)
    t_separation = []; separation_all = zeros(0,3);
    return
end
t_separation = min(max(obs_PDZ(idx,4),0),time_left);
separation_all = [idx,obs_PDZ(idx,3),t_separation];
end

