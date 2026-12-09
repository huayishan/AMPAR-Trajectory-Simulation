function [earliest_amp, earliest_pdz, t_bind, binding_all] = AMPAR_PDZ_binding(data, obs_PDZ, dt, R_bound, BASE, bound_upper)
% Capture-circle crossings, NOT chemical binding events.
% data = [x,y,target_x,target_y,radius,code]; 0 free, -1 inactive.
% obs_PDZ = [x,y,owner,remaining_off_time]; owner 0 means vacant.
tol = 1e-12 * max(1,dt);
events = zeros(0,3);
free_ids = find(obs_PDZ(:,3)==0);
for i = find(data(:,6)>=0)'
    code = data(i,6); n_bound = 0;
    while code>0
        n_bound = n_bound+1; code = floor(code/BASE);
    end
    if n_bound>=bound_upper || isempty(free_ids) || dt<=0, continue; end
    v = (data(i,3:4)-data(i,1:2))/dt;
    a = dot(v,v);
    if a==0, continue; end
    r = data(i,1:2)-obs_PDZ(free_ids,1:2);
    b = 2*(r*v'); c = sum(r.^2,2)-R_bound^2;
    discriminant = b.^2-4*a*c;
    % Tangency has zero residence time and does not start an on-clock.
    valid = discriminant>0;
    if ~any(valid), continue; end
    ids = free_ids(valid);
    roots = [(-b(valid)-sqrt(discriminant(valid)))/(2*a), ...
             (-b(valid)+sqrt(discriminant(valid)))/(2*a)];
    valid_t = roots>tol & roots<=dt+tol;
    if any(valid_t(:))
        [rows,cols] = find(valid_t);
        times = roots(sub2ind(size(roots),rows,cols));
        event_ids=ids(rows);
        events = [events; repmat(i,numel(rows),1),event_ids(:),min(times(:),dt)]; %#ok<AGROW>
    end
end
if isempty(events)
    earliest_amp=[]; earliest_pdz=[]; t_bind=[]; binding_all=zeros(0,3);
else
    t_bind = min(events(:,3));
    binding_all = events(abs(events(:,3)-t_bind)<=tol,:);
    earliest_amp=binding_all(:,1); earliest_pdz=binding_all(:,2);
end
end
