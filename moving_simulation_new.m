function [trajectories, now_AMPAR_position_with_state, obs_PDZ_new, in_t, diagnostics, bond_birth_time, bond_alpha0] = moving_simulation_new(data, obs_PDZ, dt, R_bound, kon, koff, D1, BASE, bound_upper, in_t, k_bind, D2, bond_rest_length_nm, bond_ramp_tau_s, bond_birth_time, bond_alpha0, t_global, first_bond_immediate)
% [柔性键] 保留原事件推进顺序与扩散/化学规则；只修改结合后的逐键回复。
% bond_birth_time、bond_alpha0按实际位点编号存储；t_global为外层步起点。
% first_bond_immediate=false时，首键也使用同一bond_ramp_tau_s从0渐强。
% 省略此可选参数时保持原来的首键立即全强度，兼容已有调用。
% Advance OLD clocks before applying events; initialize NEW clocks afterward.
% Chemical events: [local_time, type (+1 on / -1 off), receptor, site, distance, code].
if nargin < 18
    first_bond_immediate = true;
end
validateattributes(first_bond_immediate, {'logical','numeric'}, {'scalar','real','finite','binary'});
assert(dt>0 && kon>0 && koff>0 && D1>=0 && D2>=0 && k_bind>=0);
assert(all(isfinite(data(:))) && all(data(:,6)==-1 | ...
    (data(:,6)>=0 & data(:,6)==floor(data(:,6)))), 'Invalid receptor state.');
N=size(data,1); M=size(obs_PDZ,1);
% [柔性键] 占用状态和键历史必须一一对应；NaN只用于未占用位点。
assert(isequal(size(bond_birth_time),[M,1]) && isequal(size(bond_alpha0),[M,1]));
assert(all(isfinite(bond_birth_time(obs_PDZ(:,3)>0))));
assert(all(isfinite(bond_alpha0(obs_PDZ(:,3)>0))));
assert(bond_rest_length_nm>=0 && bond_ramp_tau_s>=0);
assert(isequal(size(in_t),[N,M]) && all(in_t(:)>=0) && all(isfinite(in_t(:))));
time_tol=1e-12*max(1,dt); space_tol=1e-7;
positions=data(:,1:2); targets=data(:,3:4); time_left=dt;
targets(data(:,6)==-1,:)=positions(data(:,6)==-1,:);
trajectories=cell(N,1);
for i=1:N
    trajectories{i}=[positions(i,:),0,data(i,6)];
end
diagnostics.events=zeros(0,6);
diagnostics.bond_events=zeros(0,7); % [柔性键] 单独记录，不改原六列事件日志。
diagnostics.iterations=0;
while time_left>0
    diagnostics.iterations=diagnostics.iterations+1;
    if diagnostics.iterations>100000
        error('Simulation:EventLimit','Too many events in one step; no silent time skipping.');
    end
    % The corrected fourth output is essential for t=0 contacts.
    [~,~,collision_all,corrected,contacts]=AMPAR_collision_new( ...
        [positions,targets,data(:,5:6)],time_left);
    targets=corrected(:,3:4);
    velocity=(targets-positions)/time_left;
    if ~isempty(contacts)
        for i=unique(contacts(:))'
            trajectories{i}(end+1,:)=[positions(i,:),dt-time_left,data(i,6)]; %#ok<AGROW>
        end
    end
    in_t=sync_on_clocks(in_t,positions,velocity,data(:,6),obs_PDZ, ...
        R_bound,BASE,bound_upper,kon,space_tol);
    [~,~,~,boundary_all]=AMPAR_PDZ_binding( ...
        [positions,targets,data(:,5:6)],obs_PDZ,time_left,R_bound,BASE,bound_upper);
    [~,~,~,on_all]=AMPAR_in_t(in_t,time_left);
    [~,off_all]=AMPAR_separation(obs_PDZ,time_left);
    all_times=[time_left;collision_all(:,3);boundary_all(:,3);on_all(:,3);off_all(:,3)];
    advance=max(0,min(all_times));
    collision_due=collision_all(abs(collision_all(:,3)-advance)<=time_tol,:);
    boundary_due=boundary_all(abs(boundary_all(:,3)-advance)<=time_tol,:);
    on_due=on_all(abs(on_all(:,3)-advance)<=time_tol,:);
    off_due=off_all(abs(off_all(:,3)-advance)<=time_tol,:);

    % Only clocks that existed during this interval are aged.
    positions=positions+velocity*advance;
    in_t=max(0,in_t-advance);
    occupied=obs_PDZ(:,3)>0;
    obs_PDZ(occupied,4)=max(0,obs_PDZ(occupied,4)-advance);
    obs_PDZ(~occupied,4)=0;
    time_left=max(0,time_left-advance);
    event_time=dt-time_left;
    absolute_time=t_global+event_time; % [柔性键] 内部实际事件时刻，不使用外层步末。
    changed=zeros(0,1);

    % Deterministic tie order: off -> on arbitration -> contact response.
    % All positions are already at the SAME event time.
    for q=1:size(off_due,1)
        j=off_due(q,1); i=obs_PDZ(j,3);
        if i==0, continue; end
        assert(data(i,6)>0,'An inactive/free receptor owns an occupied site.');
        sites=decode_sites(data(i,6),BASE);
        assert(any(sites==j),'Owner and binding code disagree.');
        % [柔性键] 解离前记录该键自己的成熟度；随后只移除该键。
        if bond_ramp_tau_s == 0
            alpha_j = 1;
        else
            bond_age_j = max(absolute_time-bond_birth_time(j),0);
            alpha_j = 1-(1-bond_alpha0(j))*exp(-bond_age_j/bond_ramp_tau_s);
        end
        diagnostics.bond_events(end+1,:) = [absolute_time,-1,i,j, ...
            bond_birth_time(j),bond_alpha0(j),alpha_j];
        bond_birth_time(j) = NaN;
        bond_alpha0(j) = NaN;
        sites(sites==j)=[];
        data(i,6)=sum(sites.*BASE.^(0:numel(sites)-1));
        obs_PDZ(j,3:4)=0;
        changed(end+1,1)=i; %#ok<AGROW>
        diagnostics.events(end+1,:)=[event_time,-1,i,j, ...
            norm(positions(i,:)-obs_PDZ(j,1:2)),data(i,6)]; %#ok<AGROW>
    end

    % Expiring candidates must STILL be spatially and chemically eligible.
    candidates=zeros(0,2);
    for q=1:size(on_due,1)
        i=on_due(q,1); j=on_due(q,2);
        in_t(i,j)=0;
        sites=decode_sites(data(i,6),BASE);
        if data(i,6)>=0 && numel(sites)<bound_upper && ...
                obs_PDZ(j,3)==0 && ~any(sites==j) && ...
                norm(positions(i,:)-obs_PDZ(j,1:2))<=R_bound+space_tol
            candidates(end+1,:)=[i,j]; %#ok<AGROW>
        end
    end
    % Retain the original two-stage random competition:
    % one receptor per site, then at most available capacity per receptor.
    selected=zeros(0,2);
    for j=unique(candidates(:,2))'
        rows=find(candidates(:,2)==j);
        if numel(rows)>1, winner=rows(randi(numel(rows))); else, winner=rows; end
        selected(end+1,:)=candidates(winner,:); %#ok<AGROW>
    end
    final_events=zeros(0,2);
    for i=unique(selected(:,1))'
        rows=find(selected(:,1)==i);
        capacity=bound_upper-numel(decode_sites(data(i,6),BASE));
        if numel(rows)>capacity, rows=rows(randperm(numel(rows),capacity)); end
        final_events=[final_events;selected(rows,:)]; %#ok<AGROW>
    end
    for q=1:size(final_events,1)
        i=final_events(q,1); j=final_events(q,2);
        assert(data(i,6)>=0 && obs_PDZ(j,3)==0);
        % [首键选项] 自由→第一键按开关设置；后续新增键始终从零增强。
        % 只在新键形成时写入alpha0；已有键或弱幸存键的历史不重置。
        if data(i,6) == 0 && first_bond_immediate
            bond_alpha0(j) = 1;
        else
            bond_alpha0(j) = 0;
        end
        bond_birth_time(j) = absolute_time;
        if bond_ramp_tau_s == 0
            alpha_j = 1;
        else
            alpha_j = bond_alpha0(j);
        end
        diagnostics.bond_events(end+1,:) = [absolute_time,1,i,j, ...
            bond_birth_time(j),bond_alpha0(j),alpha_j];
        % 幸存键的birth_time和alpha0均不改动，编码顺序不决定键的新旧。
        data(i,6)=data(i,6)*BASE+j;
        obs_PDZ(j,3)=i;
        obs_PDZ(j,4)=max(realmin,exprnd(1/koff));
        changed(end+1,1)=i; %#ok<AGROW>
        diagnostics.events(end+1,:)=[event_time,1,i,j, ...
            norm(positions(i,:)-obs_PDZ(j,1:2)),data(i,6)]; %#ok<AGROW>
    end

    % Resample once from the post-event state, with its correct diffusion.
    for i=unique(changed)'
        sites=decode_sites(data(i,6),BASE);
        if isempty(sites)
            diffusion = D1;
            force = [0,0];
        else
            diffusion = D2;
            % [柔性键] 原第二处受力位置：化学事件后重算剩余时间目标。
            % 与主脚本同一公式；逐键求和，不平均、不额外叠加旧线性回复。
            force = [0,0];
            for jj = 1:length(sites)
                j = sites(jj);
                delta_j = positions(i,:) - obs_PDZ(j,1:2);
                r_j = norm(delta_j);
                extension_j = max(r_j-bond_rest_length_nm,0);

                if bond_ramp_tau_s == 0
                    alpha_j = 1;
                else
                    bond_age_j = max(absolute_time-bond_birth_time(j),0);
                    alpha_j = 1-(1-bond_alpha0(j))*exp(-bond_age_j/bond_ramp_tau_s);
                end

                if r_j > bond_rest_length_nm && r_j > 0
                    if bond_rest_length_nm == 0
                        force = force + alpha_j * delta_j;
                    else
                        force = force + alpha_j * extension_j * delta_j / r_j;
                    end
                end
            end
        end
        if time_left>0
            targets(i,:)=positions(i,:)+sqrt(2*diffusion*time_left)*randn(1,2) ...
                -k_bind*force*time_left;
        else
            targets(i,:)=positions(i,:);
        end
    end
    record_ids=unique([changed;boundary_due(:,1); ...
        collision_due(:,1);collision_due(:,2)]);
    for i=record_ids'
        trajectories{i}(end+1,:)=[positions(i,:),event_time,data(i,6)]; %#ok<AGROW>
    end
    % At the next iteration, contacts use the NEW post-reaction targets.
    % Boundary entry/exit is inferred geometrically, never by toggling a clock.
end
in_t=sync_on_clocks(in_t,positions,zeros(N,2),data(:,6),obs_PDZ, ...
    R_bound,BASE,bound_upper,kon,space_tol);
for i=1:N
    trajectories{i}(end+1,:)=[positions(i,:),dt,data(i,6)];
end
now_AMPAR_position_with_state=[positions,data(:,6)];
obs_PDZ_new=obs_PDZ;
end

function sites=decode_sites(code,BASE)
sites=zeros(1,0);
while code>0
    sites(end+1)=mod(code,BASE); %#ok<AGROW>
    code=floor(code/BASE);
end
end

function clocks=sync_on_clocks(clocks,positions,velocity,codes,obs,R,BASE,capacity,kon,space_tol)
% Eligibility changes after entry/exit, occupancy changes, binding, unbinding,
% and capacity changes. Independent exponential clocks restart when eligible.
eligible=false(size(clocks));
for i=find(codes>=0)'
    if numel(decode_sites(codes(i),BASE))>=capacity, continue; end
    delta=positions(i,:)-obs(:,1:2);
    distances=sqrt(sum(delta.^2,2));
    radial=delta*velocity(i,:)';
    inside=distances<R-space_tol | (abs(distances-R)<=space_tol & ...
        (radial<0 | all(velocity(i,:)==0)));
    eligible(i,:)=((obs(:,3)==0) & inside)';
end
clocks(~eligible)=0;
fresh=eligible & clocks==0;
if any(fresh(:))
    clocks(fresh)=max(realmin,exprnd(1/kon,nnz(fresh),1));
end
end
