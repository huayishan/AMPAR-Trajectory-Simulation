clc
clearvars -except simulation_options
close all

%% ===============================
% 1. 运行原有物理模拟
%% ===============================

simulation_folder = fileparts(mfilename('fullpath'));
addpath(simulation_folder, '-begin');

if ~exist('simulation_options', 'var')
    simulation_options = struct;
end

simulation_result = simulate_AMPAR_physics(simulation_options);
trajectories_all = simulation_result.trajectories_all;

%% ===============================
% 2. 按真实实验生成观测轨迹
% 保留原工程的噪声、200 Hz采样、实验时长匹配和轨迹预处理写法。
%% ===============================

load(fullfile(simulation_folder, 'data', 'time.mat'), 'A');

bridge_options.noise_sigma_nm = 6;  % XY 每个分量的观测噪声标准差，nm
bridge_options.noise_seed = 35001;    % 噪声随机种子，与模拟随机种子分开
bridge_sampling_seed = 731001;        % 受体身份随机排列的种子

%%
% ===== 参数 =====
% [接入] 原第 722 行为 sigma_nm = 8；按已确定的输入要求，默认使用 3.5 nm。
% 这里沿用外层的噪声选项，表示每个 XY 分量加噪时的标准差，单位为 nm。
sigma_nm = bridge_options.noise_sigma_nm;

% [接入] 固定观测噪声的随机种子，便于复核；不改变模拟本身的轨迹。
rng(bridge_options.noise_seed, 'twister');
bridge_stage = 'preprocessing';

% ===== 新的 trajectories =====
all_trajectories_new = trajectories_all;

for k = 1:numel(trajectories_all)
    traj = trajectories_all{k};   % N x M

    if isempty(traj)
        continue
    end

    % ---------- 1. 处理第四列 == -1 ----------
    idx_minus1 = find(traj(:,4) == -1, 1, 'first');

    if ~isempty(idx_minus1)
        traj = traj(1:idx_minus1, :);   % 只保留第一个 -1 及之前
    end

    % [接入说明] 下一行原注释中的“1 nm”为历史表述，实际使用上方 sigma_nm。
    % ---------- 2. 添加 1 nm 观测噪声 ----------
    N = size(traj,1);
    traj(:,1:2) = traj(:,1:2) + sigma_nm * randn(N,2);

    % ---------- 保存 ----------
    all_trajectories_new{k} = traj;
end
%{
figure; hold on;axis equal;

% PSD 边界
plot(bx, by, 'c', 'LineWidth', 3)



% PDZ 点
scatter(obs_PDZ(:,1), obs_PDZ(:,2), 40, 'b', 'filled');

for k = 1:numel(all_trajectories_new)
    traj = all_trajectories_new{k};
    if size(traj,1) < 2
        continue
    end

    plot(traj(:,1), traj(:,2), '-', 'LineWidth', 1);
end

axis equal
xlabel('x (nm)')
ylabel('y (nm)')
title('All trajectories with 1 nm observation noise')
box on
%}

% all_trajectorie_new : cell array
nTraj = numel(all_trajectories_new);

% ===== 统计总点数 =====
total_points = 0;
for k = 1:nTraj
    total_points = total_points + size(all_trajectories_new{k},1);
end

% ===== 预分配 data =====
data = zeros(total_points, 6);

row = 1;

% ===== 填充 =====
for k = 1:nTraj
    traj = all_trajectories_new{k};
    if isempty(traj)
        continue
    end

    n = size(traj,1);
    rows = row : row + n - 1;

    % 坐标
    data(rows,1:2) = traj(:,1:2);

    % 第三列固定为 0
    data(rows,3) = 0;

    data(rows,4) = 1 + (traj(:,4) <= 0);



    % 轨迹 ID
    data(rows,5) = k;

    % 第六列：第三列
    data(rows,6) = traj(:,3);

    row = row + n;
end

origin_data = data;


dt_base = 0.001;
dt_target = 0.005;

t = data(:,6);

% 转换成“0.001步数”
step_exact = t / dt_base;

% 条件1：必须是严格的 0.001 网格点（排除事件时间）
is_on_base_grid = abs(step_exact - round(step_exact)) < 1e-9;

% 条件2：必须是5的倍数（即0.005的倍数）
is_target_step = mod(round(step_exact), dt_target/dt_base) == 0;

% 最终筛选
idx = is_on_base_grid & is_target_step;

data_200Hz = data(idx,:);


%%
%% 实验时长匹配：分层抽样后截取连续的 200 Hz 轨迹
addpath(simulation_folder, '-begin');
duration_dt = dt_target;
duration_aTimeScale = 1;        % 当前 A 第6列的时间单位为秒
duration_multiplier = 1;
duration_N = 150;               % 后续 Slot 统计的横轴抽样上限
duration_pool_multiplier = 1;   % 1 -> 候选池150条，2 -> 候选池300条
validateattributes(duration_N, {'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
validateattributes(duration_pool_multiplier, {'numeric'}, ...
    {'scalar','real','finite','>=',1});
duration_pool_N = round(duration_N * duration_pool_multiplier);
duration_available_N = numel(unique(data_200Hz(:,5)));
assert(isfinite(duration_pool_N),'duration_sampling:InvalidPoolSize','候选池大小必须为有限值。');
duration_seed = 20261019;
% [实验观测近似] 优先从结合态起点采集；时长无法满足时从自由态起点补齐。
% 每个选定窗口连续保留目标时长内的全部点及状态转换。
duration_effectiveTimeScale = duration_aTimeScale * duration_multiplier;
duration_reuses_source_tracks = duration_pool_N > duration_available_N;

if ~duration_reuses_source_tracks
    try
        [data_200Hz, duration_match_info, duration_Texp, duration_support, ...
            duration_validation, duration_Texp_target] = bridge_sample_bound_first( ...
            A, data_200Hz, duration_dt, duration_effectiveTimeScale, ...
            duration_pool_N, duration_seed);
    catch duration_error
        if ~strcmp(duration_error.identifier,'sample_tracks_like_A:DurationSupport')
            rethrow(duration_error)
        end
        duration_reuses_source_tracks = true;
    end
end
if duration_reuses_source_tracks
    [data_200Hz, duration_match_info, duration_Texp, duration_support, ...
        duration_validation, duration_Texp_target] = bridge_sample_bound_first_segments( ...
        A, data_200Hz, duration_dt, duration_effectiveTimeScale, ...
        duration_pool_N, duration_seed, numel(trajectories_all));
    fprintf('源池 %d 个物理受体；%d 个候选片段来自 %d 个物理受体，时间窗互不重叠。\n', ...
        duration_available_N, duration_pool_N, numel(unique(duration_match_info.PhysicalReceptorID)));
end
fprintf('[轨迹截取] 结合态起点 %d 条，自由态起点 %d 条，结合态起点比例 %.2f%%。\n', ...
    duration_validation.BoundStartCount,duration_validation.FreeStartCount, ...
    100*duration_validation.BoundStartFraction);
duration_Texp_original = duration_Texp_target / duration_multiplier;
duration_Tsim = duration_match_info.ActualDuration_s;
duration_cutoff = duration_support.RetainedTargetMax_s;

fprintf('候选池 %d 条；倍率 %.4g；横轴最大抽取数 %d 条。\n', ...
    duration_pool_N, duration_pool_multiplier, duration_N);
fprintf('完整目标最大时长 %.5f s；模拟最长连续时长 %.5f s。\n', ...
    duration_support.FullTargetMax_s, duration_support.SourceMax_s);
fprintf('保留目标上限 %.5f s；排除 %d/%d 条（%.3f%%）。\n', ...
    duration_cutoff, duration_support.RemovedTargetCount, ...
    duration_support.FullTargetCount, 100*duration_support.RemovedTargetFraction);
fprintf('其中超出最长连续时长 %d 条；因长轨迹数量不足额外排除 %d 条。\n', ...
    duration_support.BeyondSourceMaxCount, duration_support.AdditionalCapacityRemovedCount);
fprintf(['成功抽取 %d 条连续轨迹；最大时长误差 %.4g ms；' ...
    '网格 CDF 最大差 %.4g；Wasserstein-1 距离 %.4g ms。\n'], ...
    duration_validation.TrackCount, 1000*duration_validation.MaxAbsDurationError_s, ...
    duration_validation.SampledCDFMaxGapOnGrid, 1000*duration_validation.Wasserstein1_s);

%%

% 提取轨迹ID
traj_id = data_200Hz(:,5);

% 统计每个轨迹的点数
[unique_ids,~,ic] = unique(traj_id);
counts = accumarray(ic,1);

% 找到长度 > 2 的轨迹（删除只有2行的）
valid_ids = unique_ids(counts > 2);

% 保留这些轨迹
idx = ismember(traj_id, valid_ids);

data_200Hz_filtered = data_200Hz(idx,:);
data = data_200Hz_filtered;



%
data_smoothed = data;  % 初始化

traj_ids = unique(data(:,5));

for k = 1:length(traj_ids)
    tid = traj_ids(k);

    idx = find(data(:,5) == tid);

    % 按时间排序（保险）
    [~, order] = sort(data(idx,6));
    idx = idx(order);

    x = data(idx,1);
    y = data(idx,2);

    n = length(x);

    % 初始化
    x_new = x;
    y_new = y;

    %
    % 三点滑动平均（中间点）
    
    for i = 2:n-1
        x_new(i) = (x(i-1) + x(i) + x(i+1)) / 3;
        y_new(i) = (y(i-1) + y(i) + y(i+1)) / 3;
    end
    %

    %{
    for i = 3:n-2
        x_new(i) = (x(i-2) + x(i-1) + x(i) + x(i+1) + x(i+2)) / 5;
        y_new(i) = (y(i-2) + y(i-1) + y(i) + y(i+1) + y(i+2)) / 5;
    end
    %}

    % 写回
    data_smoothed(idx,1) = x_new;
    data_smoothed(idx,2) = y_new;
end

data = data_smoothed;


%% ===============================
% 3. 只保存模拟观测轨迹
% data: [x_nm, y_nm, 0, state, trajectory_ID, time_s]
% state: 1为结合态，2为自由态或原退出端点。
%% ===============================

simulation_output_dir = fullfile(simulation_folder, 'outputs');
if ~isfolder(simulation_output_dir)
    mkdir(simulation_output_dir);
end

simulation_file = fullfile(simulation_output_dir, 'simulated_trajectories.mat');
save(simulation_file, 'data', '-v7');

fprintf('已保存 %d 条模拟观测轨迹：%s\n', ...
    numel(unique(data(:,5))), simulation_file);

function [Bnew, info, Texp, support, validation, TexpFull] = ...
    bridge_sample_bound_first(A, B, dt, aTimeScale, N, seed)
% A, B: six columns; column 5 = receptor/track ID, column 6 = time.
% B contains observations at dt seconds, before smoothing/length filtering.
% aTimeScale: seconds per unit of A(:,6); N: number of distinct source IDs.
% TexpFull and Texp contain the full and retained experimental durations.
% Source IDs, absolute times and columns 1:4 are preserved.

validateattributes(A, {'numeric'}, {'2d','real','nonempty','ncols',6});
validateattributes(B, {'numeric'}, {'2d','real','nonempty','ncols',6});
validateattributes(dt, {'numeric'}, {'scalar','real','finite','positive'});
validateattributes(aTimeScale, {'numeric'}, {'scalar','real','finite','positive'});
validateattributes(N, {'numeric'}, {'scalar','integer','positive'});
validateattributes(seed, {'numeric'}, {'scalar','integer','nonnegative','<=',2^32-1});
assert(all(isfinite(A(:,5:6)), 'all') && all(isfinite(B(:,5:6)), 'all'), ...
    'Track IDs and times must be finite.');
A = double(A);
B = sortrows(double(B), [5 6]);
s = RandStream('mt19937ar', 'Seed', seed);

% One first-to-last duration per experimental track.
[~,~,g] = unique(A(:,5));
TexpFull = (accumarray(g,A(:,6),[],@max) - ...
            accumarray(g,A(:,6),[],@min)) * aTimeScale;
assert(all(isfinite(TexpFull)), 'Experimental durations must be finite.');
Tsorted = sort(TexpFull);

% Index the uninterrupted runs for each source ID. A gap ends a run.
first = [1; find(diff(B(:,5)) ~= 0)+1];
last = [first(2:end)-1; size(B,1)];
nSources = numel(first);
if N > nSources
    error('sample_tracks_like_A:InsufficientSources', ...
        'Requested %d distinct receptors but only %d are available.', N, nSources);
end
tracks = cell(nSources,1);
runs = cell(nSources,1);
longestRun = zeros(nSources,1);
sourceDuration = B(last,6) - B(first,6);
tol = max(1e-10,dt*1e-6);
for j = 1:nSources
    tr = B(first(j):last(j),:);
    relativeTime = tr(:,6)-tr(1,6);
    frame = round(relativeTime/dt);
    assert(all(abs(relativeTime-frame*dt) <= tol), ...
        'Source ID %g is not on a dt-spaced time grid.', tr(1,5));
    % Multiple event records may share a frame. Keep the last observation.
    [frame, keep] = unique(frame,'last');
    tracks{j} = tr(keep,:);
    runStart = [1; find(diff(frame) ~= 1)+1];
    runLength = diff([runStart; numel(frame)+1]);
    runs{j} = [runStart, runLength];
    longestRun(j) = max(runLength);
end

% Source support must reach the unrounded target. The extracted duration
% uses the nearest grid interval count, with both endpoint frames included.
requiredPoints = ceil((Tsorted-tol)/dt)+1;
capacity = sort(longestRun,'descend');
capacity = capacity(1:N);
nWithinSourceMax = nnz(requiredPoints <= capacity(1));

% Fix one random quantile per stratum throughout the cutoff search. A cutoff
% is feasible exactly when the descending requests fit the descending source
% capacities. Test complete groups of equal durations at each cutoff.
u = flipud(((0:N-1)' + rand(s,N,1))/N);
cutCounts = [find(diff(Tsorted) > 0); numel(Tsorted)];
cutCounts = cutCounts(cutCounts <= nWithinSourceMax);
lo = 1;
hi = numel(cutCounts);
retainedCount = 0;
while lo <= hi
    mid = floor((lo+hi)/2);
    count = cutCounts(mid);
    indices = min(count,floor(u*count)+1);
    if all(requiredPoints(indices) <= capacity)
        retainedCount = count;
        targetIndices = indices;
        lo = mid+1;
    else
        hi = mid-1;
    end
end
if retainedCount == 0
    error('sample_tracks_like_A:DurationSupport', ...
        ['Even the shortest experimental duration (%.6g s) cannot be ' ...
         'matched with %d distinct simulated receptors.'], Tsorted(1), N);
end
cutoff = Tsorted(retainedCount);
Texp = TexpFull(TexpFull <= cutoff);
support = struct( ...
    'FullTargetMax_s', Tsorted(end), ...
    'SourceMax_s', (capacity(1)-1)*dt, ...
    'RetainedTargetMax_s', cutoff, ...
    'FullTargetCount', numel(Tsorted), ...
    'RetainedTargetCount', retainedCount, ...
    'RemovedTargetCount', numel(Tsorted)-retainedCount, ...
    'RemovedTargetFraction', 1-retainedCount/numel(Tsorted), ...
    'BeyondSourceMaxCount', numel(Tsorted)-nWithinSourceMax, ...
    'AdditionalCapacityRemovedCount', nWithinSourceMax-retainedCount);

target = Tsorted(targetIndices);
minSourcePoints = requiredPoints(targetIndices);
need = round(target/dt)+1;
used = false(nSources,1);
pieces = cell(N,1);
sourceID = zeros(N,1);
selectedSourceDuration = zeros(N,1);
selectedRunDuration = zeros(N,1);
startTime = zeros(N,1);
endTime = zeros(N,1);
maxStepError = zeros(N,1);

% 从长到短分配实验目标时长，优先选择有结合态合法起点的未用源受体。
% 在选定受体的同类合法起点中均匀抽取，保留完整连续窗口。
ranges_by_source = cellfun(@(runs) [runs(:,1),runs(:,1)+runs(:,2)-1], ...
    runs,'UniformOutput',false);
for i = 1:N
    eligible = find(~used & longestRun >= minSourcePoints(i));
    [j,run,startRow] = bridge_choose_bound_first_window( ...
        tracks,ranges_by_source,eligible,double(used),need(i),minSourcePoints(i),s);
    used(j) = true;
    runStart = ranges_by_source{j}(run,1);
    runEnd = ranges_by_source{j}(run,2);
    tr = tracks{j};
    piece = tr(startRow:startRow+need(i)-1,:);
    pieces{i} = piece;
    sourceID(i) = piece(1,5);
    selectedSourceDuration(i) = sourceDuration(j);
    selectedRunDuration(i) = tr(runEnd,6)-tr(runStart,6);
    startTime(i) = piece(1,6);
    endTime(i) = piece(end,6);
    maxStepError(i) = max([0; abs(diff(piece(:,6))-dt)]);
end
Bnew = sortrows(vertcat(pieces{:}),[5 6]);
actual = endTime-startTime;
error_s = actual-target;
info = table(sourceID,target,actual,startTime,endTime,need, ...
    selectedSourceDuration,selectedRunDuration,error_s,maxStepError, ...
    'VariableNames',{'ReceptorID','TargetDuration_s','ActualDuration_s', ...
    'StartTime_s','EndTime_s','PointCount','SourceDuration_s', ...
    'SourceContinuousDuration_s','DurationError_s','MaxTimeStepError_s'});

% Verify the grid span, continuity and unique receptor count.
assert(all(abs(actual-(need-1)*dt) <= 2*tol) && ...
       all(abs(error_s) <= dt/2+2*tol), ...
    'sample_tracks_like_A:DurationMismatch', 'Extracted duration exceeds grid tolerance.');
assert(all(maxStepError <= 2*tol) && ...
       all(selectedRunDuration+3*tol >= target), ...
    'sample_tracks_like_A:DiscontinuousWindow', 'An extracted source window is invalid.');
assert(numel(unique(Bnew(:,5))) == N && size(Bnew,1) == sum(need), ...
    'sample_tracks_like_A:ReceptorCountMismatch', 'Extracted receptor or point counts are invalid.');

% The grid CDF comparison ignores sub-frame rounding. The Wasserstein
% distance uses the original durations and measures the difference in seconds.
targetCDFGap = bridge_bound_duration_distance(Texp,target);
gridCDFGap = bridge_bound_duration_distance(round(Texp/dt),need-1);
[~, wasserstein] = bridge_bound_duration_distance(Texp,actual);
assert(max(targetCDFGap,gridCDFGap) <= 1/N+1e-12, ...
    'sample_tracks_like_A:DistributionMismatch', 'CDF gap exceeds one quantile stratum.');
validation = struct( ...
    'TrackCount', N, ...
    'MaxAbsDurationError_s', max(abs(error_s)), ...
    'MeanAbsDurationError_s', mean(abs(error_s)), ...
    'MaxTimeStepError_s', max(maxStepError), ...
    'TargetCDFMaxGap', targetCDFGap, ...
    'SampledCDFMaxGapOnGrid', gridCDFGap, ...
    'CDFGapLimit', 1/N, ...
    'Wasserstein1_s', wasserstein);
[info,validation] = bridge_describe_sampling_starts(info,validation,pieces);
end

function [maxGap, wasserstein] = bridge_bound_duration_distance(reference, sampled)
[values,~,groups] = unique([reference; sampled]);
weights = [ones(numel(reference),1)/numel(reference); ...
          -ones(numel(sampled),1)/numel(sampled)];
gap = abs(cumsum(accumarray(groups,weights)));
maxGap = max(gap);
wasserstein = sum(gap(1:end-1).*diff(values));
end


function [data, info, target_durations, support, validation, full_durations] = ...
    bridge_sample_bound_first_segments(A, B, dt, time_scale, N, seed, last_physical_id)
% Time-matched pool when distinct source IDs cannot fill the requested pool.
% Based on sample_nonoverlap_segments from pool_multiplier_5_6_segments_20261110.
% 结合态起点优先，同类起点中优先未用源受体；每个受体最多提供两段。
stream = RandStream('mt19937ar','Seed',seed);
[~,~,experimental_id] = unique(A(:,5));
full_durations = (accumarray(experimental_id,A(:,6),[],@max) - ...
    accumarray(experimental_id,A(:,6),[],@min)) * time_scale;

if isempty(B)
    error('duration_sampling:EmptySegmentSource','没有可用于分段采样的源轨迹。');
end
B = sortrows(B,[5 6]);
first = [1; find(diff(B(:,5)) ~= 0)+1];
last = [first(2:end)-1; size(B,1)];
parents = B(first,5);
tracks = cell(numel(parents),1);
free_ranges = cell(numel(parents),1);
largest_original_run = zeros(numel(parents),1);
source_durations = B(last,6)-B(first,6);
tolerance = max(1e-10,dt*1e-6);
for j = 1:numel(parents)
    track = B(first(j):last(j),:);
    relative_time = track(:,6)-track(1,6);
    frame = round(relative_time/dt);
    assert(all(abs(relative_time-frame*dt)<=tolerance), ...
        'Source ID %g is not on the sampling grid.',parents(j));
    [frame, keep] = unique(frame,'last');
    tracks{j} = track(keep,:);
    starts = [1; find(diff(frame) ~= 1)+1];
    ends = [starts(2:end)-1; numel(frame)];
    free_ranges{j} = [starts,ends];
    largest_original_run(j) = max(ends-starts+1);
end

source_max = (max(largest_original_run)-1)*dt;
target_durations = full_durations(full_durations<=source_max+tolerance);
if isempty(target_durations)
    error('duration_sampling:SegmentDurationSupport', ...
        'No experimental target duration fits a continuous source window.');
end
num_targets = numel(target_durations);
num_removed = numel(full_durations)-num_targets;
support = struct('FullTargetMax_s',max(full_durations), ...
    'SourceMax_s',source_max,'RetainedTargetMax_s',max(target_durations), ...
    'FullTargetCount',numel(full_durations),'RetainedTargetCount',num_targets, ...
    'RemovedTargetCount',num_removed,'RemovedTargetFraction',num_removed/numel(full_durations), ...
    'BeyondSourceMaxCount',num_removed,'AdditionalCapacityRemovedCount',0);

sorted_durations = sort(target_durations);
quantile = ((0:N-1)'+rand(stream,N,1))/N;
target = sorted_durations(min(num_targets,floor(quantile*num_targets)+1));
target = target(randperm(stream,N));
points = round(target/dt)+1;
minimum_source_points = ceil((target-tolerance)/dt)+1;
[~,order] = sort(minimum_source_points,'descend');

uses = zeros(numel(parents),1);
observation_id = zeros(N,1);
physical_id = zeros(N,1);
start = zeros(N,1);
finish = zeros(N,1);
start_time = zeros(N,1);
end_time = zeros(N,1);
source_duration = zeros(N,1);
continuous_duration = zeros(N,1);
max_step_error = zeros(N,1);
pieces = cell(N,1);
next_id = last_physical_id;
for i = order(:)'
    can_fit = cellfun(@(ranges) any(ranges(:,2)-ranges(:,1)+1>=minimum_source_points(i)), ...
        free_ranges);
    eligible = find(can_fit & uses<2);
    if isempty(eligible)
        error('duration_sampling:SegmentCapacity', ...
            '无法从可用源轨迹为第 %d/%d 个目标（%.6g 秒）分配不重叠窗口，每个源受体最多两段。', ...
            nnz(observation_id)+1,N,target(i));
    end
    [j,range_index,start(i)] = bridge_choose_bound_first_window( ...
        tracks,free_ranges,eligible,uses,points(i),minimum_source_points(i),stream);
    ranges = free_ranges{j};
    interval = ranges(range_index,:);
    finish(i) = start(i)+points(i)-1;
    ranges(range_index,:) = [];
    leftovers = [interval(1),start(i)-1;finish(i)+1,interval(2)];
    free_ranges{j} = [ranges;leftovers(leftovers(:,1)<=leftovers(:,2),:)];

    physical_id(i) = parents(j);
    observation_id(i) = parents(j);
    if uses(j)>0
        next_id = next_id+1;
        observation_id(i) = next_id;
    end
    uses(j) = uses(j)+1;
    piece = tracks{j}(start(i):finish(i),:);
    piece(:,5) = observation_id(i);
    pieces{i} = piece;
    start_time(i) = piece(1,6);
    end_time(i) = piece(end,6);
    source_duration(i) = source_durations(j);
    continuous_duration(i) = (interval(2)-interval(1))*dt;
    max_step_error(i) = max([0;abs(diff(piece(:,6))-dt)]);
end

data = sortrows(vertcat(pieces{:}),[5 6]);
actual = end_time-start_time;
duration_error = actual-target;
info = table(observation_id,target,actual,start_time,end_time,points,source_duration, ...
    continuous_duration,duration_error,max_step_error,physical_id,start,finish, ...
    'VariableNames',{'ReceptorID','TargetDuration_s','ActualDuration_s','StartTime_s', ...
    'EndTime_s','PointCount','SourceDuration_s','SourceContinuousDuration_s', ...
    'DurationError_s','MaxTimeStepError_s','PhysicalReceptorID','StartRow','EndRow'});
windows = sortrows(info,{'PhysicalReceptorID','StartRow'});
previous = find(diff(windows.PhysicalReceptorID)==0);
assert(all(windows.StartRow(previous+1)>windows.EndRow(previous)), ...
    'duration_sampling:OverlappingSegments','Source time windows overlap.');
assert(numel(unique(data(:,5)))==N && size(data,1)==sum(points));
assert(all(abs(actual-(points-1)*dt)<=2*tolerance) && all(max_step_error<=2*tolerance) && ...
    all(abs(duration_error)<=dt/2+2*tolerance));

target_gap = bridge_bound_duration_distance(target_durations,target);
grid_gap = bridge_bound_duration_distance(round(target_durations/dt),points-1);
[~,wasserstein] = bridge_bound_duration_distance(target_durations,actual);
assert(max(target_gap,grid_gap)<=1/N+1e-12);
validation = struct('TrackCount',N,'MaxAbsDurationError_s',max(abs(duration_error)), ...
    'MeanAbsDurationError_s',mean(abs(duration_error)),'MaxTimeStepError_s',max(max_step_error), ...
    'TargetCDFMaxGap',target_gap,'SampledCDFMaxGapOnGrid',grid_gap,'CDFGapLimit',1/N, ...
    'Wasserstein1_s',wasserstein);
[info,validation] = bridge_describe_sampling_starts(info,validation,pieces);
end


function [source_id, range_id, start_row] = bridge_choose_bound_first_window( ...
    tracks, ranges_by_source, eligible, uses, point_count, minimum_points, stream)
% 对满足目标时长的源窗口，优先选择起点处于结合态的窗口。
% 同类起点中优先使用尚未提供片段的物理受体。
has_bound_start = false(numel(eligible),1);
for q = 1:numel(eligible)
    j = eligible(q);
    ranges = ranges_by_source{j};
    for r = 1:size(ranges,1)
        if ranges(r,2)-ranges(r,1)+1 < minimum_points
            continue
        end
        first = ranges(r,1);
        last = ranges(r,2)-point_count+1;
        if any(tracks{j}(first:last,4)==1)
            has_bound_start(q) = true;
            break
        end
    end
end

bound_first = any(has_bound_start);
if bound_first
    eligible = eligible(has_bound_start);
end
eligible = eligible(uses(eligible)==min(uses(eligible)));
source_id = eligible(randi(stream,numel(eligible)));
ranges = ranges_by_source{source_id};
candidate_starts = cell(size(ranges,1),1);
for r = 1:size(ranges,1)
    if ranges(r,2)-ranges(r,1)+1 < minimum_points
        candidate_starts{r} = zeros(0,1);
        continue
    end
    starts = (ranges(r,1):ranges(r,2)-point_count+1)';
    if bound_first
        starts = starts(tracks{source_id}(starts,4)==1);
    end
    candidate_starts{r} = starts;
end
cumulative = cumsum(cellfun(@numel,candidate_starts));
assert(~isempty(cumulative) && cumulative(end)>0, ...
    'BoundFirstSampling:NoWindow','没有满足起点状态和时长要求的窗口。');
choice = randi(stream,cumulative(end));
range_id = find(choice<=cumulative,1);
previous_count = sum(cellfun(@numel,candidate_starts(1:range_id-1)));
start_row = candidate_starts{range_id}(choice-previous_count);
end

function [info, validation] = bridge_describe_sampling_starts(info, validation, pieces)
% 记录本次入池片段的起点状态，以及片段内部的结合比例。
info.StartBound = cellfun(@(piece) piece(1,4)==1,pieces);
info.BoundPointFraction = cellfun(@(piece) mean(piece(:,4)==1),pieces);
validation.SamplingRule = 'Bound-state starts first; free-state starts when no eligible bound start fits';
validation.BoundStartCount = nnz(info.StartBound);
validation.FreeStartCount = height(info)-validation.BoundStartCount;
validation.BoundStartFraction = validation.BoundStartCount/height(info);
end
