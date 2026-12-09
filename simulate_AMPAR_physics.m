function result = simulate_AMPAR_physics(simulation_options)
% Extracted physical simulator; original diffusion/binding/replacement equations retained.
% No observation sampling, TSSCAN, Slot/foci detection, or fitting.
if nargin < 1, simulation_options = struct; end


% Experimental observation input removed: physical simulation does not use A.


% [修复] 从本脚本目录加载函数和数据；可选参数仅用于重复验证。
simulation_folder = fileparts(mfilename('fullpath'));
addpath(simulation_folder, '-begin');
% [柔性键] 确认调用本独立目录的事件推进函数，避免同名旧函数遮蔽。
assert(strcmpi(which('moving_simulation_new'), ...
    fullfile(simulation_folder, 'moving_simulation_new.m')), '事件函数路径不正确。');

if ~exist('simulation_options', 'var')
    simulation_options = struct;
end

allowed_options = {'seed', 'geometry_seed', 'dt', 'steps', ...
                   'geometry_label', 'N_receptors', ...
                   'bond_rest_length_nm', 'bond_ramp_tau_s', ...
                   'first_bond_immediate', 'draw_geometry'};
assert(isstruct(simulation_options) && isscalar(simulation_options));
assert(all(ismember(fieldnames(simulation_options), allowed_options)), ...
       'Unknown simulation option.');



geometry_seed = 50;
if isfield(simulation_options, 'geometry_seed')
    geometry_seed = simulation_options.geometry_seed;
end
rng(geometry_seed, 'twister')
%% ===============================
% 0. 读取 PDZ 数据（二维）
%% ===============================

%load('PDZ_loc.mat')   % data: [x,y]
%
% [修复] 使用本目录的输入副本，坐标和标签使用相同的筛选条件。
%
input_path = fullfile(simulation_folder, 'data', 'All_loc_data_36_projection_loc.mat');
load(input_path, 'projection_loc')
raw_projection_loc = projection_loc;
keep = projection_loc(:,1) ~= 4;
points = projection_loc(keep,2:4);  % x y z

labels = projection_loc(keep,1);    % 1: GluA1，2: PSD-95，6: SAP102
%}

%{
input_path = fullfile(simulation_folder, '蛋白定位01');
load(input_path, 'All_loc_data')
raw_projection_loc = All_loc_data;
keep = All_loc_data(:,1) ~= 6;
points = All_loc_data(keep,2:4);  % x y z

labels = All_loc_data(keep,1);    % 1: GluA1，2: PSD-95，6: SAP102
%}

[coeff, score, latent] = pca(points);

% 最大二维投影坐标
proj2D = score(:,1:2);

x2 = proj2D(:,1);
y2 = proj2D(:,2);
idx1 = labels == 1;   % GluA1
idx2 = labels == 2;   % PSD95

projection_loc = [labels,proj2D];


%
% [修复] 明确沿用原来的标签 1（GluA1），不擅自替换为 PSD-95。
geometry_label = 1;
if isfield(simulation_options, 'geometry_label')
    geometry_label = simulation_options.geometry_label;
end
PSD_idx = labels == geometry_label;
PSD_data = proj2D(PSD_idx,1:2);



%



coords = PSD_data(:,1:2);   % 直接二维坐标
N = size(coords,1);
assert(N >= 3, 'Not enough coordinates for the selected geometry label.');

x = coords(:,1);
y = coords(:,2);

%% ===============================
% 1 构建二维网格
%% ===============================

xmin = min(x);
xmax = max(x);

ymin = min(y);
ymax = max(y);
assert(xmax > xmin && ymax > ymin, 'Degenerate geometry.');

Nx = 1000;
Ny = 1000;

x_scale = xmax - xmin;
y_scale = ymax - ymin;

xgrid = linspace(xmin - x_scale/3, xmax + x_scale/3, Nx);
ygrid = linspace(ymin - y_scale/3, ymax + y_scale/3, Ny);

[X,Y] = meshgrid(xgrid, ygrid);

grid_points = [X(:), Y(:)];

%% ===============================
% 2 KDE 密度估计
%% ===============================

density = ksdensity(coords, grid_points);

density = reshape(density, Ny, Nx);

%% ===============================
% 3 可视化 density
%% ===============================
%{
figure
imagesc(xgrid, ygrid, density)

axis xy
axis equal
colormap hot
colorbar

title('PDZ Probability Density')
xlabel('X')
ylabel('Y')

%% ===============================
% 4 density 分布直方图
%% ===============================

figure
histogram(density(:),50)

xlabel('Density value')
ylabel('Frequency')
title('Histogram of density values')
%}
%% ===============================
% 5 75% 非零密度阈值（与原代码实际取值一致）
%% ===============================

nonzero_density = density(density > 0);

kde_percentile = 75;
thr = prctile(nonzero_density, kde_percentile);

%% ===============================
% 6 构建 PSD mask
%% ===============================

mask = density > thr;

% 填充空洞
mask = imfill(mask, 'holes');

% 保留最大连通区域
cc = bwconncomp(mask);
assert(cc.NumObjects > 0, 'Empty diffusion region.');

numPixels = cellfun(@numel, cc.PixelIdxList);

[~, idx] = max(numPixels);

mask_final = false(size(mask));
mask_final(cc.PixelIdxList{idx}) = true;

%% ===============================
% 7 提取边界
%% ===============================

B = bwboundaries(mask_final);

boundary = B{1};

bx = xgrid(boundary(:,2));
by = ygrid(boundary(:,1));

% [修复] 显式转为列向量，保证边界坐标为 N×2。
bx = bx(:);
by = by(:);
PDZ_boundary = [bx, by];

%% ===============================
% 8 可视化边界
%% ===============================
%
if isfield(simulation_options,'draw_geometry') && simulation_options.draw_geometry
figure
hold on

imagesc(xgrid, ygrid, density)

axis xy
axis equal

colormap hot
colorbar

scatter(coords(:,1), coords(:,2), 5, 'w')

plot(bx, by, 'c', 'LineWidth', 3)

title('PDZ Density Boundary')

hold off
end
%}
%% ===============================
% 9 点在 PSD 内外分类
%% ===============================

[inPDZ, onPDZ] = inpolygon(coords(:,1), coords(:,2), bx, by);

PDZ_inside  = coords(inPDZ,:);
PDZ_outside = coords(~inPDZ,:);

num_inside  = size(PDZ_inside,1);
num_outside = size(PDZ_outside,1);

disp(['PDZ inside boundary: ', num2str(num_inside)])
disp(['PDZ outside boundary: ', num2str(num_outside)])



%{

%% ===============================
% 11 在 PSD mask 内随机生成结合位点
%% ===============================


PDZ_N_total = 2000;

% mask 内所有合法位置
mask_idx = find(mask_final);

% 均匀随机抽样（无放回）
idx_select = randperm(length(mask_idx), PDZ_N_total);

rand_idx = mask_idx(idx_select);

x_rand = X(rand_idx);
y_rand = Y(rand_idx);

obs_PDZ = [x_rand, y_rand, zeros(PDZ_N_total,2)];
%}

%

%% ===============================
% 11 基于真实PSD点生成局部binding sites
%% ===============================

%R_bind = 6;          % 半径 3 nm（修正原注释）
%N_per_PSD = 2;       % 每个PSD周围生成3个点

%
%% ===============================
% 11 每个PSD中心生成一对结合位点
% 两点间距为3~6 nm，PSD中心为两点中点
%% ===============================

pair_distance_min = 3;    % 两个位点之间的最小距离，nm
pair_distance_max = 6;    % 两个位点之间的最大距离，nm
N_per_PSD = 2;           % 每个PSD固定生成两个位点

assert(pair_distance_min > 0 && ...
       pair_distance_max >= pair_distance_min, ...
       '两点间距必须满足 0 < 最小值 <= 最大值。');

% 保留原变量，兼容后面的保存代码
% 这里表示位点到PSD中心的距离范围
R_bind_min = pair_distance_min / 2;
R_bind = pair_distance_max / 2;

% 使用PSD95定位点作为中心
PSD95_points = proj2D(labels == 2, 1:2);

% 保留扩散区域内及边界上的PSD95中心
[in_psd95, on_psd95] = inpolygon( ...
    PSD95_points(:,1), PSD95_points(:,2), bx, by);

PSD_points = PSD95_points(in_psd95 | on_psd95, :);
N_PSD = size(PSD_points, 1);

binding_sites = zeros(N_PSD * N_per_PSD, 2);
max_attempts = 10000;

for i = 1:N_PSD

    center = PSD_points(i,:);
    valid = false;

    for attempts = 1:max_attempts

        % 随机选择两点连线方向
        theta = 2*pi*rand;
        direction = [cos(theta), sin(theta)];

        % 两点间距在指定范围内均匀抽样
        pair_distance = pair_distance_min + ...
            (pair_distance_max - pair_distance_min)*rand;

        % 成对生成，PSD中心始终是两点中点
        half_offset = (pair_distance/2) * direction;

        candidate_sites = [center - half_offset;
                           center + half_offset];

        % 两个位点必须同时位于扩散区域内或边界上
        [in_sites, on_sites] = inpolygon( ...
            candidate_sites(:,1), candidate_sites(:,2), bx, by);

        if all(in_sites | on_sites)

            % 第i个PSD对应第2i-1行和第2i行
            rows = (2*i-1):(2*i);
            binding_sites(rows,:) = candidate_sites;

            valid = true;
            break;
        end
    end

    if ~valid
        error(['第%d个PSD中心附近无法生成符合条件的位点对。' ...
               '请检查该中心附近的区域形状或两点间距。'], i);
    end
end


%% ======是否引入LTP=======
%{
%% ===============================
% LTP：在原扩散区域内追加指定数量的 PSD95 中心
% 每个新增中心生成两个 PDZ 位点，沿用原来的成对生成规则。
% 原有 PSD95、PDZ 坐标以及扩散边界保持不变。
%% ===============================

% ---------- 只需在这里设置新增数量 ----------
LTP_add_PSD95 = 60;       % 新增 PSD95 中心数；设为 0 表示不增加
LTP_geometry_seed = 20261019;  % 新增结构的随机种子

validateattributes(LTP_add_PSD95, {'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});

validateattributes(LTP_geometry_seed, {'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative','<',2^32});

assert(N_per_PSD == 2, ...
    '当前追加代码要求每个 PSD95 中心生成两个 PDZ 位点。');

% 记录追加前的数量
LTP_base_PSD95_count = size(PSD_points, 1);
LTP_base_PDZ_count   = size(binding_sites, 1);

assert(LTP_base_PDZ_count == 2 * LTP_base_PSD95_count, ...
    '原有 PSD95 中心数与 PDZ 位点数不满足一对二关系。');

% 独立随机数流，不消耗主程序的全局随机数序列
LTP_stream = RandStream('mt19937ar', ...
    'Seed', LTP_geometry_seed);

% 当前扩散区域的包围盒，仅用于提出候选坐标
LTP_xmin = min(bx);
LTP_xmax = max(bx);
LTP_ymin = min(by);
LTP_ymax = max(by);

assert(all(isfinite([LTP_xmin, LTP_xmax, ...
                     LTP_ymin, LTP_ymax])) && ...
       LTP_xmax > LTP_xmin && LTP_ymax > LTP_ymin, ...
       '扩散区域边界无效。');

% 预分配新增中心及新增位点
LTP_added_PSD95 = zeros(LTP_add_PSD95, 2);
LTP_added_PDZ   = zeros(2 * LTP_add_PSD95, 2);

% 每个中心最多尝试的候选位置数
LTP_max_center_trials = 100000;

% 每个候选中心的位点对尝试次数沿用原程序
LTP_max_pair_trials = max_attempts;

for LTP_i = 1:LTP_add_PSD95

    LTP_accepted = false;

    for LTP_center_try = 1:LTP_max_center_trials

        % 1. 在包围盒内均匀提出一个候选 PSD95 中心
        LTP_center = [ ...
            LTP_xmin + (LTP_xmax - LTP_xmin) * rand(LTP_stream), ...
            LTP_ymin + (LTP_ymax - LTP_ymin) * rand(LTP_stream)];

        % 2. 中心必须位于原扩散区域内或边界上
        [LTP_center_in, LTP_center_on] = inpolygon( ...
            LTP_center(1), LTP_center(2), bx, by);

        if ~(LTP_center_in || LTP_center_on)
            continue;
        end

        % 3. 按原规则，在这个中心周围生成 PDZ 位点对
        for LTP_pair_try = 1:LTP_max_pair_trials

            % 连线方向均匀随机
            LTP_theta = 2*pi*rand(LTP_stream);
            LTP_direction = [cos(LTP_theta), sin(LTP_theta)];

            % 位点间距沿用原参数，目前为 3~6 nm
            LTP_pair_distance = pair_distance_min + ...
                (pair_distance_max - pair_distance_min) * ...
                rand(LTP_stream);

            % 两个位点关于 PSD95 中心对称
            LTP_half_offset = ...
                (LTP_pair_distance / 2) * LTP_direction;

            LTP_candidate_sites = [ ...
                LTP_center - LTP_half_offset; ...
                LTP_center + LTP_half_offset];

            % 两个位点也必须同时位于原扩散区域内或边界上
            [LTP_sites_in, LTP_sites_on] = inpolygon( ...
                LTP_candidate_sites(:,1), ...
                LTP_candidate_sites(:,2), bx, by);

            if all(LTP_sites_in | LTP_sites_on)

                LTP_added_PSD95(LTP_i,:) = LTP_center;

                LTP_rows = (2*LTP_i - 1):(2*LTP_i);
                LTP_added_PDZ(LTP_rows,:) = LTP_candidate_sites;

                LTP_accepted = true;
                break;
            end
        end

        if LTP_accepted
            break;
        end

        % 此中心若无法生成合法位点对，则重新抽取中心。
    end

    if ~LTP_accepted
        error('LTP:PlacementFailed', ...
            ['无法为第 %d 个新增 PSD95 中心生成合法 PDZ 位点对。' ...
             '请检查扩散区域形状和位点间距。'], LTP_i);
    end
end

% 全部成功后再统一追加，原有坐标及其排列顺序保持不变
PSD_points   = [PSD_points; LTP_added_PSD95];
binding_sites = [binding_sites; LTP_added_PDZ];

% 更新中心总数；后面的原代码会更新 PDZ_N_total 和 obs_PDZ
N_PSD = size(PSD_points, 1);

assert(N_PSD == LTP_base_PSD95_count + LTP_add_PSD95, ...
    '新增 PSD95 数量不符合要求。');

assert(size(binding_sites,1) == ...
       LTP_base_PDZ_count + 2*LTP_add_PSD95, ...
       '新增 PDZ 数量不符合要求。');

% 保存本次结构改变的信息，便于后续追溯
LTP_info = struct( ...
    'AddedPSD95Count', LTP_add_PSD95, ...
    'AddedPDZCount', 2*LTP_add_PSD95, ...
    'BasePSD95Count', LTP_base_PSD95_count, ...
    'BasePDZCount', LTP_base_PDZ_count, ...
    'TotalPSD95Count', N_PSD, ...
    'TotalPDZCount', size(binding_sites,1), ...
    'GeometrySeed', LTP_geometry_seed, ...
    'PairDistanceMin_nm', pair_distance_min, ...
    'PairDistanceMax_nm', pair_distance_max);

fprintf('[LTP] PSD95 中心：%d + %d = %d\n', ...
    LTP_base_PSD95_count, LTP_add_PSD95, N_PSD);

fprintf('[LTP] PDZ 位点：%d + %d = %d\n', ...
    LTP_base_PDZ_count, 2*LTP_add_PSD95, size(binding_sites,1));


%}
%%

PDZ_N_total = size(binding_sites, 1);

% [修复] 位点只生成一次。第i对始终为第2i-1、2i行，禁止再用旧圆环采样覆盖。
pair_distances_nm = vecnorm( ...
    binding_sites(1:2:end,:) - binding_sites(2:2:end,:), 2, 2);
pair_midpoint_errors_nm = vecnorm( ...
    (binding_sites(1:2:end,:) + binding_sites(2:2:end,:))/2 - PSD_points, 2, 2);
assert(all(pair_distances_nm >= pair_distance_min - 1e-9 & ...
           pair_distances_nm <= pair_distance_max + 1e-9), ...
    '同一PSD的结合位点对间距超出设定范围。');
assert(all(pair_midpoint_errors_nm <= 1e-9), ...
    '结合位点对的中点与所属PSD中心不一致。');


%
%% ===== 可选：PSD95 按概率开放 =====
PSD95_open_probability = 0.5;   % 每个 PSD95 独立开放的概率
PSD95_open_seed = 20261119;     % 开放状态的独立随机种子

validateattributes(PSD95_open_probability, {'numeric'}, ...
    {'scalar','real','finite','>=',0,'<=',1});
validateattributes(PSD95_open_seed, {'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative','<',2^32});
assert(N_per_PSD == 2 && size(binding_sites,1) == N_PSD*N_per_PSD, ...
    'PSD95 与成对结合位点的数量不一致。');

% 保存全部中心和原位点，便于追溯对应关系。
PSD95_all_points = PSD_points;
PSD95_all_binding_sites = binding_sites;

% 每个 PSD95 抽一次，其两个结合位点一起开放或关闭。
PSD95_open_stream = RandStream('mt19937ar','Seed',PSD95_open_seed);
PSD95_is_open = rand(PSD95_open_stream,N_PSD,1) < PSD95_open_probability;
PSD95_open_ids = find(PSD95_is_open);
PSD95_open_count = numel(PSD95_open_ids);
PSD95_open_site_mask = repelem(PSD95_is_open,N_per_PSD,1);

assert(PSD95_open_count > 0, 'PSD95Opening:NoOpenPSD95', ...
    '本次所有 PSD95 都关闭；当前原脚本要求至少保留一个开放 PSD95。');

% 后续仅使用开放 PSD95 的结合位点。
binding_sites = binding_sites(PSD95_open_site_mask,:);
PDZ_N_total = size(binding_sites,1);

% 每个新位点编号对应的原 PSD95 编号。
PDZ_parent_PSD95_id = repelem(PSD95_open_ids,N_per_PSD,1);

fprintf('[PSD95开放] 概率 %.3f；开放 %d/%d 个 PSD95；可结合位点 %d 个。\n', ...
    PSD95_open_probability,PSD95_open_count,N_PSD,PDZ_N_total);
%}



obs_PDZ = [binding_sites, zeros(PDZ_N_total,2)];
initial_obs_PDZ = obs_PDZ;

% [柔性键] 每个位点独立保存键历史；未占用为NaN，不改变obs_PDZ原四列含义。
bond_birth_time = nan(PDZ_N_total,1);
bond_alpha0 = nan(PDZ_N_total,1);
initial_bond_birth_time = bond_birth_time;
initial_bond_alpha0 = bond_alpha0;


simulation_seed = 1;
if isfield(simulation_options, 'seed')
    simulation_seed = simulation_options.seed;
end
rng(simulation_seed, 'twister');

%% ================= 1.AMPAR位置生成 =================
AMPAR_N = 93;
AMPAR_radius = 5;
R_bound = 5;
kon = 200;
koff =10;
dt = 0.001;
k_bind = 800;                     % s^-1，拉紧后每条键的有效回复率
% [柔性键] 新增可调参数：位于原物理参数段，其他物理参数保留原值。
bond_rest_length_nm = 0.5;          % nm，距离不超过此值时，该键不产生牵引
bond_ramp_tau_s = 0.1;          % s，新增键的增强时间常数；0表示立即全强度
first_bond_immediate = false;   % true：首键立即全强度；false：首键与第二键一样从0渐强
% [首键选项] 只控制化学结合后的牵引增强；结合时刻仍由原kon计时器决定。
bound_upper = 2;
D1 = 10000;      % 全局扩散系数
D2 = 4000;
%D2 = 0;

t_tol = 3000;

% [修复] 默认参数仍在原位置逐行定义；可选覆盖用于测试种子/步长。
if isfield(simulation_options, 'dt')
    dt = simulation_options.dt;
end
if isfield(simulation_options, 'steps')
    t_tol = simulation_options.steps;
end
if isfield(simulation_options, 'N_receptors')
    AMPAR_N = simulation_options.N_receptors;
end
% [柔性键] 沿用原可选覆盖写法；普通运行直接修改上方三个赋值即可。
if isfield(simulation_options, 'bond_rest_length_nm')
    bond_rest_length_nm = simulation_options.bond_rest_length_nm;
end
if isfield(simulation_options, 'bond_ramp_tau_s')
    bond_ramp_tau_s = simulation_options.bond_ramp_tau_s;
end
if isfield(simulation_options, 'first_bond_immediate')
    first_bond_immediate = simulation_options.first_bond_immediate;
end
validateattributes(bond_rest_length_nm, {'numeric'}, {'scalar','real','finite','nonnegative'});
validateattributes(bond_ramp_tau_s, {'numeric'}, {'scalar','real','finite','nonnegative'});
validateattributes(first_bond_immediate, {'logical','numeric'}, {'scalar','real','finite','binary'});
first_bond_immediate = logical(first_bond_immediate);

validateattributes(dt, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
validateattributes(t_tol, {'numeric'}, {'scalar', 'integer', 'positive'});
validateattributes(AMPAR_N, {'numeric'}, {'scalar', 'integer', 'positive'});
target_active_count = AMPAR_N;

in_t = zeros(AMPAR_N,length(obs_PDZ(:,1)));

BASE = 1e6;
assert(PDZ_N_total > 0 && PDZ_N_total < BASE, 'Invalid number of binding sites.');



AMPAR_pos   = zeros(AMPAR_N,2);
AMPAR_state = zeros(AMPAR_N,1);  % 绑定状态


frac_on_PDZ = 0;

N_on_PDZ = round(frac_on_PDZ * AMPAR_N);

is_PDZ_anchor = false(AMPAR_N,1);

is_PDZ_anchor(randperm(AMPAR_N, N_on_PDZ)) = true;

% =========================================================
% AMPAR 初始位置生成
% 规则：
% 1. 优先随机尝试 binding sites
% 2. 若所有 binding sites 都因 steric hindrance 无法放置
%    则退化为 PSD 内随机不重叠分布
% =========================================================

for i = 1:AMPAR_N

    valid = false;

    attempts = 0;

    while ~valid && attempts < 10000

        % =================================================
        % 情况1：优先尝试 binding sites
        % =================================================
        if is_PDZ_anchor(i)

            PDZ_xy = obs_PDZ(:,1:2);

            % ===== 所有 binding site 随机顺序 =====
            candidate_idx = randperm(size(obs_PDZ,1));

            placed = false;

            % =================================================
            % 逐个尝试 binding site
            % =================================================
            for jj = 1:length(candidate_idx)

                pdz_try = candidate_idx(jj);

                pos = PDZ_xy(pdz_try,:);

                % ===== steric exclusion =====
                if i > 1

                    d_amp = vecnorm(AMPAR_pos(1:i-1,:) - pos, 2, 2);

                    if any(d_amp < 2 * AMPAR_radius)
                        continue
                    end
                end

                % ===== 成功放置 =====
                new_pos = pos;

                % [修复] 此处不再只初始化单个位点的计时器。
                % 成功保存位置后，再为全部范围内位点独立初始化。

                placed = true;

                break
            end

            % =================================================
            % 所有 binding site 都无法放置
            % → 改为 PSD 随机分布
            % =================================================
            if ~placed

                is_PDZ_anchor(i) = false;

                attempts = attempts + 1;

                continue
            end

        % =================================================
        % 情况2：PSD 内随机分布
        % =================================================
        else

            mask_idx = find(mask_final);

            idx_rand = mask_idx(randi(numel(mask_idx)));

            new_pos = [X(idx_rand), Y(idx_rand)];

            if ~inpolygon(new_pos(1), new_pos(2), bx, by)
                attempts = attempts + 1;
                continue
            end

            % ===== 避免靠近 binding site =====
            d_pdz = vecnorm(obs_PDZ(:,1:2) - new_pos, 2, 2);

            if any(d_pdz < R_bound)

                attempts = attempts + 1;

                continue
            end
        end

        % =================================================
        % 最终 steric exclusion 检查
        % =================================================
        if i > 1

            d_amp = vecnorm(AMPAR_pos(1:i-1,:) - new_pos, 2, 2);

            if any(d_amp < 2 * AMPAR_radius)

                attempts = attempts + 1;

                continue
            end
        end

        % =================================================
        % 保存位置
        % =================================================
        AMPAR_pos(i,:) = new_pos;

        AMPAR_state(i) = 0;

        % [修复] 所有符合捕获距离的位点使用相互独立的指数计时器。
        d_pdz = vecnorm(obs_PDZ(:,1:2) - new_pos, 2, 2);
        pdz_ids = find(d_pdz <= R_bound & obs_PDZ(:,3) == 0);
        in_t(i,pdz_ids) = max(realmin, exprnd(1/kon, 1, numel(pdz_ids)));

        valid = true;

        attempts = attempts + 1;
    end

    % =====================================================
    % 若仍失败
    % =====================================================
    if ~valid

        error('无法生成足够不重叠的 AMPAR 位置，请检查PSD大小或AMPAR密度');

    end
end


% [修复] 记录初始状态和随机数状态，用于复核与重复验证。
initial_AMPAR_position_with_state = [AMPAR_pos, AMPAR_state];
initial_in_t = in_t;
initial_rng_state = rng;

t=1;
AMPAR_N = size(AMPAR_pos,1);
trajectories_all = cell(AMPAR_N,1);

%% ===== 计算自由扩散后的新位置 =====

sigma = sqrt(2*dt * (D1*(AMPAR_state==0) + D2*(AMPAR_state~=0)));
dx = sigma(:) .* randn(AMPAR_N,1);
dy = sigma(:) .* randn(AMPAR_N,1);
AMPAR_new_pos = AMPAR_pos + [dx, dy];

% ===== 构建data矩阵 =====
data = zeros(AMPAR_N,6);
data(:,1:2) = AMPAR_pos;        % 初始位置
data(:,3:4) = AMPAR_new_pos;    % 扩散更新位置
data(:,5) = AMPAR_radius;       % AMPAR半径
data(:,6) = AMPAR_state;        % 结合状态初始化

% [修复] 保留 while 主循环，补全第 1000 步；诊断不改变动力学。
event_log = zeros(0,6);
% [柔性键] 附加键事件日志：[绝对时间,事件类型,受体,位点,birth_time,alpha0,事件时alpha]。
bond_event_log = zeros(0,7);
active_count_history = zeros(t_tol,1);
min_distance_history = zeros(t_tol,1);
step_event_iterations = zeros(t_tol,1);
birth_count = 0;
exit_count = 0;
birth_anchor_requested = 0;
birth_anchor_placed    = 0;
birth_random_placed    = 0;
simulation_timer = tic;

while t <= t_tol
    % [柔性键] 明确传入步起点及按位点编号保存的键历史，不使用全局变量。
    t_global = (t-1) * dt;
    [trajectories,now_AMPAR_position_with_state,obs_PDZ_new,in_t,step_info, ...
        bond_birth_time,bond_alpha0] = ...
        moving_simulation_new(data, obs_PDZ, dt, R_bound, kon, koff, ...
                              D1, BASE, bound_upper, in_t, k_bind, D2, ...
                              bond_rest_length_nm, bond_ramp_tau_s, ...
                              bond_birth_time, bond_alpha0, t_global, ...
                              first_bond_immediate);

    % [修复] 补充受体前即使用当前步的位点占用状态。
    obs_PDZ = obs_PDZ_new;

    t_global = (t-1) * dt;

    step_info.events(:,1) = step_info.events(:,1) + t_global;
    event_log = [event_log; step_info.events];
    bond_event_log = [bond_event_log; step_info.bond_events]; % 已使用绝对时间，不再累加。
    step_event_iterations(t) = step_info.iterations;

    % [修复] 先统一标记本步全部离域自由受体，补充时只避让活动受体。
    in_region = inpolygon(now_AMPAR_position_with_state(:,1), ...
                          now_AMPAR_position_with_state(:,2), bx, by);
    exited = ~in_region & now_AMPAR_position_with_state(:,3) == 0;
    now_AMPAR_position_with_state(exited,3) = -1;
    in_t(exited,:) = 0;
    exit_count = exit_count + nnz(exited);

    for i = 1:numel(trajectories)

        traj = trajectories{i};

        if ~isempty(trajectories_all{i})
            traj = traj(2:end,:);
        end

        traj(:,3) = traj(:,3) + t_global;

        trajectories_all{i} = [trajectories_all{i}; traj];

        if exited(i)
            % [修复] 当前步末立即记录退出；旧受体永久冻结，不再参与反应。
            trajectories_all{i}(end+1,:) = ...
                [now_AMPAR_position_with_state(i,1:2), t*dt, -1];

                        % ===== [修改] 补充受体改为与初始放置一致的 50/50 两分支 =====
            % 分支在本次补充开始时一次性决定；锚定分支若找不到可用位点，
            % 则本次降级为随机分支（对应初始化中 is_PDZ_anchor(i) = false 的行为）。
            anchor_this = (rand < frac_on_PDZ);
            if anchor_this
                birth_anchor_requested = birth_anchor_requested + 1;   % 可选计数
            end

            valid = false;
            attempts = 0;

            while ~valid && attempts < 10000

                % 只有仍然活跃的受体（state >= 0）才是空间障碍
                active = now_AMPAR_position_with_state(:,3) >= 0;
                active_xy = now_AMPAR_position_with_state(active,1:2);

                if anchor_this

                    % ---------- 锚定分支：精确放在一个空闲结合位点上 ----------
                    candidate_idx = randperm(size(obs_PDZ,1));
                    placed = false;

                    for jj = 1:numel(candidate_idx)

                        pdz_try = candidate_idx(jj);

                        % 位点必须空闲。t=0 时全体位点都空闲，所以原初始化不需要这条；
                        % 补充时位点可能已被占用，放上去会出现两个受体同点。
                        if obs_PDZ(pdz_try,3) ~= 0
                            continue
                        end

                        cand_pos = obs_PDZ(pdz_try,1:2);

                        % 与所有活跃受体保持 2*AMPAR_radius 的 steric exclusion
                        if any(vecnorm(active_xy - cand_pos, 2, 2) < 2*AMPAR_radius)
                            continue
                        end

                        new_pos = cand_pos;
                        placed = true;
                        break
                    end

                    if ~placed
                        % 没有任何可用位点：本次降级为随机分支
                        anchor_this = false;
                        attempts = attempts + 1;
                        continue
                    end

                else

                    % ---------- 随机分支：均匀撒点，且离每个位点 >= R_bound ----------
                    mask_idx = find(mask_final);

                    idx_rand = mask_idx(randi(numel(mask_idx)));
                    new_pos = [X(idx_rand), Y(idx_rand)];

                    if ~inpolygon(new_pos(1), new_pos(2), bx, by)
                        attempts = attempts + 1;
                        continue
                    end

                    d_pdz = vecnorm(obs_PDZ(:,1:2) - new_pos, 2, 2);

                    % [修改] 原补充分支缺这条约束（被注释掉了），现在补上
                    if any(d_pdz < R_bound)
                        attempts = attempts + 1;
                        continue
                    end
                end

                % ---------- 公共的 steric exclusion ----------
                if any(vecnorm(active_xy - new_pos, 2, 2) < 2*AMPAR_radius)
                    attempts = attempts + 1;
                    continue
                end

                % ---------- 保存位置，并对空闲且在捕获范围内的位点武装计时器 ----------
                new_AMPAR_pos = new_pos;
                new_AMPAR_state = 0;

                d_pdz = vecnorm(obs_PDZ(:,1:2) - new_pos, 2, 2);
                pdz_ids = find(d_pdz <= R_bound & obs_PDZ(:,3) == 0);

                in_t(end+1,:) = 0;
                if ~isempty(pdz_ids)
                    in_t(end,pdz_ids) = max(realmin, exprnd(1/kon, 1, numel(pdz_ids)));
                end

                if anchor_this
                    birth_anchor_placed = birth_anchor_placed + 1;     % 可选计数
                else
                    birth_random_placed = birth_random_placed + 1;     % 可选计数
                end

                valid = true;
                attempts = attempts + 1;
            end
            % [修复] 采样失败必须终止，不能复用上一受体的旧位置。
            if ~valid
                error('尝试10000次后仍无法补充非重叠受体，请检查区域和密度');
            end

            new_AMPAR_position_with_state = [new_AMPAR_pos,new_AMPAR_state];
            now_AMPAR_position_with_state = [now_AMPAR_position_with_state;new_AMPAR_position_with_state];
            trajectories_all{end+1,1} = [new_AMPAR_position_with_state(:,1:2),t*dt,new_AMPAR_position_with_state(:,3)];
            birth_count = birth_count + 1;
            data=[];
        end
    end
    % [修复] 每步检查状态、计时器、位点所有权、数量守恒与非重叠。
    metrics = validate_simulation_state(now_AMPAR_position_with_state, ...
        obs_PDZ, in_t, BASE, bound_upper, R_bound, AMPAR_radius, target_active_count);
    active_count_history(t) = metrics.active_count;
    min_distance_history(t) = metrics.min_distance;

    % =================================================
    % 4️⃣ 构造下一步扩散 data
    % =================================================
    N = size(now_AMPAR_position_with_state,1);
    next_pos = zeros(N,2);

    for i = 1:N
        state = now_AMPAR_position_with_state(i,3);

        if state == 0
            D = D1;
            x_F = [0,0];
        elseif state == -1
            D = 0;
            x_F = [0,0];

            % [修复] 退出受体直接保持原位置，也不再消耗扩散随机数。
            next_pos(i,:) = now_AMPAR_position_with_state(i,1:2);
            continue
        else
            D = D2;
   
            now_bound_encode = now_AMPAR_position_with_state(i,3);
            % [修复] 用整数除法展开位点编码，避免 log 边界误差。
            pairs = [];
            while now_bound_encode > 0
                pairs(end+1) = mod(now_bound_encode, BASE);
                now_bound_encode = floor(now_bound_encode / BASE);
            end
            % [柔性键] 原受力位置：原先x_F=sum(position-bound_sites,1)。
            % 现在每条键按自身距离、松弛长度和键龄计算，再直接求和。
            % 此处正在构造下一步目标，当前绝对时间为本步结束时刻t*dt。
            x_F = [0,0];
            for jj = 1:length(pairs)
                j = pairs(jj);
                delta_j = now_AMPAR_position_with_state(i,1:2) - obs_PDZ(j,1:2);
                r_j = norm(delta_j);
                extension_j = max(r_j - bond_rest_length_nm, 0);

                if bond_ramp_tau_s == 0
                    alpha_j = 1;
                else
                    bond_age_j = max(t*dt - bond_birth_time(j), 0);
                    alpha_j = 1 - (1-bond_alpha0(j)) * exp(-bond_age_j/bond_ramp_tau_s);
                end

                if r_j > bond_rest_length_nm && r_j > 0
                    if bond_rest_length_nm == 0
                        x_F = x_F + alpha_j * delta_j;
                    else
                        x_F = x_F + alpha_j * extension_j * delta_j / r_j;
                    end
                end
            end

        end
        next_pos(i,:) = now_AMPAR_position_with_state(i,1:2) + sqrt(2*D*dt) * randn(1,2) - k_bind * x_F * dt;
    end

    if mod(t, max(1,round(t_tol/10))) == 0
        fprintf('Step %d/%d, active=%d, trajectories=%d, events=%d\n', ...
                t, t_tol, metrics.active_count, numel(trajectories_all), size(event_log,1));
    end

    t = t+1;
    data(:,1:2) = now_AMPAR_position_with_state(:,1:2);
    data(:,3:4) = next_pos;
    data(:,5)   = AMPAR_radius;
    data(:,6)   = now_AMPAR_position_with_state(:,3);

    obs_PDZ = obs_PDZ_new;

end

% [修复] 保留供保存入口使用的完整运行信息；不在主脚本内混入绘图或 slot 分析。
final_rng_state = rng;
simulation_elapsed_seconds = toc(simulation_timer);
simulation_metadata = struct('version', '2026_10_7_fixed', ...
    'geometry_label', geometry_label, ...
    'geometry_seed', geometry_seed, ...
    'simulation_seed', simulation_seed, ...
    'duration_s', t_tol*dt, ...
    'input_path', input_path, ...
    'boundary_model', 'free endpoint exit + uniform interior replacement', ...
    'binding_model', 'capture-zone exponential on; independent slack bonds; selectable first-bond ramp; second-bond ramp; exponential off', ...
    'bond_rest_length_nm', bond_rest_length_nm, ...
    'bond_ramp_tau_s', bond_ramp_tau_s, ...
    'first_bond_immediate', first_bond_immediate, ...
    'first_bond_alpha0', double(first_bond_immediate), 'additional_bond_alpha0', 0);

fprintf('Finished %.6f s: %d trajectories, %d births, %d exits (%.2f wall seconds).\n', ...
        t_tol*dt, numel(trajectories_all), birth_count, exit_count, simulation_elapsed_seconds);

fprintf(['补充放置诊断: 请求锚定 %d 次, 实际锚定 %d 次 (%.1f%%), ' ...
         '随机分支 %d 次\n'], ...
    birth_anchor_requested, birth_anchor_placed, ...
    100*birth_anchor_placed/max(1,birth_anchor_placed+birth_random_placed), ...
    birth_random_placed);


% Explicit result fields avoid leaking geometric scratch variables.
result = struct;
result.trajectories_all = trajectories_all;
result.obs_PDZ = obs_PDZ;
result.bx = bx;
result.by = by;
result.dt = dt;
result.D1 = D1;
result.D2 = D2;
result.kon = kon;
result.koff = koff;
result.k_bind = k_bind;
result.R_bound = R_bound;
result.AMPAR_radius = AMPAR_radius;
result.bound_upper = bound_upper;
result.t_tol = t_tol;
result.BASE = BASE;
result.R_bind = R_bind;
result.N_per_PSD = N_per_PSD;
result.frac_on_PDZ = frac_on_PDZ;
result.kde_percentile = kde_percentile;
result.simulation_metadata = simulation_metadata;
result.initial_AMPAR_position_with_state = initial_AMPAR_position_with_state;
result.initial_obs_PDZ = initial_obs_PDZ;
result.initial_in_t = initial_in_t;
result.initial_rng_state = initial_rng_state;
result.final_rng_state = final_rng_state;
result.coeff = coeff;
result.latent = latent;
result.coords = coords;
result.binding_sites = binding_sites;
result.in_t = in_t;
result.now_AMPAR_position_with_state = now_AMPAR_position_with_state;
result.data = data;
result.event_log = event_log;
result.active_count_history = active_count_history;
result.min_distance_history = min_distance_history;
result.step_event_iterations = step_event_iterations;
result.target_active_count = target_active_count;
result.birth_count = birth_count;
result.exit_count = exit_count;
result.simulation_elapsed_seconds = simulation_elapsed_seconds;
result.simulation_options = simulation_options;
result.bond_rest_length_nm = bond_rest_length_nm;
result.bond_ramp_tau_s = bond_ramp_tau_s;
result.first_bond_immediate = first_bond_immediate;
result.bond_birth_time = bond_birth_time;
result.bond_alpha0 = bond_alpha0;
result.initial_bond_birth_time = initial_bond_birth_time;
result.initial_bond_alpha0 = initial_bond_alpha0;
result.bond_event_log = bond_event_log;
result.PSD95_is_open = PSD95_is_open;
result.PSD95_open_ids = PSD95_open_ids;
result.PSD95_open_probability = PSD95_open_probability;
result.PSD95_open_seed = PSD95_open_seed;
result.PSD95_all_points = PSD95_all_points;
result.PSD95_all_binding_sites = PSD95_all_binding_sites;
result.PDZ_parent_PSD95_id = PDZ_parent_PSD95_id;
result.birth_anchor_requested = birth_anchor_requested;
result.birth_anchor_placed = birth_anchor_placed;
result.birth_random_placed = birth_random_placed;
end

function metrics=validate_simulation_state(current,obs,in_t,BASE,capacity,R_bound,radius,expected_active)
% Assertions only: never repairs or silently edits a simulation state.
tol=1e-7; codes=current(:,3); N=size(current,1); M=size(obs,1);
assert(all(isfinite(current(:))) && all(isfinite(obs(:))) && all(isfinite(in_t(:))));
assert(all(codes==-1 | (codes>=0 & codes==floor(codes))),'Invalid state code.');
assert(isequal(size(in_t),[N,M]) && all(in_t(:)>=0),'Invalid on-clock matrix.');
assert(all(obs(:,3)>=0 & obs(:,3)<=N & obs(:,3)==floor(obs(:,3))),'Invalid site owner.');
expected_owners=zeros(M,1);
for i=1:N
    code=codes(i); sites=[];
    while code>0
        sites(end+1)=mod(code,BASE); %#ok<AGROW>
        code=floor(code/BASE);
    end
    assert(numel(sites)<=capacity && numel(unique(sites))==numel(sites));
    assert(all(sites>=1 & sites<=M),'Invalid site in binding code.');
    assert(all(expected_owners(sites)==0),'Two receptors own the same site.');
    expected_owners(sites)=i;
    pending=find(in_t(i,:)>0);
    if codes(i)==-1 || numel(sites)>=capacity
        assert(isempty(pending),'Inactive/full receptor has an on-clock.');
    end
    assert(all(obs(pending,3)==0),'On-clock targets an occupied site.');
    assert(all(vecnorm(obs(pending,1:2)-current(i,1:2),2,2)<=R_bound+tol), ...
        'On-clock persists outside capture zone.');
end
assert(isequal(expected_owners,obs(:,3)),'Owner and receptor code disagree.');
assert(all(obs(obs(:,3)>0,4)>0),'Occupied site has a dead off-clock.');
assert(all(obs(obs(:,3)==0,4)==0),'Vacant site has an off-clock.');
active=find(codes>=0);
assert(numel(active)==expected_active,'Active population is not conserved.');
P=current(active,1:2);
dist=hypot(P(:,1)-P(:,1)',P(:,2)-P(:,2)');
dist(1:numel(active)+1:end)=Inf;
metrics.active_count=numel(active);
metrics.min_distance=min(dist(:));
if isempty(metrics.min_distance), metrics.min_distance=Inf; end
assert(metrics.min_distance>=2*radius-tol,'Active receptor overlap.');
end
