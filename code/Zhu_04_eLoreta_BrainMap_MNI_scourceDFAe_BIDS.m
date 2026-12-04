%% ==============================================================
%  CTX-only eLORETA (rank1 OR 3comp-vecnorm) + NBT DFAe pipeline
%  - P.source_mode = 'rank1'   : project(1D) -> envelope(NBT) -> DFA(NBT)  [original]
%  - P.source_mode = 'vecnorm3': project(3D)-> envelope per axis -> ||A_vec|| -> DFA  [new]
%  - Defines 'inside' using a gray-matter-only mask + cerebellum mask (cerebellum excluded)
%  - Plots partial correlation with behavior on the pial surface (final figure only)
%  - QA visualization is optional (P.show_*)
%  Uses the custom function prepare_ctx_grid_and_QA
% ==============================================================

clear; restoredefaultpath; rehash toolboxcache;

%% ==============================================================
% [SETTINGS AREA] Please edit paths to match your own environment and data layout
% ==============================================================
% --------------------------
% Path settings
% --------------------------


% EEGLAB
eeglabPath = ' D:\MATLAB\eeglab2025.0.0';
addpath(eeglabPath); eeglab; close;

% Remove EEGLAB's bundled fieldtrip-lite from the path if present (avoid conflicts)
ftlite_path = fullfile(fileparts(which('eeglab.m')), 'plugins', 'Fieldtrip-lite20240111');
if exist(ftlite_path, 'dir'), rmpath(genpath(ftlite_path)); end

% FieldTrip
ft_path = 'D:\MATLAB\fieldtrip-20250523';
addpath(ft_path); ft_defaults;

% NBT (remove old Fileio/fieldtrip from path)
nbt_path = 'D:\MATLAB\NBTpublic-NBTv0.5.5-public';
addpath(genpath(nbt_path));
rmpath(genpath(fullfile(nbt_path, 'External', 'EEGlab', 'plugins', 'Fileio141108')));
rmpath(genpath(fullfile(nbt_path, 'External', 'fieldtrip')));

% SPM (for TPM)
spm_path = fileparts(which('spm')); addpath(spm_path);

% --------------------------
% BIDS derivatives path settings
% --------------------------
% Output location of ZhuTask_continuous_01_preprocessUsingCL_ASR_forRest_BIDS.m
derivRoot = fullfile(pwd, 'derivatives', 'preprocessed');
% Output location of ZhuTask_continuous_06_Ch_LRTCcalc_BIDS.m (summary results folder)
lrtcResultsRoot = fullfile(pwd, 'derivatives', 'lrtc_dfa_results');
% Output location for this script
sourceResultsRoot = fullfile(pwd, 'derivatives', 'source_lrtc_correlation');
if ~exist(sourceResultsRoot, 'dir'), mkdir(sourceResultsRoot); end
% Participant ID mapping table (produced by convert_to_BIDS.m /
% extract_rest_and_convert_to_BIDS.m). This table is a private record for your
% own use, used only to link to the behavioral data CSV (behav_csv, which
% matches participants via a 6-character ID key). Do not include it in the shared package.
idMappingFile = fullfile(pwd, 'participant_id_mapping.csv');

basedir = [pwd '\'];

%% --------------------------
% Participant / I-O settings
% --------------------------
% Auto-detect participants (from sub-* folders in the BIDS derivatives directory)
d = dir(fullfile(derivRoot, 'sub-*'));
d = d([d.isdir]);
subjs = {d.name};
fprintf('Found %d participants in %s\n', length(subjs), derivRoot);

% Load the participant ID mapping table (sub-XX -> original folder name).
% Used only for ID matching (6-character key) against behav_csv.
idMapTbl = readtable(idMappingFile, 'Delimiter', ',', 'TextType', 'string');
disp(idMapTbl.Properties.VariableNames)
disp(head(idMapTbl))

lowcut = 1; highcut = 45;
condName = {'EC1'}; c = 1;

% Behavioral data
% EDIT: change this to the path of the behavioral data CSV on your own system
behav_csv = 'REPLACE_WITH_PATH_TO_BEHAVIOURAL_DATA\Summary_behavioural_data.csv';
OUTCOME   = 'HP_finalValue_max';
CONTROLS  = {'finalQ_N1'};

% Display / thresholds, etc.
P = struct();
P.gm_thresh       = 0.30;        % gray-matter mask threshold (TPM)
P.r_thr           = 0.30;        % |r| threshold (pial)
P.funclim_corr    = [-0.4 0.4];  % color range for correlation maps
P.colormap        = 'parula';
P.show_ortho_corr = true;
P.show_QA_plots   = true;

P.show_legacy_rthr_map = true;     % legacy |r| >= threshold pial figure
P.show_legacy_localmax = true;     % legacy local maxima / custom clusters
P.show_ft_cluster_map  = true;     % FT cluster-correction figure (added this time)
% ---- Figure/table output flags (all ON by default) ----

if ~isfield(P,'show_legacy_rthr_map'), P.show_legacy_rthr_map = true; end   % legacy |r|>=thr pial figure
if ~isfield(P,'show_legacy_localmax'), P.show_legacy_localmax = true; end   % legacy local maxima / custom clusters
if ~isfield(P,'show_ft_cluster_map'),  P.show_ft_cluster_map  = true; end   % FT cluster correction (ft_sourcestatistics)

% ---- Added: default flags ----
if ~isfield(P,'use_prewhiten'), P.use_prewhiten = false; end   % default off since Wn_pw is not provided
Wn_pw = [];   % sentinel (empty) -- safe even if referenced

% ---- Added: LRTC cache settings ----
if ~isfield(P,'cache'), P.cache = struct(); end
if ~isfield(P.cache,'enable'), P.cache.enable = true; end
if ~isfield(P.cache,'dir')
    P.cache.dir = fullfile(sourceResultsRoot, 'Cache_LRTC');
end
if ~exist(P.cache.dir,'dir'), mkdir(P.cache.dir); end
if ~isfield(P.cache,'file'), P.cache.file = ''; end   % set this if you want to specify an existing group file explicitly

% ** SWITCH HERE **
P.source_mode     = 'vecnorm3';     % 'rank1' or 'vecnorm3'


% [Added] whether to include the cerebellum (excluded by default)
% Usage:
% P.include_cerebellum = false; -> exclude cerebellum
% P.include_cerebellum = true;  -> include it (cortex + cerebellum)
if ~isfield(P,'include_cerebellum'), P.include_cerebellum = false; end

% FreeSurfer pial surfaces (left/right)
lh_file = 'D:\MATLAB\freesurfer-linux-ubuntu22_x86_64-7-dev\freesurfer\subjects\fsaverage\xhemi\surf\lh.pial';
rh_file = 'D:\MATLAB\freesurfer-linux-ubuntu22_x86_64-7-dev\freesurfer\subjects\fsaverage\xhemi\surf\rh.pial';

% Inflated surface (both hemispheres)
infl_file = fullfile(ft_path, 'template', 'anatomy', 'surface_inflated_both.mat');

%% --------------------------
% Load EEG (EEGLAB .set)
% --------------------------
EEG_all = cell(numel(subjs),1);
for s = 1:numel(subjs)
    EEG_all{s} = pop_loadset( ...
        'filename', sprintf('%s_task-%s_desc-DFAe2-16calc01-30_eeg.set', subjs{s}, condName{c}), ...
        'filepath', fullfile(derivRoot, subjs{s}, 'eeg'));
end

%% --------------------------
% Electrodes (EEGLAB -> CTF coordinates / align to standard-1020)
% --------------------------
elec = [];
elec.label = {EEG_all{1}.chanlocs.labels}';
elec.unit  = 'mm';
for ch = 1:numel(elec.label)
    X = EEG_all{1}.chanlocs(ch).X; Y = EEG_all{1}.chanlocs(ch).Y; Z = EEG_all{1}.chanlocs(ch).Z;
    elec.elecpos(ch,:) = [Y, X, Z];    % EEGLAB→CTF
    elec.chanpos(ch,:) = elec.elecpos(ch,:);
end
elec.coordsys = 'ctf';

std_elec = ft_read_sens(fullfile(ft_path,'template','electrode','standard_1020.elc'));
[~, idx_elec, idx_std] = intersect(elec.label, std_elec.label, 'stable');
elec.label   = elec.label(idx_elec);
elec.chanpos = elec.chanpos(idx_elec,:);
elec.elecpos = elec.elecpos(idx_elec,:);
std_elec.label   = std_elec.label(idx_std);
std_elec.chanpos = std_elec.chanpos(idx_std,:);
std_elec.elecpos = std_elec.elecpos(idx_std,:);

cfg = []; cfg.method='template'; cfg.target=std_elec; cfg.elec=elec;
elec = ft_electroderealign(cfg);
elec = ft_convert_units(elec,'mm');

%% --------------------------
% Convert to FieldTrip format & timelock (average covariance)
% --------------------------
data_ft_subj = cell(numel(EEG_all),1);
timelock_avg = cell(numel(EEG_all),1);
for s = 1:numel(EEG_all)
    data_ft_subj{s} = eeglab2fieldtrip(EEG_all{s}, 'preprocessing');
    cfg = []; cfg.keeptrials = 'no'; cfg.covariance = 'yes';
    timelock_avg{s} = ft_timelockanalysis(cfg, data_ft_subj{s});
end

firstIdx = find(cellfun(@(x) isfield(x,'cov') && ~isempty(x.cov) && isnumeric(x.cov), timelock_avg), 1);
assert(~isempty(firstIdx), 'No valid .cov found in timelock_avg');

[labC, ie, it] = intersect(string(elec.label), string(timelock_avg{firstIdx}.label), 'stable');
assert(~isempty(labC), 'elec.label and timelock labels do not intersect');

labels_ref = cellstr(elec.label(ie));
nChan      = numel(labels_ref);

cov_subj = nan(nChan,nChan,numel(timelock_avg));
for i = 1:numel(timelock_avg)
    [labCi, ie_i, it_i] = intersect(string(elec.label), string(timelock_avg{i}.label), 'stable');
    if numel(labCi) ~= nChan, continue; end
    cov_subj(:,:,i) = timelock_avg{i}.cov(it_i, it_i);
end
cov_mean = mean(cov_subj,3,'omitnan');

timelock_all = [];
timelock_all.label  = labels_ref;      % same order as elec, exactly
timelock_all.cov    = cov_mean;
timelock_all.time   = 0;
timelock_all.dimord = 'chan_time';
timelock_all.avg    = zeros(nChan,1);

fprintf('After align: size(cov) = [%d %d], nLabels=%d (elec=%d)\n', ...
    size(timelock_all.cov,1), size(timelock_all.cov,2), numel(timelock_all.label), numel(elec.label));




%% ==============================================================
% (BEM / grid / mask / QA, all together)
% ==============================================================
[headmodel, grid, atlas, masks, used_method, figQA] = ...
    prepare_ctx_grid_and_QA(P, elec, ft_path, spm_path, lh_file, rh_file);

%% ==============================================================
% Leadfield & common eLORETA filter (flag switch)
% ==============================================================

% Unify units (safety)
elec      = ft_convert_units(elec, 'mm');
headmodel = ft_convert_units(headmodel, 'mm');
grid      = ft_convert_units(grid, 'mm');

switch lower(P.source_mode)
    case 'rank1'
        % -------- rank1/fixedori (original) --------
        % create grid.orient from the cortical normal (if needed)
        if ~isfield(grid,'orient') || isempty(grid.orient) || size(grid.orient,2)~=3
            V = []; F = [];
            try
                sw = load(fullfile(ft_path,'template','anatomy','surface_white_both.mat'));
                V  = double([sw.bnd(1).pos; sw.bnd(2).pos]);
                F  = double([sw.bnd(1).tri; sw.bnd(2).tri + size(sw.bnd(1).pos,1)]);
            catch
                [vlh, flh] = read_surf(lh_file);
                [vrh, frh] = read_surf(rh_file);
                V = double([vlh; vrh]);
                F = double([flh; frh + size(vlh,1)]);
                if min(F(:)) == 0, F = F + 1; end
            end
            if size(F,2) ~= 3, F = reshape(F, [], 3); end
            badV = ~all(isfinite(V), 2);
            badFace = any(~isfinite(F),2) | any(F<=0,2) | any(F>size(V,1),2);
            if any(badV), badFace = badFace | any(badV(F), 2); end
            F(badFace,:) = [];
            TR  = triangulation(F, V);
            Nvt = vertexNormal(TR);
            pos = double(grid.pos);
            try
                mdl    = KDTreeSearcher(V);
                idx_nn = knnsearch(mdl, pos);
            catch
                idx_nn = dsearchn(V, pos);
            end
            orient = zeros(size(pos));
            idx_in = find(grid.inside);
            orient(idx_in,:) = Nvt(idx_nn(idx_in),:);
            nrm = vecnorm(orient,2,2);
            bad_orient = grid.inside & (~all(isfinite(orient),2) | nrm<1e-6);
            if any(bad_orient)
                warning('grid.orient has %d zero/NaN points -> excluded from inside', nnz(bad_orient));
                grid.inside(bad_orient) = false;
            end
            orient = orient ./ max(eps, vecnorm(orient,2,2));
            grid.orient = orient;
        end
        assert(nnz(grid.inside)>0, 'inside is 0');

        % leadfield (fixed orientation)
        cfg = [];
        cfg.elec      = elec;
        cfg.headmodel = headmodel;
        cfg.grid      = grid;
        cfg.channel   = timelock_all.label;
        cfg.fixedori  = 'yes';
        leadfield     = ft_prepare_leadfield(cfg);


        % --- pre-whiten leadfield (left-multiply by Cnoise^{-1/2} for consistency)
if P.use_prewhiten && exist('Wn_pw','var') && ~isempty(Wn_pw)
    nChan_cov  = size(timelock_all.cov,1);  % (= numel(timelock_all.label))
    idx_inside = find(leadfield.inside);

    for ii = 1:numel(idx_inside)
        v = idx_inside(ii);
        L = leadfield.leadfield{v};
        if isempty(L), continue; end

        % left-multiply depending on the shape of L ([nChan x 3], [3 x nChan], [nChan x 1], [1 x nChan] all handled)
        if     size(L,2)==3 && size(L,1)==nChan_cov
            leadfield.leadfield{v} = Wn_pw * L;               % [nChan x 3]
        elseif size(L,1)==3 && size(L,2)==nChan_cov
            leadfield.leadfield{v} = (Wn_pw * L.').';         % [3 x nChan] -> transpose then whiten
        elseif size(L,2)==1 && size(L,1)==nChan_cov
            leadfield.leadfield{v} = Wn_pw * L;               % [nChan x 1] (rank1 fixed orientation)
        elseif size(L,1)==1 && size(L,2)==nChan_cov
            leadfield.leadfield{v} = (Wn_pw * L.').';         % [1 x nChan]
        end
    end
end


        % project 3 columns -> 1 column & clean up
        inside_idx  = find(leadfield.inside);
        nChan_full  = numel(timelock_all.label);
        bad         = false(size(leadfield.inside));
        n_proj3     = 0;
        for ii = 1:numel(inside_idx)
            v  = inside_idx(ii);
            lf = leadfield.leadfield{v};
            if isempty(lf) || any(~isfinite(lf(:))) || size(lf,1) ~= nChan_full
                bad(v) = true; continue;
            end
            if size(lf,2) == 3
                ori = grid.orient(v,:).';
                if ~all(isfinite(ori)) || norm(ori) < 1e-12
                    bad(v) = true; continue;
                end
                ori = ori / max(eps, norm(ori));
                lf  = lf * ori;                    % [nChan x 1]
                leadfield.leadfield{v} = lf;
                n_proj3 = n_proj3 + 1;
            elseif size(lf,2) ~= 1
                [U,S,V] = svd(lf,'econ'); %#ok<ASGLU>
                leadfield.leadfield{v} = lf * V(:,1);
            end
            lf = leadfield.leadfield{v};
            if isempty(lf) || any(~isfinite(lf(:))) || size(lf,1)~=nChan_full || size(lf,2)~=1
                bad(v) = true;
            end
        end
        leadfield.inside(bad)    = false;
        leadfield.leadfield(bad) = {[]};
        leadfield.leadfielddimord = '{pos}_chan';
        fprintf('Leadfield(A): projected %d vox (3→1), kept %d / %d inside\n', ...
                n_proj3, nnz(leadfield.inside), numel(leadfield.inside));
        grid.inside = leadfield.inside;

        % common eLORETA (rank1)
        cfg = [];
        cfg.method     = 'eloreta';
        cfg.grid       = leadfield;
        cfg.headmodel  = headmodel;
        cfg.elec       = elec;
        cfg.keepfilter = 'yes';
        cfg.fixedori   = 'yes';
        cfg.eloreta.keepfilter = 'yes';
        source_common  = ft_sourceanalysis(cfg, timelock_all);
        fprintf('Common eLORETA filter computed (fixedori, CTX-only).\n');

    case 'vecnorm3'
        % -------- free orientation (3 components) --------
        cfg = [];
        cfg.elec      = elec;
        cfg.headmodel = headmodel;
        cfg.grid      = grid;
        cfg.channel   = timelock_all.label;
        cfg.fixedori  = 'no';          % 3 components
        leadfield     = ft_prepare_leadfield(cfg);
        grid.inside   = leadfield.inside;


        % --- pre-whiten leadfield (left-multiply by Cnoise^{-1/2} for consistency)
if P.use_prewhiten && exist('Wn_pw','var') && ~isempty(Wn_pw)
    nChan_cov  = size(timelock_all.cov,1);  % (= numel(timelock_all.label))
    idx_inside = find(leadfield.inside);

    for ii = 1:numel(idx_inside)
        v = idx_inside(ii);
        L = leadfield.leadfield{v};
        if isempty(L), continue; end

        % left-multiply depending on the shape of L ([nChan x 3], [3 x nChan], [nChan x 1], [1 x nChan] all handled)
        if     size(L,2)==3 && size(L,1)==nChan_cov
            leadfield.leadfield{v} = Wn_pw * L;               % [nChan x 3]
        elseif size(L,1)==3 && size(L,2)==nChan_cov
            leadfield.leadfield{v} = (Wn_pw * L.').';         % [3 x nChan] -> transpose then whiten
        elseif size(L,2)==1 && size(L,1)==nChan_cov
            leadfield.leadfield{v} = Wn_pw * L;               % [nChan x 1] (rank1 fixed orientation)
        elseif size(L,1)==1 && size(L,2)==nChan_cov
            leadfield.leadfield{v} = (Wn_pw * L.').';         % [1 x nChan]
        end
    end
end


        cfg = [];
        cfg.method                 = 'eloreta';
        cfg.grid                   = leadfield;
        cfg.headmodel              = headmodel;
        cfg.elec                   = elec;
        cfg.fixedori               = 'no';      % 3 components
        cfg.keepfilter             = 'yes';
        cfg.eloreta.keepfilter     = 'yes';
        source_common  = ft_sourceanalysis(cfg, timelock_all);
        fprintf('Common eLORETA filter computed (free orientation, 3 components).\n');

    otherwise
        error('Unknown P.source_mode: %s', P.source_mode);
end

% Filter sanity log (common)
filt_full    = source_common.avg.filter;
vox_idx_all  = find(grid.inside);
nChan_full   = numel(timelock_all.label);
n_bad_len=0; n_bad_nan=0; n_ok=0;
for k = 1:numel(vox_idx_all)
    wv = filt_full{vox_idx_all(k)};
    if isempty(wv)
        n_bad_len = n_bad_len + 1;
    elseif any(~isfinite(wv(:)))
        n_bad_nan = n_bad_nan + 1;
    else
        n_ok = n_ok + 1;
    end
end
fprintf('Filters: ok=%d, len-mismatch/empty=%d, nan=%d\n', n_ok, n_bad_len, n_bad_nan);
assert(n_ok>0, 'all eLORETA filters are invalid');

%% ==========================
% Build projection matrix (flag switch)
% ==========================
switch lower(P.source_mode)
    case 'rank1'
        % --- 1-component W_full ---
        W_full = zeros(nChan_full, numel(vox_idx_all), 'single');
        n_bad_len = 0; n_bad_nan = 0;
        for k = 1:numel(vox_idx_all)
            v = vox_idx_all(k);
            wv = filt_full{v};
            if isempty(wv), n_bad_len = n_bad_len + 1; continue; end
            wv = wv(:); if size(wv,2) > 1, wv = wv(:,1); end
            if any(~isfinite(wv)), n_bad_nan = n_bad_nan + 1; continue; end
            if numel(wv) ~= nChan_full, n_bad_len = n_bad_len + 1; continue; end
            W_full(:,k) = single(wv);
        end
        fprintf('W_full: nChan=%d, nVox(all)=%d, len-mismatch=%d, nan-filter=%d\n', ...
            nChan_full, numel(vox_idx_all), n_bad_len, n_bad_nan);

        keep_vox     = any(isfinite(W_full) & (W_full~=0), 1);
        W_full       = double(W_full(:, keep_vox));
        vox_idx_used = vox_idx_all(keep_vox);
        nVoxIn       = numel(vox_idx_used);
        fprintf('Vox kept (nonzero in W_full): %d / %d\n', nVoxIn, numel(vox_idx_all));
        if nVoxIn==0, error('0 valid filter columns'); end

    case 'vecnorm3'
        % --- 3-component Wx,Wy,Wz ---
        Wx = zeros(nChan_full, numel(vox_idx_all), 'single');
        Wy = zeros(nChan_full, numel(vox_idx_all), 'single');
        Wz = zeros(nChan_full, numel(vox_idx_all), 'single');

        n_bad = 0; n_shape = 0; n_keep = 0;
        for k = 1:numel(vox_idx_all)
            v = vox_idx_all(k);
            wv = filt_full{v};                 % expected: [nChan x 3]
            if isempty(wv) || any(~isfinite(wv(:)))
                n_bad = n_bad + 1; continue;
            end
            if size(wv,1)==3 && size(wv,2)==nChan_full
                wv = wv.';                     % -> [nChan x 3]
            end
            if size(wv,1)~=nChan_full || size(wv,2)~=3
                n_shape = n_shape + 1; continue;
            end
            Wx(:,k) = single(wv(:,1));
            Wy(:,k) = single(wv(:,2));
            Wz(:,k) = single(wv(:,3));
            n_keep = n_keep + 1;
        end
        fprintf('W(3comp): keep=%d, bad=%d, shape-mismatch=%d (nChan=%d, nVox(all)=%d)\n', ...
                n_keep, n_bad, n_shape, nChan_full, numel(vox_idx_all));

        keep_vox = any(isfinite(Wx) & Wx~=0,1) | any(isfinite(Wy) & Wy~=0,1) | any(isfinite(Wz) & Wz~=0,1);
        Wx = double(Wx(:, keep_vox));
        Wy = double(Wy(:, keep_vox));
        Wz = double(Wz(:, keep_vox));
        vox_idx_used = vox_idx_all(keep_vox);
        nVoxIn       = numel(vox_idx_used);
        fprintf('Vox kept (3comp): %d / %d\n', nVoxIn, numel(vox_idx_all));
        if nVoxIn==0, error('0 valid 3-component filter columns'); end
end

%% ==========================
% Method A: project -> envelope(NBT) -> DFA(NBT)
% ==========================
assert(usejava('jvm'), 'JVM is required to use NBT');

Pnbt = struct();
Pnbt.band         = [8 13];     % Hz
Pnbt.FitInterval  = [2 16];     % s
Pnbt.CalcInterval = [0.1 30];   % s
Pnbt.Overlap      = 0.75;
Pnbt.res_logbin   = 20;
Pnbt.min_len_s    = 20;
Pnbt.min_ch       = 10;
Pnbt.fs_env       = [];         % e.g. 25, if needed
Pnbt.trim_sec     = 1;          % edge trim (1s)

labels_flt  = string(timelock_all.label);
nChan_full  = numel(labels_flt);

% ---- Added: cache tag (becomes a different file if conditions change) ----
cache_tag = sprintf('LRTC_%s_sm-%s_%g-%gHz_FI%g-%g_CI%g-%g_OV%.2f_log%d_trim%.1f_%s', ...
    char(condName{c}), lower(P.source_mode), ...
    Pnbt.band(1),Pnbt.band(2), Pnbt.FitInterval(1),Pnbt.FitInterval(2), ...
    Pnbt.CalcInterval(1),Pnbt.CalcInterval(2), Pnbt.Overlap, Pnbt.res_logbin, Pnbt.trim_sec, ...
    ternary(P.include_cerebellum,'CTXCER','CTX'));

% ---- Added: use an existing group file if explicitly specified ----
dfa_src_inside = [];
if P.cache.enable && ~isempty(P.cache.file) && exist(P.cache.file,'file')
    try
        Sgrp = load(P.cache.file);
        if isfield(Sgrp,'dfa_src_inside') && isfield(Sgrp,'vox_idx_used')
            % vox_idx_used is already finalized at this point (this block comes after W)
            if exist('vox_idx_used','var') && isequal(Sgrp.vox_idx_used, vox_idx_used)
                dfa_src_inside = Sgrp.dfa_src_inside;
                fprintf('[CACHE] Loaded group LRTC from: %s\n', P.cache.file);
            else
                warning('[CACHE] Ignoring P.cache.file because vox_idx_used does not match');
            end
        end
    catch ME
        warning('[CACHE] Failed to load existing group cache: %s', ME.message);
    end
end

% ---- If no group cache exists yet, build via per-subject cache ----
if isempty(dfa_src_inside)
    dfa_src_inside = nan(numel(EEG_all), nVoxIn, 'single');
    % settings pack (bundled into each .mat for compatibility checking)
    params_struct = struct( ...
        'source_mode',       P.source_mode, ...
        'band',              Pnbt.band, ...
        'FitInterval',       Pnbt.FitInterval, ...
        'CalcInterval',      Pnbt.CalcInterval, ...
        'Overlap',           Pnbt.Overlap, ...
        'res_logbin',        Pnbt.res_logbin, ...
        'trim_sec',          Pnbt.trim_sec, ...
        'include_cerebellum',P.include_cerebellum, ...
        'nVoxIn',            nVoxIn);

    disp('calculating/loading DFAe (voxel-wise, per subject) ...')

    for s = 1:numel(EEG_all)
        % ---- first look for a cache ----
        subj_tag = clean_filename(subjs{s});
        cache_fn = fullfile(P.cache.dir, sprintf('%s__subj-%s__nVox-%d.mat', cache_tag, subj_tag, nVoxIn));
        loaded = false;

        if P.cache.enable && exist(cache_fn,'file')
            try
                Sc = load(cache_fn);
                need = isfield(Sc,'alpha_row') && isfield(Sc,'vox_idx_used') && isfield(Sc,'params_struct');
                if need && isequal(Sc.vox_idx_used, vox_idx_used)
                    % lightly check whether parameters match (checks nVox and band etc. even if not all match)
                    same_core = strcmpi(Sc.params_struct.source_mode, params_struct.source_mode) ...
                                && isequal(Sc.params_struct.band, params_struct.band) ...
                                && isequal(Sc.params_struct.FitInterval, params_struct.FitInterval) ...
                                && isequal(Sc.params_struct.CalcInterval, params_struct.CalcInterval) ...
                                && Sc.params_struct.nVoxIn == params_struct.nVoxIn;
                    if same_core && isvector(Sc.alpha_row) && numel(Sc.alpha_row)==nVoxIn
                        dfa_src_inside(s,:) = single(Sc.alpha_row);
                        loaded = true;
                        fprintf('Subj %d/%d: [CACHE HIT] %s\n', s, numel(EEG_all), subj_tag);
                    end
                end
            catch ME
                warning('Cache load failed (%s): %s', subj_tag, ME.message);
            end
        end
        if loaded, continue; end

        % ---- no cache found -> compute ----
        dat = data_ft_subj{s};
        fs  = dat.fsample;
        T   = size(dat.trial{1},2);
        if T/fs < Pnbt.min_len_s
            fprintf('Subj %d: too short (%.1fs) -> skip\n', s, T/fs);
            alpha_row = nan(1, nVoxIn, 'single');
            dfa_src_inside(s,:) = alpha_row;  % record as NaN (not saved, so it won't hit the cache next time)
            continue;
        end

        [~, idx_flt, idx_dat] = intersect(labels_flt, string(dat.label), 'stable');
        if numel(idx_flt) < Pnbt.min_ch
            fprintf('Subj %d: not enough overlapping channels (%d) -> skip\n', s, numel(idx_flt));
            alpha_row = nan(1, nVoxIn, 'single'); dfa_src_inside(s,:) = alpha_row; continue;
        end

        X = double(dat.trial{1}(idx_dat,:));
        bad = any(~isfinite(X),2); X(bad,:) = []; idx_flt(bad) = [];
        if size(X,1) < Pnbt.min_ch
            fprintf('Subj %d: not enough valid channels (%d) -> skip\n', s, size(X,1));
            alpha_row = nan(1, nVoxIn, 'single'); dfa_src_inside(s,:) = alpha_row; continue;
        end

        % --- pre-whiten data on the used channels (consistent with leadfield/filter)
        if P.use_prewhiten && ~isempty(Wn_pw)
            Wn_sub = Wn_pw(idx_flt, idx_flt);
            X = Wn_sub * X;
        end

        SigInfo = nbt_Info; SigInfo.converted_sample_frequency = fs;
        SigInfo.subjectID = subjs{s}; SigInfo.condition = condName{1};

        alpha_row = nan(1, nVoxIn, 'single');

        switch lower(P.source_mode)
            case 'rank1'
                W = W_full(idx_flt,:);              % [nUseChan x nVoxIn]
                Y = (W.' * X);                      % [nVoxIn x T]
                if ~any(isfinite(Y(:)))
                    warning('Subj %d: Y is non-finite', s);
                    dfa_src_inside(s,:) = alpha_row; continue;
                end
                for ii = 1:nVoxIn
                    y = Y(ii,:).';
                    if ~any(isfinite(y)) || all(y==0), continue; end
                    try
                        [~, A] = evalc('nbt_GetAmplitudeEnvelope(y, SigInfo, Pnbt.band(1), Pnbt.band(2), 2/Pnbt.band(1))');
                    catch, continue
                    end
                    fs_env = fs;
                    if Pnbt.trim_sec > 0
                        tsm = round(Pnbt.trim_sec * fs_env);
                        if numel(A) > 2*tsm, A = A(1+tsm:end-tsm); end
                    end
                    if ~any(isfinite(A)) || (std(A(~isnan(A)))==0), continue; end
                    try
                        SigInfo_env = SigInfo; SigInfo_env.converted_sample_frequency = fs_env;
                        [~, ~, a] = evalc('nbt_doDFA(A, SigInfo_env, [2 16], [0.1 30], 0.75, 0, 1, 20)');
                        alpha_row(ii) = single(a);
                    catch
                    end
                end

            case 'vecnorm3'
                Wx_s = Wx(idx_flt,:); Wy_s = Wy(idx_flt,:); Wz_s = Wz(idx_flt,:);
                Yx = (Wx_s.' * X);  Yy = (Wy_s.' * X);  Yz = (Wz_s.' * X);
                if ~(any(isfinite(Yx(:))) || any(isfinite(Yy(:))) || any(isfinite(Yz(:))))
                    warning('Subj %d: Yx/Yy/Yz are non-finite', s);
                    dfa_src_inside(s,:) = alpha_row; continue;
                end
                for ii = 1:nVoxIn
                    yx = Yx(ii,:).'; yy = Yy(ii,:).'; yz = Yz(ii,:).';
                    if ~(any(isfinite(yx)) || any(isfinite(yy)) || any(isfinite(yz))), continue; end
                    try
                        [~, Ax] = evalc('nbt_GetAmplitudeEnvelope(yx, SigInfo, Pnbt.band(1), Pnbt.band(2), 2/Pnbt.band(1))');
                        [~, Ay] = evalc('nbt_GetAmplitudeEnvelope(yy, SigInfo, Pnbt.band(1), Pnbt.band(2), 2/Pnbt.band(1))');
                        [~, Az] = evalc('nbt_GetAmplitudeEnvelope(yz, SigInfo, Pnbt.band(1), Pnbt.band(2), 2/Pnbt.band(1))');
                        A = sqrt(Ax.^2 + Ay.^2 + Az.^2);          % ||A⃗||
                    catch, continue
                    end
                    fs_env = fs;
                    if Pnbt.trim_sec > 0
                        tsm = round(Pnbt.trim_sec * fs_env);
                        if numel(A) > 2*tsm, A = A(1+tsm:end-tsm); end
                    end
                    if ~any(isfinite(A)) || (std(A(~isnan(A)))==0), continue; end
                    try
                        SigInfo_env = SigInfo; SigInfo_env.converted_sample_frequency = fs_env;
                        [~, ~, a] = evalc('nbt_doDFA(A, SigInfo_env, [2 16], [0.1 30], 0.75, 0, 1, 20)');
                        alpha_row(ii) = single(a);
                    catch
                    end
                end
        end

        dfa_src_inside(s,:) = alpha_row;

        % ---- once computed, save as a per-subject cache ----
        if P.cache.enable
            try
                Sc = struct('alpha_row',alpha_row, 'vox_idx_used',vox_idx_used, ...
                            'params_struct',params_struct, 'subj',subjs{s});
                save(cache_fn, '-struct','Sc','-v7.3');
                fprintf('Subj %d/%d: [CACHE SAVE] %s\n', s, numel(EEG_all), subj_tag);
            catch ME
                warning('Cache save failed (%s): %s', subj_tag, ME.message);
            end
        end

        fprintf('Subj %d/%d: DFA valid vox %d/%d (used chans=%d)\n', ...
            s, numel(EEG_all), nnz(isfinite(alpha_row)), nVoxIn, size(X,1));
    end

    % ---- Added: also save a group summary file (optional but convenient) ----
    if P.cache.enable
        try
            grp_fn = fullfile(P.cache.dir, sprintf('%s__GROUP__nSub-%d__nVox-%d.mat', ...
                cache_tag, numel(subjs), nVoxIn));
            params_struct.subjs = subjs;  %#ok<STRNU>
            save(grp_fn, 'dfa_src_inside','vox_idx_used','params_struct','-v7.3');
            fprintf('[CACHE SAVE] Group LRTC -> %s\n', grp_fn);
        catch ME
            warning('Group cache save failed: %s', ME.message);
        end
    end
end

% Log
if all(~isfinite(dfa_src_inside(:)))
    warning('dfa_src_inside is all NaN. Check W, channel alignment, and NBT.');
else
    fprintf('Method %s DFA range = [%g, %g]\n', upper(P.source_mode), ...
        double(nanmin(dfa_src_inside(:))), double(nanmax(dfa_src_inside(:))));
end


%% --------------------------
% Behavioral data (matched via 6-character ID key) -> partial correlation
% --------------------------
Tbev = readtable(behav_csv, 'VariableNamingRule','preserve');
id_col = find(strcmpi(Tbev.Properties.VariableNames,'ID'), 1, 'first');
assert(~isempty(id_col), 'No ID column found in the behavioral table');
beh_ids = string(Tbev{:, id_col});

make_key = @(s) string(extractAfter(s, strlength(s)-6));
idx_beh = zeros(numel(subjs),1);
for s = 1:numel(subjs)
    % Because the IDs in behav_csv are keyed on the original folder name
    % (the laboratory folder name) rather than the de-identified sub-XX label,
    % the key is built from the original folder name obtained via the mapping
    origName = origNameFor(subjs{s});
    key = make_key(string(origName));
    hit = find(endsWith(beh_ids, key), 1, 'first');
    if isempty(hit), warning('Participant %s (%s) not found in behavioral data ID (key: %s)', subjs{s}, origName, key); idx_beh(s) = 0;
    else, idx_beh(s) = hit; end
end
keep_idx = idx_beh > 0;
assert(any(keep_idx), 'No participant matches the behavioral data');

findcol = @(name) find(strcmpi(Tbev.Properties.VariableNames, name), 1, 'first');
hp_col = findcol(OUTCOME);  assert(~isempty(hp_col), 'OUTCOME column not found');
hp  = Tbev{idx_beh(keep_idx), hp_col};

Xc = [];
if ~isempty(CONTROLS)
    ctrl_cols = cellfun(@(n) findcol(n), CONTROLS, 'uni', true);
    assert(all(~cellfun(@isempty,num2cell(ctrl_cols))), 'Some CONTROL columns not found');
    Xc = Tbev{idx_beh(keep_idx), ctrl_cols};
end
if ~isempty(Xc) && size(Xc,2)==1, Xc = Xc(:); end

dfa_src_inside = dfa_src_inside(keep_idx,:);
subjs_keep     = subjs(keep_idx);

nVoxIn   = size(dfa_src_inside,2);
r_inside = nan(nVoxIn,1);
if isempty(Xc), X = ones(numel(hp),1); else, X = [ones(numel(hp),1) Xc]; end




for ii = 1:nVoxIn
    y = dfa_src_inside(:,ii);
    valid = isfinite(y) & all(isfinite(X),2) & isfinite(hp);
    if nnz(valid) < 15, continue; end
    b1 = X(valid,:)\hp(valid); hp_res = hp(valid) - X(valid,:)*b1;
    b2 = X(valid,:)\y(valid);  y_res  = y(valid)  - X(valid,:)*b2;
    r_inside(ii) = corr(hp_res, y_res, 'rows','complete');
end

r_full = nan(size(grid.pos,1),1);
r_full(vox_idx_used) = r_inside;

source_corr = [];
source_corr.pos      = grid.pos;
source_corr.dim      = grid.dim;
source_corr.inside   = grid.inside;
source_corr.avg.pow  = r_full;



%% ==========================
% [Added] FieldTrip: cluster-level corrected correlation T (montecarlo)
%  - Follows the existing partial-correlation approach: regress covariates out of hp
%    to get residual hp_res, then run a cluster randomization test on the correlation T between voxel-wise DFA and hp_res
% ==========================

if P.show_ft_cluster_map
% hp residual (regress out covariates)
if isempty(Xc)
    X = ones(numel(hp),1);
else
    X = [ones(numel(hp),1) Xc];
end
b_hp   = X \ hp;
hp_res = hp - X*b_hp;   % <- consistent with the existing partial correlation

% Pack each participant's voxel-wise DFA into an FT source structure (one per participant)
nKeepSubj = size(dfa_src_inside, 1);
src_all = cell(1, nKeepSubj);
for i = 1:nKeepSubj
    src_i = [];
    src_i.pos    = grid.pos;
    src_i.dim    = grid.dim;
    src_i.inside = grid.inside;
    map_full = nan(size(grid.pos,1),1);
    map_full(vox_idx_used) = double(dfa_src_inside(i,:));   % this participant's voxel-wise DFA
    src_i.avg.pow = map_full;
    src_all{i} = src_i;
end

% Randomization cluster test (correlation T)
cfg = [];
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_correlationT';
cfg.parameter        = 'avg.pow';
cfg.numrandomization = 2000;        % increase if needed (e.g. 5000)
cfg.alpha            = 0.05;        % test significance level
cfg.tail             = 0;           % two-tailed
cfg.clustertail      = 0;           % two-tailed
cfg.correctm         = 'cluster';
cfg.clusteralpha     = 0.05;        % cluster-forming threshold (voxel level)
cfg.clusterstatistic = 'maxsum';
cfg.randomseed       = 1;  % for reproducibility; set to an integer if you want it fixed

% Adjacency of the 3D grid is auto-derived from source.dim/inside, so neighbours is not needed
% cfg.neighbours = [];

% Design (correlation partner) = hp_res (per-participant vector)
cfg.design = hp_res(:)';  % [1 x Nsubjects]
cfg.ivar   = 1;

stat = ft_sourcestatistics(cfg, src_all{:});
fprintf('[FT cluster] completed: %d pos clusters, %d neg clusters\n', ...
    numel(stat.posclusters), numel(stat.negclusters));

% --- For visualization: mask the existing r map with significant clusters only, then project onto pial ---
try
    % mask the existing r by cluster significance
    r_full_clustered = r_full;
    if isfield(stat,'mask') && numel(stat.mask)==numel(r_full_clustered)
        r_full_clustered(~stat.mask) = NaN;
    else
        warning('Skipped masking because the size of stat.mask does not match');
    end

    source_corr_cluster = [];
    source_corr_cluster.pos      = grid.pos;
    source_corr_cluster.dim      = grid.dim;
    source_corr_cluster.inside   = grid.inside;
    source_corr_cluster.avg.pow  = r_full_clustered;

    % === project the cluster-corrected map onto pial (using stat.mask, not the legacy threshold) ===
    [verts_lh, faces_lh] = read_surf(lh_file);
    [verts_rh, faces_rh] = read_surf(rh_file);
    pial_lh.pos = verts_lh; pial_lh.tri = faces_lh + 1; pial_lh.unit = 'mm';
    pial_rh.pos = verts_rh; pial_rh.tri = faces_rh + 1; pial_rh.unit = 'mm';

    figure('Name','FT cluster-corrected corr on inflated'); hold on;
    ft_plot_mesh(pial_lh, 'facecolor', [0.85 0.85 0.85], 'edgecolor','none');
    ft_plot_mesh(pial_rh, 'facecolor', [0.85 0.85 0.85], 'edgecolor','none');

    cfg = [];
    cfg.method        = 'surface';
    cfg.surfinflated  = infl_file;
    cfg.funparameter  = 'avg.pow';
    cfg.funcolormap   = P.colormap;
    cfg.funcolorlim   = P.funclim_corr;
    cfg.projmethod    = 'nearest';
    cfg.camlight      = 'no';

    cfg.surf = pial_lh; ft_sourceplot(cfg, source_corr_cluster);
    cfg.surf = pial_rh; ft_sourceplot(cfg, source_corr_cluster);

    camlight; lighting gouraud; material dull;
    axis equal; view(3); rotate3d on; colorbar;
    title(sprintf('Cluster-corrected r(Source DFA, %s) (eLORETA+NBT, %s, %s)', ...
        OUTCOME, ternary(P.include_cerebellum,'CTX+CER','CTX-only'), upper(P.source_mode)), ...
        'Interpreter','none');
    hold off;
catch ME
    warning('Cluster-corrected pial display failed: %s', ME.message);
end



% --- Convenience: export cluster list as CSV (sign, p, size, peak T, MNI, Label) ---
try
    rows = {};
    for sgn = 1:2
        if sgn==1, C = stat.posclusters; L = stat.posclusterslabelmat; sgnname='pos';
        else,      C = stat.negclusters; L = stat.negclusterslabelmat; sgnname='neg';
        end
        if isempty(C) || isempty(L), continue; end
        for k = 1:numel(C)
            vox = find(L==k);
            if isempty(vox), continue; end
            [~,ix] = max(abs(stat.stat(vox)));
            vpk = vox(ix);
            xyz = grid.pos(vpk,:);
            lab = label_from_atlas(xyz, atlas);
            rows(end+1,:) = {sgnname, k, C(k).prob, C(k).clusterstat, numel(vox), stat.stat(vpk), xyz(1), xyz(2), xyz(3), lab}; %#ok<AGROW>
        end
    end
  if ~exist('save_dir','var') || isempty(save_dir)
        save_dir = sourceResultsRoot;
    end
    if ~exist(save_dir,'dir'), mkdir(save_dir); end
    if ~isempty(rows)
        cluster_tbl = cell2table(rows, ...
            'VariableNames',{'Sign','ClusterID','p','clusterstat','Nvox','PeakT','X','Y','Z','Label'});
        outcsv2 = fullfile(save_dir, ['FT_ClusterCorr_corrT_' clean_filename(OUTCOME) '.csv']);
        writetable(cluster_tbl, outcsv2);
        fprintf('[FT cluster] Saved: %s\n', outcsv2);
    else
        cluster_tbl = table();
        fprintf('[FT cluster] No significant clusters.\n');
    end
catch ME
    warning('Failed to create/save the cluster table: %s', ME.message);
end


end

%% ===== DFA(alpha) participant-average brain map & final figure =====
dfa_funclim = [0.5 1.1];
dfa_mean_inside = nanmean(dfa_src_inside, 1);
dfa_mean_full = nan(size(grid.pos,1), 1);
dfa_mean_full(vox_idx_used) = dfa_mean_inside;

source_dfa = [];
source_dfa.pos     = grid.pos;
source_dfa.dim     = grid.dim;
source_dfa.inside  = grid.inside;
source_dfa.avg.pow = dfa_mean_full;

% Orthogonal sections (optional)
try
    if P.show_ortho_corr
        mri_std = ft_read_mri(fullfile(ft_path,'template','anatomy','single_subj_T1.nii'));
        cfg = []; cfg.parameter = 'avg.pow';
        source_dfa_int = ft_sourceinterpolate(cfg, source_dfa, mri_std);
        figure('Name','DFA(\alpha) mean (ortho)'); cfg=[]; cfg.method='ortho';
        cfg.funparameter='avg.pow'; cfg.funcolormap=P.colormap; cfg.funcolorlim=dfa_funclim;
        ft_sourceplot(cfg, source_dfa_int); title('Mean DFA(\alpha) (CTX-only)','Interpreter','tex');
    end
catch, end

% Project onto pial (final figure)
if P.show_legacy_rthr_map
try
    [verts_lh, faces_lh] = read_surf(lh_file);
    [verts_rh, faces_rh] = read_surf(rh_file);
    pial_lh.pos = verts_lh; pial_lh.tri = faces_lh + 1; pial_lh.unit = 'mm';
    pial_rh.pos = verts_rh; pial_rh.tri = faces_rh + 1; pial_rh.unit = 'mm';

    figure('Name','|r|>=thr on inflated'); hold on;
    ft_plot_mesh(pial_lh, 'facecolor', [0.85 0.85 0.85], 'edgecolor','none');
    ft_plot_mesh(pial_rh, 'facecolor', [0.85 0.85 0.85], 'edgecolor','none');

    thr = P.r_thr;
    mask_full = false(size(grid.pos,1),1);
    mask_full(vox_idx_used) = abs(r_inside) >= thr;

    source_thr = source_corr;
    source_thr.avg.pow(~mask_full) = NaN;

    cfg = [];
    cfg.method        = 'surface';
    cfg.surfinflated  = infl_file;
    cfg.funparameter  = 'avg.pow';
    cfg.funcolormap   = P.colormap;
    cfg.funcolorlim   = P.funclim_corr;
    cfg.projmethod    = 'nearest';
    cfg.camlight      = 'no';
    cfg.surf = pial_lh; ft_sourceplot(cfg, source_thr);
    cfg.surf = pial_rh; ft_sourceplot(cfg, source_thr);

    camlight; lighting gouraud; material dull;
    axis equal; view(3); rotate3d on; colorbar;
     title(sprintf('|r| >= %.2f (%s, eLORETA+NBT, Method %s)', ...
    thr, ternary(P.include_cerebellum,'CTX+CER','CTX-only'), upper(P.source_mode)), 'Interpreter','none');

    hold off;
catch ME
    warning('pial display failed: %s', ME.message);
end
end  % <-- closes up to here
% --------- Plot the correlation map with behavioral index on the standard brain (ortho) ---------
try
    if P.show_ortho_corr
        mri_std = ft_read_mri(fullfile(ft_path,'template','anatomy','single_subj_T1.nii'));
        cfgI = []; cfgI.parameter = 'avg.pow';
        source_corr_int = ft_sourceinterpolate(cfgI, source_corr, mri_std);

        figCorrBehOrtho = figure('Name', sprintf('Voxel-wise corr(Source DFA, %s) (ortho)', OUTCOME));
        cfgP = [];
        cfgP.method       = 'ortho';
        cfgP.funparameter = 'avg.pow';
        cfgP.funcolormap  = P.colormap;
        cfgP.funcolorlim  = P.funclim_corr;
        ft_sourceplot(cfgP, source_corr_int);

        title(sprintf('r(Source DFA, %s) | N=%d', OUTCOME, sum(keep_idx)), 'Interpreter','none');
    end
catch ME
    warning('Ortho plot for behavior correlation failed: %s', ME.message);
end

disp('--- DONE: CTX-only eLORETA + NBT DFAe + behavior partial corr (flagged) ---');

%% ---------- Scalp mean DFAe x Source mean DFAe (outputs only the across-participant correlation) ----------
nSub = numel(EEG_all);
dfa_ch_mean = nan(nSub,1);
for s = 1:nSub
    if ~isfield(EEG_all{s}, 'ch_DFA_exp') || isempty(EEG_all{s}.ch_DFA_exp), continue; end
    ch = EEG_all{s}.ch_DFA_exp;
    if isstruct(ch)
        key = char(condName{1});
        if     isfield(ch, key),        ch = ch.(key);
        elseif isfield(ch, lower(key)), ch = ch.(lower(key));
        elseif isfield(ch, upper(key)), ch = ch.(upper(key));
        else,  ch = [];
        end
    end
    if ~isempty(ch)
        ch   = ch(:);
        good = isfinite(ch);
        if nnz(good) >= Pnbt.min_ch
            dfa_ch_mean(s) = mean(ch(good), 'omitnan');
        end
    end
end

dfa_src_mean_subj = mean(dfa_src_inside, 2, 'omitnan');
ok = isfinite(dfa_src_mean_subj) & isfinite(dfa_ch_mean);
N  = nnz(ok);
if N >= 3
    [r_src_ch, p_src_ch] = corr(dfa_src_mean_subj(ok), dfa_ch_mean(ok), ...
                                'rows','complete','type','Pearson');
    fprintf('\n[Result] corr(mean(Source DFAe), mean(Scalp DFAe)): r = %.3f, p = %.4g, N = %d\n', ...
            r_src_ch, p_src_ch, N);
else
    fprintf('\n[Result] Not enough overlapping subjects for correlation (N=%d)\n', N);
end

%% ===== (Partial) correlation between per-AAL-ROI mean DFA and behavioral index =====
% (Unchanged below: kept as in the original code)
% --- Prepare the AAL atlas ---
if ~exist('atlas','var') || isempty(atlas)
    atlas = ft_read_atlas(fullfile(ft_path,'template','atlas','aal','ROI_MNI_V4.nii'));
    atlas = ft_convert_units(atlas,'mm');
end
if isfield(atlas,'tissuelabel')
    labs = string(atlas.tissuelabel);
    labelvol = atlas.tissue;
elseif isfield(atlas,'parcellationlabel')
    labs = string(atlas.parcellationlabel);
    labelvol = atlas.parcellation;
else
    error('AAL atlas labels not found');
end

% --- Assign used voxels to AAL ROI IDs ---
roi_ids_used = zeros(numel(vox_idx_used),1,'uint16');
for k = 1:numel(vox_idx_used)
    v  = vox_idx_used(k);
    vx = round(atlas.transform \ [grid.pos(v,:) 1]');
    if all(vx(1:3)>0) && vx(1)<=size(labelvol,1) && vx(2)<=size(labelvol,2) && vx(3)<=size(labelvol,3)
        id = double(labelvol(vx(1),vx(2),vx(3)));
        if id>0 && id<=numel(labs)
            roi_ids_used(k) = id;
        end
    end
end

use_ids = setdiff(unique(roi_ids_used), 0);
min_vox_per_roi = 5;
R = nan(numel(use_ids),1);
Pp = nan(numel(use_ids),1);
N = nan(numel(use_ids),1);
Nvox = nan(numel(use_ids),1);
MeanDFA = nan(numel(use_ids),1);

for ii = 1:numel(use_ids)
    id = use_ids(ii);
    cols = find(roi_ids_used == id);
    if numel(cols) < min_vox_per_roi, continue; end
    y = mean(dfa_src_inside(:, cols), 2, 'omitnan');
    valid = isfinite(y) & isfinite(hp);
    if exist('Xc','var') && ~isempty(Xc)
        X = [ones(numel(hp),1) Xc];
        valid = valid & all(isfinite(X),2);
        if nnz(valid) < 15, continue; end
        b1 = X(valid,:)\hp(valid);  hp_res = hp(valid) - X(valid,:)*b1;
        b2 = X(valid,:)\y(valid);   y_res  = y(valid)  - X(valid,:)*b2;
        [R(ii), Pp(ii)] = corr(hp_res, y_res, 'rows','complete');
    else
        if nnz(valid) < 15, continue; end
        [R(ii), Pp(ii)] = corr(hp(valid), y(valid), 'rows','complete');
    end
    N(ii)      = nnz(valid);
    Nvox(ii)   = numel(cols);
    MeanDFA(ii)= mean(y(valid), 'omitnan');
end

roi_tbl = table;
roi_tbl.ROI     = cellstr(labs(use_ids));
roi_tbl.Nvox    = Nvox;
roi_tbl.N       = N;
roi_tbl.MeanDFA = MeanDFA;
roi_tbl.r       = R;
roi_tbl.p       = Pp;

keep = isfinite(roi_tbl.r) & isfinite(roi_tbl.p) & isfinite(roi_tbl.N);
roi_tbl = roi_tbl(keep,:);
roi_tbl = sortrows(roi_tbl, 'r', 'descend');

% Multiple-comparison correction of p-values (number of ROIs / voxels)
p_raw = roi_tbl.p;
m_roi = numel(p_raw);
if m_roi>0
    [p_sorted, ix] = sort(p_raw(:), 'ascend');

    holm_sorted = (m_roi - (1:m_roi)' + 1) .* p_sorted; holm_sorted = min(holm_sorted, 1);
    for i = 2:m_roi, holm_sorted(i) = max(holm_sorted(i), holm_sorted(i-1)); end
    p_holm_roi = nan(size(p_raw)); p_holm_roi(ix) = holm_sorted;

    q_sorted = (m_roi ./ (1:m_roi)') .* p_sorted; q_sorted = min(q_sorted, 1);
    for i = m_roi-1:-1:1, q_sorted(i) = min(q_sorted(i), q_sorted(i+1)); end
    p_fdr_roi = nan(size(p_raw)); p_fdr_roi(ix) = q_sorted;

    m_vox = nVoxIn;
    holm_vox_sorted = (m_vox - (1:m_roi)' + 1) .* p_sorted; holm_vox_sorted = min(holm_vox_sorted, 1);
    for i = 2:m_roi, holm_vox_sorted(i) = max(holm_vox_sorted(i), holm_vox_sorted(i-1)); end
    p_holm_voxN = nan(size(p_raw)); p_holm_voxN(ix) = holm_vox_sorted;

    q_vox_sorted = (m_vox ./ (1:m_roi)') .* p_sorted; q_vox_sorted = min(q_vox_sorted, 1);
    for i = m_roi-1:-1:1, q_vox_sorted(i) = min(q_vox_sorted(i), q_vox_sorted(i+1)); end
    p_fdr_voxN  = nan(size(p_raw)); p_fdr_voxN(ix)  = q_vox_sorted;

    roi_tbl.p_raw       = p_raw;
    roi_tbl.p_FDR_ROI   = p_fdr_roi;
    roi_tbl.p_Holm_ROI  = p_holm_roi;
    roi_tbl.p_FDR_voxN  = p_fdr_voxN;
    roi_tbl.p_Holm_voxN = p_holm_voxN;

    roi_tbl = movevars(roi_tbl, {'p_raw','p_FDR_ROI','p_Holm_ROI','p_FDR_voxN','p_Holm_voxN'}, 'After','p');

    disp(roi_tbl(1:min(15,height(roi_tbl)), :));

if ~exist('save_dir','var') || isempty(save_dir)
    save_dir = sourceResultsRoot;
end
if ~exist(save_dir,'dir'), mkdir(save_dir); end
    outcsv = fullfile(save_dir, ['AAL_ROI_DFA_corr_' clean_filename(OUTCOME) '.csv']);
    writetable(roi_tbl, outcsv);
    fprintf('[ROI] Saved ROI correlation table with FDR/Holm columns: %s\n', outcsv);
else
    warning('No valid rows in the ROI table');
end

%% Local maxima & save (local cluster version)
if P.show_legacy_localmax
%% Local maxima & save (local cluster version)
min_separation_mm = 20; topK = 10;

% Mask of used voxels
mask_used = false(size(grid.pos,1),1);
mask_used(vox_idx_used) = true;

% ===== Local maxima of mean DFA =====
vals_meanDFA = dfa_mean_full;
[peak_idx_dfa, peak_val_dfa] = pick_local_maxima( ...
    grid.pos, vals_meanDFA, mask_used, topK, min_separation_mm);

% build the table all at once
if ~isempty(peak_idx_dfa)
    nD = numel(peak_idx_dfa);
    XYZ_D = grid.pos(peak_idx_dfa,:);  % [nD x 3]
    Lab_D = cell(nD,1);
    for k = 1:nD
        Lab_D{k} = label_from_atlas(XYZ_D(k,:), atlas);
    end
    peaks_dfa_tbl = table((1:nD)', XYZ_D(:,1), XYZ_D(:,2), XYZ_D(:,3), ...
                          peak_val_dfa(:), Lab_D, ...
        'VariableNames', {'k','X','Y','Z','Value','Label'});
else
    peaks_dfa_tbl = table('Size',[0 6], ...
        'VariableTypes', {'double','double','double','double','double','cell'}, ...
        'VariableNames', {'k','X','Y','Z','Value','Label'});
end

% ===== Local maxima of correlation r (population restricted to |r|>=P.r_thr) =====
vals_corr  = r_full;
r_thr_abs  = P.r_thr; if isempty(r_thr_abs), r_thr_abs = 0.30; end
mask_thr_corr = mask_used & isfinite(vals_corr) & (abs(vals_corr) >= r_thr_abs);

if any(mask_thr_corr)
    [peak_idx_corr, peak_val_corr] = pick_local_maxima( ...
        grid.pos, vals_corr, mask_thr_corr, topK, min_separation_mm);
else
    peak_idx_corr = []; peak_val_corr = [];
end

% --- after correction ---
if ~isempty(peak_idx_corr)
    nC = numel(peak_idx_corr);
    XYZ_C = grid.pos(peak_idx_corr,:);  % [nC x 3]
    Lab_C = cell(nC,1);
    for k = 1:nC
        Lab_C{k} = label_from_atlas(XYZ_C(k,:), atlas);
    end
    peaks_corr_tbl = table((1:nC)', XYZ_C(:,1), XYZ_C(:,2), XYZ_C(:,3), ...
                           peak_val_corr(:), Lab_C, ...
        'VariableNames', {'k','X','Y','Z','Value','Label'});
else
    peaks_corr_tbl = table('Size',[0 6], ...
        'VariableTypes', {'double','double','double','double','double','cell'}, ...
        'VariableNames', {'k','X','Y','Z','Value','Label'});
end

% ====== Clustering parameters ======
if ~isfield(P,'cluster'), P.cluster = struct(); end
if ~isfield(P.cluster,'link_radius_mm'), P.cluster.link_radius_mm = 10; end
if ~isfield(P.cluster,'frac_of_peak'),   P.cluster.frac_of_peak   = 0.95; end
if ~isfield(P.cluster,'dfa_abs_floor'),  P.cluster.dfa_abs_floor  = 0.80; end
if ~isfield(P.cluster,'same_hemi'),      P.cluster.same_hemi      = true; end
if ~isfield(P.cluster,'midline_mm'),     P.cluster.midline_mm     = 5; end
if ~isfield(P.cluster,'max_radius_mm'),  P.cluster.max_radius_mm  = 30; end

% ====== Cluster size of the (mean) DFA peak ======
if ~isempty(peak_idx_dfa)
    clN_dfa = zeros(height(peaks_dfa_tbl),1);
    for k = 1:height(peaks_dfa_tbl)
        seed_idx = peak_idx_dfa(k);
        clN_dfa(k) = cluster_size_at_peak_v3( ...
            grid.pos, ...
            mask_used, ...
            dfa_mean_full, ...
            seed_idx, ...
            P.cluster.link_radius_mm, ...
            'rel_ge', P.cluster.frac_of_peak, ...
            'abs_floor', P.cluster.dfa_abs_floor, ...
            'same_hemi', P.cluster.same_hemi, ...
            'midline_mm', P.cluster.midline_mm, ...
            'max_radius_mm', P.cluster.max_radius_mm);
    end
    peaks_dfa_tbl.ClusterSize = clN_dfa;
else
    peaks_dfa_tbl.ClusterSize = zeros(0,1);
end

% ====== Cluster size of the correlation peak ======
if ~isempty(peak_idx_corr)
    clN_r = zeros(height(peaks_corr_tbl),1);
    for k = 1:height(peaks_corr_tbl)
        seed_idx = peak_idx_corr(k);
        clN_r(k) = cluster_size_at_peak_v3( ...
            grid.pos, ...
            mask_used, ...
            vals_corr, ...
            seed_idx, ...
            P.cluster.link_radius_mm, ...
            'abs_ge', r_thr_abs, ...
            'same_sign', true, ...
            'same_hemi', P.cluster.same_hemi, ...
            'midline_mm', P.cluster.midline_mm, ...
            'max_radius_mm', P.cluster.max_radius_mm);
    end
    peaks_corr_tbl.ClusterSize = clN_r;
else
    peaks_corr_tbl.ClusterSize = zeros(0,1);
end

title(sprintf('Mean DFA(\\alpha) (%s)', ternary(P.include_cerebellum,'CTX+CER','CTX-only')), 'Interpreter','tex');
disp(peaks_dfa_tbl);
fprintf('[NEW] Local maxima (|r| >= %.2f, top %d, min %d mm apart):\n', r_thr_abs, topK, min_separation_mm);
disp(peaks_corr_tbl);

% ===== Save =====
if ~exist('save_dir','var') || isempty(save_dir)
    save_dir = sourceResultsRoot;
end
if ~exist(save_dir,'dir'), mkdir(save_dir); end
try
    writetable(peaks_dfa_tbl,  fullfile(save_dir, 'Peaks_MeanDFA.csv'));
    writetable(peaks_corr_tbl, fullfile(save_dir, sprintf('Peaks_VoxelCorr_Behavior_thr%.2f.csv', r_thr_abs)));
catch ME
    warning('Failed to save CSVs: %s', ME.message);
end
end  % <-- P.show_legacy_localmax

%% --------- Robust version that safely saves all figures ---------
if ~exist('save_dir','var') || isempty(save_dir)
    save_dir = sourceResultsRoot;
end
if ~exist(save_dir,'dir'), mkdir(save_dir); end

drawnow;  % finalize any in-progress rendering

% target both visible and invisible figures (search with 'Visible','on' if you want to exclude invisible ones)
figs = findobj(groot, 'Type', 'figure');

for i = 1:numel(figs)
    f = figs(i);

    % skip invalid/non-figure handles
    if ~(isgraphics(f, 'figure') && isvalid(f)), continue; end

    % safely get the figure name (use a default name if it fails or is empty)
    nm = '';
    try
        nm = get(f, 'Name');
    catch
        % do nothing, keep nm = ''
    end
    if isempty(nm)
        nm = sprintf('Figure_%02d', i);
    end
    nm = clean_filename(nm);

    png_fn = fullfile(save_dir, [nm '.png']);
    fig_fn = fullfile(save_dir, [nm '.fig']);

    % PNG save: try exportgraphics first, fall back to print on failure
    try
        exportgraphics(f, png_fn, 'Resolution', 300);
    catch ME1
        warning('exportgraphics failed for %s: %s. Falling back to print().', nm, ME1.message);
        try
            print(f, png_fn, '-dpng', '-r300');
        catch ME2
            warning('print() also failed for %s: %s', nm, ME2.message);
        end
    end

    % .fig save (can fail for things like uifigure)
    try
        savefig(f, fig_fn);
    catch ME3
        warning('savefig failed for %s: %s', nm, ME3.message);
    end
end
%% --------------------------------------------

% lightweight workspace save (only variables that exist)
ws_fn = fullfile(save_dir, ['Workspace_SourceLRTC_Correlation_' datestr(now,'yyyymmdd_HHMMSS') '.mat']);
clear figs f figTopo figOri figQA figCorrBehOrtho figCorrChOrtho
vars_to_save = {
    'subjs','P','Pnbt','OUTCOME','CONTROLS', ...
    'elec','headmodel','grid','timelock_all', ...
    'source_common', ...
    'dfa_src_inside','dfa_ch_mean', ...
    'r_full','vox_idx_used', ...
    'peaks_dfa_tbl','peaks_corr_tbl', ...   % legacy local maxima (if OFF, absent from who and dropped from saving)
    'stat','cluster_tbl'                    % FT cluster results (if OFF, same as above)
};
vars_to_save = intersect(vars_to_save, who);

save(ws_fn, vars_to_save{:}, '-v7.3');
fprintf('[NEW] Saved lean workspace to: %s\n', ws_fn);

%% ===== helper functions (unchanged) =====
function [sel_idx, sel_vals] = pick_local_maxima(pos, vals, inside_mask, K, min_dist_mm)
    if nargin < 5, min_dist_mm = 20; end
    if nargin < 4, K = 10; end
    idx = find(inside_mask & isfinite(vals));
    if isempty(idx), sel_idx = []; sel_vals = []; return; end
    v  = vals(idx);
    [v_sorted, ord] = sort(v, 'descend');
    idx_sorted = idx(ord);
    sel = [];
    for ii = 1:numel(idx_sorted)
        if ~isfinite(v_sorted(ii)), continue; end
        p = pos(idx_sorted(ii),:);
        if isempty(sel)
            sel = idx_sorted(ii);
        else
            pd = sqrt(sum((pos(sel,:) - p).^2, 2));
            if all(pd >= min_dist_mm), sel(end+1) = idx_sorted(ii); end
        end
        if numel(sel) >= K, break; end
    end
    sel_idx  = sel(:);
    sel_vals = vals(sel_idx);
end

function lbl = label_from_atlas(coord_mni, atlas)
    try
        vx = round(atlas.transform \ [coord_mni 1]');
        labelvol = [];
        if isfield(atlas,'tissue'), labelvol = atlas.tissue; 
        elseif isfield(atlas,'parcellation'), labelvol = atlas.parcellation; end
        if isempty(labelvol), lbl = 'Unknown'; return; end
        if all(vx(1:3) > 0) && ...
           vx(1) <= size(labelvol,1) && vx(2) <= size(labelvol,2) && vx(3) <= size(labelvol,3)
            labid = double(labelvol(vx(1),vx(2),vx(3)));
            if labid > 0 && isfield(atlas,'tissuelabel')
                labs = atlas.tissuelabel;  if labid <= numel(labs), lbl = labs{labid}; else, lbl = 'Unknown'; end
            elseif labid > 0 && isfield(atlas,'parcellationlabel')
                labs = atlas.parcellationlabel; if labid <= numel(labs), lbl = labs{labid}; else, lbl = 'Unknown'; end
            else, lbl = 'Unknown';
            end
        else, lbl = 'Unknown';
        end
    catch, lbl = 'Unknown';
    end
end

function s = clean_filename(s)
    s = regexprep(s,'[^\w\d\-]+','_');
    s = regexprep(s,'_+','_');
    s = strrep(s,'_.','.');
end

function [bndL, bndR] = load_both_surfaces_flexible(ft_white_both_mat, lh_file, rh_file)
    bndL = []; bndR = [];
    if exist(ft_white_both_mat, 'file')
        S = load(ft_white_both_mat);
        if isfield(S,'bnd')
            if numel(S.bnd) >= 2, bndL = S.bnd(1); bndR = S.bnd(2);
            else, bndL = S.bnd; bndR = S.bnd; end
        elseif isfield(S,'mesh')
            if iscell(S.mesh)
                if numel(S.mesh) >= 2, bndL = S.mesh{1}; bndR = S.mesh{2};
                else, bndL = S.mesh{1}; bndR = S.mesh{1}; end
            else, bndL = S.mesh; bndR = S.mesh;
            end
        elseif isfield(S,'pos') && isfield(S,'tri')
            bndL = S; bndR = S;
        else
            fns = fieldnames(S); got = false;
            for i = 1:numel(fns)
                val = S.(fns{i});
                if isstruct(val) && all(isfield(val, {'pos','tri'}))
                    if isempty(bndL), bndL = val; else, bndR = val; got = true; break; end
                elseif iscell(val) && ~isempty(val) && isstruct(val{1}) && all(isfield(val{1},{'pos','tri'}))
                    if numel(val) >= 2, bndL = val{1}; bndR = val{2}; got = true; break;
                    else, bndL = val{1}; bndR = val{1}; got = true; break;
                    end
                end
            end
            if ~got, warning('Unknown surface format in %s', ft_white_both_mat); end
        end
    end
    if isempty(bndL) || isempty(bndR)
        [vlh, flh] = read_surf(lh_file);
        [vrh, frh] = read_surf(rh_file);
        bndL = struct('pos', double(vlh), 'tri', double(flh)+1, 'unit','mm');
        bndR = struct('pos', double(vrh), 'tri', double(frh)+1, 'unit','mm');
    end
    if ~isfield(bndL,'unit'), bndL.unit = 'mm'; end
    if ~isfield(bndR,'unit'), bndR.unit = 'mm'; end
    if min(bndL.tri(:))==0, bndL.tri = bndL.tri + 1; end
    if min(bndR.tri(:))==0, bndR.tri = bndR.tri + 1; end
end

%%
function N = cluster_size_at_peak_v3(pos, mask_used, vals, seed_idx, link_radius_mm, mode, thr, varargin)
% Using a threshold mask + neighborhood connectivity, returns the size of the 'local' connected component containing the seed.
% Name-Value:
%   'same_sign'    (logical): connect only same-sign values as the seed (e.g. for correlations)
%   'abs_floor'    (scalar) : absolute floor for DFA ([] to disable)
%   'same_hemi'    (logical): restrict to the same hemisphere as the seed (prevent bridging)
%   'midline_mm'   (scalar) : tolerance width around the midline (e.g. 5)
%   'max_radius_mm'(scalar) : maximum expansion radius from the seed ([] for unlimited)

    p = inputParser;
    addParameter(p, 'same_sign', false, @(x)islogical(x)||ismember(x,[0 1]));
    addParameter(p, 'abs_floor', [], @(x)isempty(x)||isscalar(x));
    addParameter(p, 'same_hemi', false, @(x)islogical(x)||ismember(x,[0 1]));
    addParameter(p, 'midline_mm', 5, @(x)isscalar(x) && x>=0);
    addParameter(p, 'max_radius_mm', [], @(x)isempty(x)||isscalar(x));
    parse(p, varargin{:});
    same_sign = p.Results.same_sign;
    abs_floor = p.Results.abs_floor;
    same_hemi = p.Results.same_hemi;
    midline   = p.Results.midline_mm;
    max_r_mm  = p.Results.max_radius_mm;

    if seed_idx < 1 || seed_idx > size(pos,1), N = 0; return; end

    % --- build threshold mask ---
    switch lower(mode)
        case 'rel_ge'   % vals >= max(thr * seed_val, abs_floor)
            seed_val = vals(seed_idx);
            if ~isfinite(seed_val), N = 0; return; end
            rel_mask = isfinite(vals) & (vals >= thr * seed_val);
            if ~isempty(abs_floor), rel_mask = rel_mask & (vals >= abs_floor); end
            mask_thr = rel_mask;

        case 'abs_ge'   % abs(vals) >= thr (and same sign, if required)
            mask_thr = isfinite(vals) & (abs(vals) >= thr);
            if same_sign
                s = sign(vals(seed_idx));
                if ~isfinite(s) || s==0, N = 0; return; end
                mask_thr = mask_thr & (sign(vals) == s);
            end

        otherwise
            error('Unknown mode: %s', mode);
    end

    % used voxels and threshold
    mask_conn = mask_used & mask_thr;
    if ~mask_conn(seed_idx), N = 0; return; end

    % --- restrict to the same hemisphere (a band of +/- midline is allowed on both sides) ---
    if same_hemi && abs(pos(seed_idx,1)) > midline
        s = sign(pos(seed_idx,1));
        hemi_keep = (sign(pos(:,1)) == s) | (abs(pos(:,1)) <= midline);
        mask_conn = mask_conn & hemi_keep;
        if ~mask_conn(seed_idx), N = 0; return; end
    end

    % --- restrict by maximum expansion radius from the seed (optional) ---
    idx_conn = find(mask_conn);
    if ~isempty(max_r_mm)
        dseed = sqrt(sum((pos(idx_conn,:) - pos(seed_idx,:)).^2, 2));
        keep  = (dseed <= max_r_mm);
        idx_conn = idx_conn(keep);
        if ~ismember(seed_idx, idx_conn), N = 0; return; end
    end

    % --- neighbor search (radius link_radius_mm) ---
    try
        mdl = createns(pos(idx_conn,:), 'NSMethod','kdtree');
        nbr = rangesearch(mdl, pos(idx_conn,:), link_radius_mm);
    catch
        D = pdist2(pos(idx_conn,:), pos(idx_conn,:));
        nbr = arrayfun(@(i) find(D(i,:) <= link_radius_mm), (1:numel(idx_conn))', 'uni', false);
    end

    % --- BFS to get the size of the connected component containing the seed ---
    seed_local = find(idx_conn == seed_idx, 1);
    visited = false(numel(idx_conn),1);
    q = seed_local; visited(seed_local) = true;
    while ~isempty(q)
        i = q(1); q(1) = [];
        ni = nbr{i};
        toadd = ni(~visited(ni));
        visited(toadd) = true;
        q = [q; toadd(:)]; %#ok<AGROW>
    end
    N = nnz(visited);
end

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end