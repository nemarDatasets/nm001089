% ---------------------------------------------------------------
% Load the saved GROUP (LRTC/POW) file and compute correlations with (multiple) behavioral indices
%  - voxel-wise correlation (partial correlation optional)
%  - AAL ROI-average correlation (with FDR/Holm columns)
% Output: CSV/MAT/NIfTI in ./Rest_Contnuous_results_n/SourceLRTC_Correlation
% ---------------------------------------------------------------
clear; clc;
%% ------- SETTINGS (EDIT THESE) -------
% Path to your local FieldTrip installation
ft_path = 'D:\MATLAB\fieldtrip-20250523';
% Path to the BIDS derivatives dataset root produced by the earlier scripts
% (ZhuTask_continuous_01/06/10..._BIDS.m)
bidsDerivRoot = 'REPLACE_WITH_PATH_TO_BIDS_DATASET\derivatives';
% Path to the behavioral data CSV
behav_csv = 'REPLACE_WITH_PATH_TO_BEHAVIOURAL_DATA\Summary_behavioural_data.csv';
% Path to the participant ID mapping table (private; used only to match
% subjects against behav_csv, which is keyed on the original folder name).
% Do not include this file in the shared package.
idMappingFile = 'REPLACE_WITH_PATH_TO_BIDS_DATASET\participant_id_mapping.csv';

%% ------- IO
basedir = [pwd '\'];
cache_dir = fullfile(bidsDerivRoot,'source_lrtc_correlation','Cache_LRTC');
save_dir = fullfile(bidsDerivRoot,'source_lrtc_correlation','SourceLRTC_Correlation');
if ~exist(save_dir,'dir'), mkdir(save_dir); end

% Load the participant ID mapping table (sub-XX -> original folder name),
% used only for matching against behav_csv (see below).
idMapTbl = readtable(idMappingFile, 'TextType', 'string');
origNameFor = containers.Map(idMapTbl.bids_id, idMapTbl.original_folder);
% conditions to load
group_files = {
    % 'LRTC_EC1_sm-vecnorm3_8-13Hz_FI2-16_CI0.1-30_OV0.75_log20_trim1.0_CTX__GROUP__nSub-81__nVox-983.mat'
};
% convenience: auto-search (EC1/2/3 preferred)
if isempty(group_files)
    D = dir(fullfile(cache_dir,'LRTC_EC*_sm-*__GROUP__*.mat'));
    [~,ord] = sort({D.name});
    D = D(ord); group_files = fullfile({D.folder},{D.name});
end
assert(~isempty(group_files),'No GROUP file found');
% behavioral data
Tbev = readtable(behav_csv,'VariableNamingRule','preserve');
beh_ids = string(Tbev{:, find(strcmpi(Tbev.Properties.VariableNames,'ID'),1)});
make_key = @(s) string(extractAfter(s, strlength(s)-6));
% outcomes to correlate with (multiple)
% OUTCOMES = {'HP_finalValue_max'};
% CONTROLS = {'finalQ_N1','EDM_correctRate'};%#############################,'age','BMI','gender'
OUTCOMES = {'CF_HP_max'};
CONTROLS = {'CF_N1','EDM_correctRate'};%#############################,'age','BMI','gender'
%% ------- FieldTrip init & atlas (required) -------
addpath(ft_path); ft_defaults;
% load the AAL atlas first (reused below)
atlas = ft_read_atlas(fullfile(ft_path,'template','atlas','aal','ROI_MNI_V4.nii'));
atlas = ft_convert_units(atlas,'mm');

%% ------- [*] analysis parameter settings [*] -------
MAIN_THRESH_R = 0.37; % <- [*] changing this value applies to both outputs (0.27 and 0.26) ####################
% ---------------------------------------

%% ------- main loop over groups & outcomes
% --- [*] fix: initialize cells to hold results for the summary table ---
all_roi_tables_dfa = cell(numel(OUTCOMES), numel(group_files)); % for DFA results
all_roi_tables_pow = cell(numel(OUTCOMES), numel(group_files)); % for POW results
all_ec_names = cell(1, numel(group_files)); % for EC names
% --- [*] end of fix ---

for g = 1:numel(group_files)
    G = load(group_files{g});
    assert(isfield(G,'dfa_src_inside') && isfield(G,'pow_env_inside'), 'Required variables are missing from the GROUP file');
    subjs = G.params_struct.subjs;
    
    % --- [*] fix: extract the EC name (EC1, EC2, etc.) to shorten the filename ---
    [~, base_name, ~] = fileparts(group_files{g});
    ec_match = regexp(base_name, 'LRTC_(EC[1-3])', 'tokens'); % look for EC1, EC2, EC3
    if ~isempty(ec_match) && ~isempty(ec_match{1})
        ec_name = ec_match{1}{1}; % 'EC1', 'EC2', 'EC3'
    else
        % if not found, use a shortened form of the part before GROUP
        ec_name = regexprep(base_name, '__GROUP__.*', '');
        ec_name = filecore(ec_name); % sanitize just in case (helper function)
    end
    all_ec_names{g} = ec_name;
    % --- [*] end of fix ---
    
    % --- [***] fix (1/9) [***] ---
    % build a full-grid 'grid' structure from G.grid (full grid)
    % and G.vox_idx_used (cortical index)
    
    assert(isfield(G,'grid') && isfield(G.grid, 'dim') && isfield(G.grid, 'pos'), ...
           'G.grid (with dim/pos) not found in the GROUP file.');
    assert(isfield(G,'vox_idx_used'), 'vox_idx_used not found in the GROUP file.');
    grid = G.grid; 
    vox_idx_used = G.vox_idx_used; % cortical index
    grid_dim = grid.dim;
    grid_full_n = prod(grid_dim);
    assert(prod(grid.dim) == size(grid.pos, 1), 'The number of elements in G.grid.dim and G.grid.pos do not match (G.grid is not a full grid).');
    % build the cortical mask (inside)
    grid.inside = false(grid_full_n, 1);
    grid.inside(vox_idx_used) = true;
    % if 'transform' is not stored in G.grid, recover it via least squares
    if ~isfield(grid, 'transform')
        mni_coords_full = grid.pos;
        [i_full, j_full, k_full] = ind2sub(grid_dim, (1:grid_full_n)');
        
        X_i = [i_full(:), ones(grid_full_n, 1)];
        X_j = [j_full(:), ones(grid_full_n, 1)];
        X_k = [k_full(:), ones(grid_full_n, 1)];
        
        b_x = X_i \ mni_coords_full(:, 1); % [T(1,1); T(1,4)]
        b_y = X_j \ mni_coords_full(:, 2); % [T(2,2); T(2,4)]
        b_z = X_k \ mni_coords_full(:, 3); % [T(3,3); T(3,4)]
        
        transform = eye(4);
        transform(1,1) = b_x(1); transform(1,4) = b_x(2);
        transform(2,2) = b_y(1); transform(2,4) = b_y(2);
        transform(3,3) = b_z(1); transform(3,4) = b_z(2);
        grid.transform = transform;
    end
    
    if ~isfield(grid, 'coordsys'), grid.coordsys = 'mni'; end
    if ~isfield(grid, 'unit'), grid.unit = 'mm'; end
    mri_std_6mm = [];
    mri_std_6mm.dim = grid.dim;
    mri_std_6mm.transform = grid.transform;
    mri_std_6mm.anatomy = nan(grid.dim);
    mri_std_6mm.unit = grid.unit;
    mri_std_6mm.coordsys = grid.coordsys;
    % ---
    
    % --- match against the behavioral table
    % behav_csv is keyed on the original (laboratory) folder name,
    % not the de-identified sub-XX label, so the key is built from the
    % original folder name obtained via the mapping table (matching logic
    % itself is unchanged).
    idx_beh = zeros(numel(subjs),1);
    for s = 1:numel(subjs)
        origName = origNameFor(subjs{s});
        key = make_key(string(origName));
        hit = find(endsWith(beh_ids, key), 1, 'first');
        if isempty(hit), idx_beh(s)=0; else, idx_beh(s)=hit; end
    end
    keep_idx = idx_beh > 0;
    if ~any(keep_idx)
        warning('0 participants matched behavioral data: %s', group_files{g});
        continue;
    end
    dfa_src_inside = G.dfa_src_inside(keep_idx,:);
    pow_env_inside = G.pow_env_inside(keep_idx,:);
    subjs_keep = subjs(keep_idx);
   % covariate matrix
    Xc = [];
    if ~isempty(CONTROLS)
        ctrl_cols = cellfun(@(n) find(strcmpi(Tbev.Properties.VariableNames,n), 1, 'first'), ...
                            CONTROLS, 'UniformOutput', true);
        if any(isnan(ctrl_cols) | ctrl_cols==0)
            error('Some columns in CONTROLS were not found');
        end
        
        [Xc, ctrl_names] = make_design_matrix(Tbev(idx_beh(keep_idx), ctrl_cols));
    end
    for oi = 1:numel(OUTCOMES)
        outName = OUTCOMES{oi};
        hp_col = find(strcmpi(Tbev.Properties.VariableNames, outName), 1, 'first');
        assert(~isempty(hp_col), 'OUTCOME column not found: %s', outName);
        hp = Tbev{idx_beh(keep_idx), hp_col};
        % ---- voxel-wise correlation
        minN = 15;
        [R_dfa, N_dfa] = voxelwise_partialcorr(dfa_src_inside, hp, Xc, minN);
        [R_pow, N_pow] = voxelwise_partialcorr(pow_env_inside, hp, Xc, minN);
        
        % --- (2/9) ---
        r_dfa_full = nan(grid_full_n, 1);
        r_dfa_full(vox_idx_used) = R_dfa;
        r_pow_full = nan(grid_full_n, 1);
        r_pow_full(vox_idx_used) = R_pow;
        
        N_dfa_full = zeros(grid_full_n, 1, 'uint16');
        N_dfa_full(vox_idx_used) = N_dfa;
        N_pow_full = zeros(grid_full_n, 1, 'uint16');
        N_pow_full(vox_idx_used) = N_pow;
        % ---
        
        fprintf('[Voxel] NaN ratio DFA=%.1f%%, POW=%.1f%% (minN=%d)\n', ...
            100*mean(~isfinite(r_dfa_full(vox_idx_used))), ...
            100*mean(~isfinite(r_pow_full(vox_idx_used))), minN);
        
        % ====== create NIfTI (voxel threshold) ======
        THRESH_MODE  = 'r';
        THRESH_VALUE = MAIN_THRESH_R; % [*] changed 0.27 to a variable
        calc_tp = @(r,n) deal( ...
            r .* sqrt((double(n)-2) ./ max(1 - r.^2, eps)), ...
            2*tcdf(-abs(r .* sqrt((double(n)-2) ./ max(1 - r.^2, eps))), double(n)-2) );
        filecore_str = filecore(group_files{g});
        switch lower(THRESH_MODE)
            case 'r'
                keep_thr = isfinite(r_dfa_full) & isfinite(N_dfa_full) & (N_dfa_full>=3) ...
                         & (abs(r_dfa_full) >= THRESH_VALUE);
            case 'p'
                [~, p_full] = calc_tp(r_dfa_full, double(N_dfa_full));
                keep_thr = isfinite(r_dfa_full) & isfinite(p_full) ...
                         & isfinite(N_dfa_full) & (N_dfa_full>=3) ...
                         & (p_full < THRESH_VALUE);
            otherwise
                error('THRESH_MODE must be ''r'' or ''p''.');
        end
        keep_final = keep_thr;
        r_plot = r_dfa_full;
        r_plot(~keep_final) = NaN;
        
        % --- (3/9) ---
        r_plot(~grid.inside) = NaN;
        % ---
        
        out_nii_dfa = fullfile(save_dir, sprintf('Overlay_r_DFA_%s%g__%s.nii', ...
                            upper(THRESH_MODE), THRESH_VALUE, filecore_str));
        
        % --- [***] fix (4/9) [***] ---
        % pass atlas to write_r_to_nifti
        write_r_to_nifti(r_plot, grid, mri_std_6mm, ft_path, out_nii_dfa, atlas, ...
            'smooth_fwhm', 0, 'abs_thr', 0.00, 'fisher_z', false);
        % ---
        
        fprintf('[NIfTI] Wrote %s (voxel-wise %s%g)\n', ...
            out_nii_dfa, upper(THRESH_MODE), THRESH_VALUE);
        
        % ---- ROI table
        [roi_tbl, roi_ids_used] = roi_corr_table( ...
            dfa_src_inside, vox_idx_used, grid, hp, Xc, atlas, 15, 5);
        
        outcsv_roi = fullfile(save_dir, sprintf('ROIcorr_DFA_%s__%s.csv', ...
                        sanitize(outName), filecore(group_files{g})));
        writetable(roi_tbl, outcsv_roi);
        fprintf('[ROI] Saved %s\n', outcsv_roi);
        
        % ---- FDR significant-ROI mask
        alpha_q = 0.05;
        sig_ids = roi_tbl.ROI_ID( isfinite(roi_tbl.p_FDR_ROI) & roi_tbl.p_FDR_ROI < alpha_q );
        mask_used_sig = ismember(roi_ids_used, sig_ids);
        mask_full_sig = false(grid_full_n, 1);
        mask_full_sig(vox_idx_used(mask_used_sig)) = true;
        r_dfa_sig = r_dfa_full; r_dfa_sig(~mask_full_sig) = NaN;
        r_pow_sig = r_pow_full; r_pow_sig(~mask_full_sig) = NaN;
        
        %% ====== ROI representative-point Excel output & NIfTI output ======
        THRESH_MODE  = 'r';
        THRESH_VALUE = MAIN_THRESH_R; % [*] changed 0.26 to a variable
        FWHM_NIFTI   = 0;
        if isfield(atlas,'tissuelabel'),       labs = string(atlas.tissuelabel);
        elseif isfield(atlas,'parcellationlabel'), labs = string(atlas.parcellationlabel);
        else, error('AAL atlas labels not found');
        end
        calc_tp = @(r,n) deal( ...
            r .* sqrt((double(n)-2) ./ max(1 - r.^2, eps)), ...
            2*tcdf(-abs(r .* sqrt((double(n)-2) ./ max(1 - r.^2, eps))), double(n)-2) );
        idx_used    = vox_idx_used(:);
        roi_id_used = roi_ids_used(:);
        filecore_str = filecore(group_files{g});
        
        % ---------- ROI representative-point table
        Tdfa_roi = roi_table_by_threshold( ...
            r_dfa_full, N_dfa_full, idx_used, roi_id_used, grid.pos, labs, ...
            THRESH_MODE, THRESH_VALUE, calc_tp);
        Tpow_roi = roi_table_by_threshold( ...
            r_pow_full, N_pow_full, idx_used, roi_id_used, grid.pos, labs, ...
            THRESH_MODE, THRESH_VALUE, calc_tp);
        
        % --- [*] fix: shorten the filename and include the outcome name too ---
        % (ec_name was already defined at the start of the loop)
        xlsx_fn = fullfile(save_dir, sprintf('VoxelWise_%s%g__%s_%s_ROIrepr.xlsx', ...
            upper(THRESH_MODE), THRESH_VALUE, sanitize(outName), ec_name));
        % --- [*] end of fix ---
        
        writetable(Tdfa_roi, xlsx_fn, 'Sheet', 'DFA');
        writetable(Tpow_roi, xlsx_fn, 'Sheet', 'POW', 'WriteMode','overwritesheet');
        fprintf('[Excel] Wrote ROI representatives: %s (mode=%s, thr=%g)\n', xlsx_fn, THRESH_MODE, THRESH_VALUE);

        % --- [*] fix: save the table (before filtering) so a summary can be built ---
        all_roi_tables_dfa{oi, g} = Tdfa_roi;
        all_roi_tables_pow{oi, g} = Tpow_roi;
        % --- [*] end of fix ---
        
        % ---------- NIfTI (masked according to mode)
        
        % --- [***] fix (5/9) [***] ---
        % atlas is passed to write_masked_nifti_by_threshold (12th argument)
        out_nii_dfa = write_masked_nifti_by_threshold( ...
            r_dfa_full, N_dfa_full, grid, mri_std_6mm, ft_path, save_dir, ...
            'DFA', THRESH_MODE, THRESH_VALUE, FWHM_NIFTI, calc_tp, filecore_str, ...
            atlas, true);
        % ---
        
        % ---- FDR-significant ROIs only (figure plotting removed)
        alpha_q = 0.05;
        sig_ids = roi_tbl.ROI_ID( isfinite(roi_tbl.p_FDR_ROI) & roi_tbl.p_FDR_ROI < alpha_q );
        if isempty(sig_ids)
            warning('No ROIs with FDR<%.3f (%s).', alpha_q, outName);
        else
            mask_used_sig = ismember(roi_ids_used, sig_ids);
            mask_full_sig = false(grid_full_n, 1);
            mask_full_sig(vox_idx_used(mask_used_sig)) = true;
        end
    end
end

% --- [*] fix: build a summary table common to EC1, 2, 3 ---
fprintf('\n--- Generating Summary Tables ---\n');
% columns to bring in from Tdfa_roi/Tpow_roi (other than Count_pass)
cols_to_merge = {'X','Y','Z','r','t','p'}; 
analysis_types = {'DFA', 'POW'};
all_tables = {all_roi_tables_dfa, all_roi_tables_pow};

for type_idx = 1:numel(analysis_types)
    analysis_tag = analysis_types{type_idx};
    tables_by_outcome = all_tables{type_idx}; % (oi, g)
    
    for oi = 1:numel(OUTCOMES)
        outName = OUTCOMES{oi};
        
        % collect the EC1, 2, 3 tables corresponding to this outcome (oi)
        tables_for_outcome = tables_by_outcome(oi, :);
        valid_tables_idx = ~cellfun(@isempty, tables_for_outcome);
        
        tables_to_process = tables_for_outcome(valid_tables_idx);
        ec_names_processed = all_ec_names(valid_tables_idx);
        
        if numel(tables_to_process) < 2 % skip if fewer than 2 tables to compare
            fprintf('[Summary %s %s] Skipping, only %d group(s) found.\n', ...
                analysis_tag, outName, numel(tables_to_process));
            continue;
        end
        
        % build a (non-duplicated) ROI list from all tables
        all_roi_names = [];
        all_roi_ids = [];
        for k = 1:numel(tables_to_process)
            T = tables_to_process{k};
            if ~isempty(T) && ismember('ROI_Name', T.Properties.VariableNames) && ismember('ROI_ID', T.Properties.VariableNames)
                all_roi_names = [all_roi_names; string(T.ROI_Name)];
                all_roi_ids = [all_roi_ids; T.ROI_ID];
            end
        end
        if isempty(all_roi_ids)
             fprintf('[Summary %s %s] Skipping, no ROIs found.\n', ...
                analysis_tag, outName);
            continue;
        end
        unique_rois = unique(table(all_roi_ids, all_roi_names), 'rows');
        unique_rois = sortrows(unique_rois, 'all_roi_ids');
        
        % create the master table for merging
        T_summary_combined = table(unique_rois.all_roi_ids, unique_rois.all_roi_names, ...
            'VariableNames', {'ROI_ID', 'ROI_Name'});
        
        % append each EC's data as new columns
        count_pass_col_names = cell(1, numel(tables_to_process));
        
        for k = 1:numel(tables_to_process)
            T_ec = tables_to_process{k};
            if isempty(T_ec)
                continue;
            end
            suffix = ec_names_processed{k}; % 'EC1', 'EC2', ...
            
            % select only the needed columns from T_ec and rename them
            cols_available = intersect(["ROI_ID", "Count_pass", cols_to_merge], T_ec.Properties.VariableNames);
            if ~ismember('ROI_ID', cols_available)
                continue;
            end
            T_ec_subset = T_ec(:, cols_available);
            
            % build the new column names
            new_names = string(T_ec_subset.Properties.VariableNames);
            new_names(new_names ~= "ROI_ID") = new_names(new_names ~= "ROI_ID") + "_" + suffix;
            
            % record the Count_pass column name
            if ismember('Count_pass', T_ec.Properties.VariableNames)
                count_pass_col_names{k} = sprintf('Count_pass_%s', suffix);
            end
            
            T_ec_subset.Properties.VariableNames = new_names;
            
            % merge into the master table
            T_summary_combined = outerjoin(T_summary_combined, T_ec_subset, ...
                'Keys', 'ROI_ID', 'MergeKeys', true, 'Type', 'left');
        end
        
        % replace NaN in Count_pass with 0
        valid_count_cols = intersect(count_pass_col_names, T_summary_combined.Properties.VariableNames);
        if isempty(valid_count_cols)
            warning('[Summary %s %s] No Count_pass columns found. Cannot filter.', analysis_tag, outName);
            continue;
        end
        
        for c = 1:numel(valid_count_cols)
            col_name = valid_count_cols{c};
            T_summary_combined.(col_name)(isnan(T_summary_combined.(col_name))) = 0;
        end

        % --- [*] fix: filter to 'regions where the voxel count is nonzero in at least one EC' ---
        idx_any_positive = false(height(T_summary_combined), 1); % initialize as false
        for c = 1:numel(valid_count_cols)
            % (NaN has already been converted to 0)
            idx_any_positive = idx_any_positive | (T_summary_combined.(valid_count_cols{c}) > 0);
        end
        
        T_summary_filtered = T_summary_combined(idx_any_positive, :);
        % --- [*] end of filtering fix ---
        
        if isempty(T_summary_filtered)
             fprintf('[Summary %s %s] No ROIs found with Count_pass > 0 in any group.\n', ... % message changed
                analysis_tag, outName);
             continue;
        end

        % --- [*] fix: blank out (NaN) rows where the voxel count is 0 ---
        cols_to_blank_base = {'X','Y','Z','r','t','p'};
        
        for k = 1:numel(ec_names_processed)
            suffix = ec_names_processed{k};
            count_col_name = sprintf('Count_pass_%s', suffix);
            
            if ismember(count_col_name, T_summary_filtered.Properties.VariableNames)
                % find row indices where Count_pass is 0 (NaN has already been converted to 0)
                idx_zero_voxels = (T_summary_filtered.(count_col_name) == 0);
                
                if any(idx_zero_voxels)
                    % set the X, Y, Z, r, t, p columns to NaN
                    for base_name = cols_to_blank_base
                        col_to_blank = sprintf('%s_%s', base_name{:}, suffix);
                        if ismember(col_to_blank, T_summary_filtered.Properties.VariableNames)
                            T_summary_filtered.(col_to_blank)(idx_zero_voxels) = NaN;
                        end
                    end
                    % also revert the Count_pass column itself from 0 to NaN
                    T_summary_filtered.(count_col_name)(idx_zero_voxels) = NaN;
                end
            end
        end
        % --- [*] end of blanking-out ---

        % arrange the final column order of the table
        T_final_summary = T_summary_filtered(:, {'ROI_ID', 'ROI_Name'});
        all_cols_ordered = {'X','Y','Z','r','t','p','Count_pass'}; % this order

        for k = 1:numel(ec_names_processed)
            suffix = ec_names_processed{k};
            for col_base_name = all_cols_ordered
                % col_base_name is a cell like {'X'}, so extract its contents with {:}
                col_name = sprintf('%s_%s', col_base_name{:}, suffix);
                if ismember(col_name, T_summary_filtered.Properties.VariableNames)
                    T_final_summary = [T_final_summary, T_summary_filtered(:, col_name)];
                end
            end
        end
        
        % save as an Excel file
        summary_xlsx_fn = fullfile(save_dir, sprintf('Summary_AllEC_Positive_%s_%s.xlsx', ...
            analysis_tag, sanitize(outName)));
        writetable(T_final_summary, summary_xlsx_fn, 'Sheet', 'All_EC_Positive');
        fprintf('[Excel Summary] Wrote %s summary: %s (%d ROIs)\n', ...
            analysis_tag, summary_xlsx_fn, height(T_final_summary));
    end
end
% --- [*] end of fix ---

disp('=== DONE correlate_lrtc_with_behavior ===');
%% ================= helpers =================
function nm = filecore(p)
[~,nm,~]=fileparts(p); nm = regexprep(nm,'[^A-Za-z0-9]+','_');
end
function s = sanitize(s); s = regexprep(s,'[^A-Za-z0-9]+','_');
end
function [Xc, names] = make_design_matrix(tbl)
    Xc = []; names = {};
    for j = 1:width(tbl)
        col = tbl{:, j};
        vn  = tbl.Properties.VariableNames{j};
        if iscellstr(col) || isstring(col) || iscategorical(col)
            c = categorical(col);
            lv = categories(c);
            if numel(lv) <= 1, continue; end
            D = dummyvar(c);
            D = D(:, 2:end);
            Xc = [Xc, double(D)];
            for k = 2:numel(lv), names{end+1} = sprintf('%s__%s', vn, lv{k}); end %#ok<AGROW>
        else
            Xc = [Xc, double(col(:))];
            names{end+1} = vn;
        end
    end
    keep = true(1,size(Xc,2));
    for j = 1:size(Xc,2)
        v = Xc(:,j);
        keep(j) = any(isfinite(v)) && (nanmax(v) ~= nanmin(v));
    end
    Xc = Xc(:, keep);
    names = names(keep);
end
function [r_inside, n_valid] = voxelwise_partialcorr(Y, hp, Xc, minN)
    if nargin < 4 || isempty(minN), minN = 15; end
    N = size(Y,1); V = size(Y,2);
    r_inside = nan(V,1); n_valid = zeros(V,1,'uint16');
    if isempty(Xc), X = ones(N,1); else, X = [ones(N,1) Xc]; end
    valid_hp = isfinite(hp) & all(isfinite(X),2);
    for ii = 1:V
        y = Y(:,ii);
        valid = valid_hp & isfinite(y);
        n = nnz(valid); n_valid(ii) = n;
        if n < minN, continue; end
        b1 = X(valid,:)\hp(valid); hp_res = hp(valid) - X(valid,:)*b1;
        b2 = X(valid,:)\y(valid);  y_res  = y(valid)  - X(valid,:)*b2;
        r_inside(ii) = corr(hp_res, y_res, 'rows','complete');
    end
end
function [roi_tbl, roi_ids_used] = roi_corr_table(dfa_src_inside, vox_idx_used, grid, hp, Xc, atlas, minN, min_vox_per_roi)
    if nargin < 7 || isempty(minN),            minN = 15; end
    if nargin < 8 || isempty(min_vox_per_roi), min_vox_per_roi = 5; end
    if isfield(atlas,'tissuelabel')
        labs = string(atlas.tissuelabel); labelvol = atlas.tissue;
    elseif isfield(atlas,'parcellationlabel')
        labs = string(atlas.parcellationlabel); labelvol = atlas.parcellation;
    else
        error('AAL atlas labels not found');
    end
if isfield(atlas,'tissue')
    labelvol = double(atlas.tissue);
elseif isfield(atlas,'parcellation')
    labelvol = double(atlas.parcellation);
else
    error('No tissue/parcellation found in atlas');
end
[nx, ny, nz] = size(labelvol);
Ti = inv(atlas.transform);
pos_mm = grid.pos(vox_idx_used, :); % MNI coordinates of the cortical voxels
pos_h  = [pos_mm, ones(size(pos_mm,1),1)];
vox    = (Ti * pos_h.').';
x = vox(:,1);  y = vox(:,2);  z = vox(:,3);
xi = round(x);  yi = round(y);  zi = round(z);
xi = max(1, min(nx, xi));
yi = max(1, min(ny, yi));
zi = max(1, min(nz, zi));
lin = sub2ind([nx,ny,nz], xi, yi, zi);
roi_ids_used = uint16(labelvol(lin)); % length = numel(vox_idx_used)
use_ids = setdiff(unique(roi_ids_used), 0);
    nROI = numel(use_ids);
    R = nan(nROI,1); Pp = nan(nROI,1);
    N = nan(nROI,1); Nvox = nan(nROI,1); MeanDFA = nan(nROI,1);
    for ii = 1:nROI
        id   = use_ids(ii);
        cols = find(roi_ids_used==id);
        Nvox(ii) = numel(cols);
        if Nvox(ii) < min_vox_per_roi
            continue;
        end
        y = mean(dfa_src_inside(:,cols), 2, 'omitnan');
        valid = isfinite(y) & isfinite(hp);
        if ~isempty(Xc), valid = valid & all(isfinite(Xc),2); end
        n = nnz(valid); N(ii) = n;
        if n < minN
            continue;
        end
        if isempty(Xc)
            [R(ii),Pp(ii)] = corr(hp(valid), y(valid), 'rows','complete');
        else
            X = [ones(numel(hp),1) Xc];
            b1 = X(valid,:)\hp(valid); hp_res = hp(valid)-X(valid,:)*b1;
            b2 = X(valid,:)\y(valid);  y_res  = y(valid) -X(valid,:)*b2;
            [R(ii),Pp(ii)] = corr(hp_res, y_res, 'rows','complete');
        end
        MeanDFA(ii) = mean(y(valid),'omitnan');
    end
    keep = (Nvox >= min_vox_per_roi) & (N >= minN) & isfinite(R) & isfinite(Pp);
    use_ids = use_ids(keep);
    R       = R(keep); Pp = Pp(keep);
    N       = N(keep); Nvox = Nvox(keep); MeanDFA = MeanDFA(keep);
    if isempty(use_ids)
        roi_tbl = table([],[],[],[],[],[],[],[],[],[], ...
            'VariableNames', {'ROI_ID','ROI','Nvox','N','MeanDFA','r','p','p_raw','p_Holm_ROI','p_FDR_ROI'});
        roi_tbl.ROI_ID = double(roi_tbl.ROI_ID);
        return;
    end
    roi_tbl = table;
    roi_tbl.ROI_ID  = double(use_ids);
    roi_tbl.ROI     = cellstr(labs(use_ids));
    roi_tbl.Nvox    = Nvox;
    roi_tbl.N       = N;
    roi_tbl.MeanDFA = MeanDFA;
    roi_tbl.r       = R;
    roi_tbl.p       = Pp;
    p_raw = roi_tbl.p;
    m     = numel(p_raw);
    roi_tbl.p_raw = p_raw;
    [ps, ord] = sort(p_raw, 'ascend');
    holm = (m - (1:m)' + 1) .* ps(:);
    holm = min(holm, 1);
    for i = 2:m, holm(i) = max(holm(i), holm(i-1)); end
    p_holm = nan(size(p_raw)); p_holm(ord) = holm;
    q = (m ./ (1:m)') .* ps(:);
    q = min(q, 1);
    for i = m-1:-1:1, q(i) = min(q(i), q(i+1)); end
    p_fdr = nan(size(p_raw)); p_fdr(ord) = q;
    roi_tbl.p_Holm_ROI = p_holm;
    roi_tbl.p_FDR_ROI  = p_fdr;
end
% --- (6/9) ---
function outfn = write_masked_nifti_by_threshold( ...
        r_full, N_full, grid, mri_std_6mm, ft_path, save_dir, ...
        tag, mode, thr, fwhm_nifti, calc_tp, filecore_str, ...
        atlas, cortex_only)
    if nargin < 13, atlas = []; end
    if nargin < 14, cortex_only = false; end
    valid = isfinite(r_full) & isfinite(N_full) & (double(N_full) >= 3);
    switch lower(mode)
        case 'r'
            keep = valid & (abs(r_full) >= thr);
        case 'p'
            [~, p_full] = calc_tp(r_full, double(N_full));
            keep = valid & (p_full < thr);
        otherwise
            error('write_masked_nifti_by_threshold: invalid mode');
    end
    if cortex_only
        keep = keep & grid.inside; % grid.inside is the full mask
    end
    r_masked = r_full;
    r_masked(~keep) = NaN;
    outfn = fullfile(save_dir, sprintf('Overlay_r_%s_%s%g__%s.nii', ...
                        tag, upper(mode), thr, filecore_str));
    
    % --- [***] fix (7/9) [***] ---
    % pass atlas to write_r_to_nifti
    write_r_to_nifti(r_masked, grid, mri_std_6mm, ft_path, outfn, atlas, ...
    'smooth_fwhm', fwhm_nifti, 'abs_thr', 0.00, 'fisher_z', false);
    % ---
    
    fprintf('[NIfTI] Wrote %s (mask by %s%g)\n', outfn, upper(mode), thr);
end
% --- [***] fix (8/9) [***] ---
% add atlas to the arguments
function write_r_to_nifti(r_full, grid, mri_std_6mm, ft_path, out_nii, atlas, varargin)
p = inputParser;
addParameter(p, 'smooth_fwhm', 0, @(x) isnumeric(x)&&isscalar(x)&&x>=0);
addParameter(p, 'abs_thr', 0.00, @(x) isnumeric(x)&&isscalar(x)&&x>=0);
addParameter(p, 'fisher_z', false, @(x) islogical(x)||x==0||x==1);
parse(p, varargin{:});
fwhm = p.Results.smooth_fwhm;
thr  = p.Results.abs_thr;
doZ  = logical(p.Results.fisher_z);
% --- [***] build the AAL cortical mask here [***] ---
% 1. get the label volume from the AAL atlas
if isfield(atlas,'tissue')
    labelvol = double(atlas.tissue);
elseif isfield(atlas,'parcellation')
    labelvol = double(atlas.parcellation);
else
    error('No tissue/parcellation found in the AAL atlas');
end
[nx, ny, nz] = size(labelvol);
Ti = inv(atlas.transform);
% 2. convert the full grid's MNI coordinates (grid.pos) to AAL voxel coordinates
pos_mm = grid.pos; % MNI coordinates of the full grid
pos_h  = [pos_mm, ones(size(pos_mm,1),1)];
vox    = (Ti * pos_h.').';
x = vox(:,1);  y = vox(:,2);  z = vox(:,3);
% 3. round to nearest neighbor
xi = round(x);  yi = round(y);  zi = round(z);
xi = max(1, min(nx, xi));
yi = max(1, min(ny, yi));
zi = max(1, min(nz, zi));
% 4. get the AAL labels for the full grid
lin = sub2ind([nx,ny,nz], xi, yi, zi);
aal_labels_full = uint16(labelvol(lin)); % length = grid_full_n
% 5. build the AAL-based cortical mask (assuming labels 1-8999 are cortex)
% (9000 and above are cerebellum/vermis)
is_cortex_mask_aal = (aal_labels_full > 0 & aal_labels_full < 9000);
% --- [***] AAL cortical mask creation complete [***] ---
% --- set non-cortical voxels to NaN in source space
rf = r_full;
rf(~grid.inside) = NaN; % first exclude outside-brain voxels (from G.grid.inside)
rf(~is_cortex_mask_aal) = NaN; % then exclude non-cortical voxels (subcortical, cerebellum) using AAL
if doZ, rf = atanh(rf); end
src = [];
src.pos    = grid.pos;
src.dim    = grid.dim;
src.inside = grid.inside; % original brain mask
src.avg.pow = rf;
% --- interpolation target
mri_std = mri_std_6mm;
if ~isfield(mri_std, 'dim') || ~isfield(grid, 'dim') || ~isequal(mri_std.dim, grid.dim)
    warning('grid.dim and mri_std.dim do not match.');
end
% ---
cfgI = [];
cfgI.parameter    = 'avg.pow';
cfgI.interpmethod = 'nearest';
src_vol = ft_sourceinterpolate(cfgI, src, mri_std);
[paramField, getter, setter] = detect_param_field(src_vol);
V = getter(src_vol);
if isempty(V), error('write_r_to_nifti:NoVolume','No 3D volume'); end
% --- [*] non-cortical mask (using AAL) [*]
% Reset values that have "bled out" due to 'nearest' interpolation
% back to NaN, using the AAL-based cortical mask (is_cortex_mask_aal)
if numel(V) == numel(is_cortex_mask_aal)
    V(~is_cortex_mask_aal) = NaN; 
else
    warning('write_r_to_nifti: NIfTI volume size does not match AAL mask size. Skipping AAL mask.');
    % fall back to using the original grid.inside
    if isfield(grid,'inside') && (numel(V) == numel(grid.inside))
        V(~grid.inside) = NaN;
    end
end
% ---
if thr>0 && ndims(V)==3
    V(abs(V) < thr) = NaN;
end
if fwhm>0 && ndims(V)==3
    didSmooth=false;
    if exist('ft_volumesmooth','file')==2
        try
            tmp = setter(src_vol, V);
            cfgS=[]; cfgS.parameter=paramField; cfgS.fwhm=fwhm;
            tmp2 = ft_volumesmooth(cfgS, tmp);
            [~, getter2, ~] = detect_param_field(tmp2);
            V = getter2(tmp2);
            didSmooth=true;
        end, end
    if ~didSmooth && exist('imgaussfilt3','file')==2
        T = src_vol.transform;
        vox_mm = sqrt(sum(T(1:3,1:3).^2,1));
        sigma_mm  = fwhm/(2*sqrt(2*log(2)));
        sigma_vox = max(sigma_mm./vox_mm, eps);
        V = imgaussfilt3(V, sigma_vox, ...
            'FilterSize', 2*ceil(2*sigma_vox)+1, 'Padding','replicate');
    end
end
mri_out = [];
mri_out.anatomy    = V;
mri_out.dim        = size(V);
mri_out.transform = src_vol.transform;
if isfield(src_vol,'unit'),      mri_out.unit = src_vol.unit; else, mri_out.unit='mm'; end
if isfield(src_vol,'coordsys'), mri_out.coordsys = src_vol.coordsys; end
% --- [***] fix (9/9) [***] ---
ft_write_mri(out_nii, mri_out, 'dataformat','nifti');
% ---
    function [paramField, getter, setter] = detect_param_field(S)
        if isfield(S,'avg') && isfield(S.avg,'pow') && ndims(S.avg.pow)==3
            paramField='avg.pow'; getter=@(X)X.avg.pow;
            setter=@(X,V) setfield(X,'avg',setfield(X.avg,'pow',V)); return
        end
        if isfield(S,'pow') && ndims(S.pow)==3
            paramField='pow'; getter=@(X)X.pow; setter=@(X,V)setfield(X,'pow',V); return
        end
        if isfield(S,'stat') && ndims(S.stat)==3
            paramField='stat'; getter=@(X)X.stat; setter=@(X,V)setfield(X,'stat',V); return
        end
        if isfield(S,'anatomy') && ndims(S.anatomy)==3
            paramField='anatomy'; getter=@(X)X.anatomy; setter=@(X,V)setfield(X,'anatomy',V); return
        end
        paramField='anatomy'; getter=@(~)[]; setter=@(X,V)setfield(X,'anatomy',V);
    end
end
function T = roi_table_by_threshold(r_full, N_full, idx_used, roi_id_used, grid_pos, labs, mode, thr, calc_tp)
    r_used = r_full(idx_used);
    N_used = double(N_full(idx_used));
    valid = isfinite(r_used) & isfinite(N_used) & (N_used >= 3);
    r_tmp = r_used; n_tmp = N_used; r_tmp(~valid) = NaN;
    [t_all, p_all] = calc_tp(r_tmp, n_tmp);
    switch lower(mode)
        case 'r'
            pass = valid & (abs(r_used) >= thr);
            select_score = abs(r_used);
            better = @max;
        case 'p'
            pass = valid & (p_all < thr);
            select_score = -p_all;
            better = @max;
        otherwise
            error('THRESH_MODE must be ''r'' or ''p''.');
    end
    rows = {};
    roi_unique = setdiff(unique(roi_id_used), 0);
    for rid = roi_unique'
        vox_idx = find(roi_id_used==rid & valid);
        if isempty(vox_idx), continue; end
        n_thr = sum(pass(vox_idx));
        sc = select_score(vox_idx);
        [~, imax] = better(sc);
        vi = vox_idx(imax);
        xyz = grid_pos(idx_used(vi), :); % grid_pos is in full-grid coordinates
        r   = r_used(vi);
        n   = N_used(vi);
        t   = t_all(vi);
        p   = p_all(vi);
        roi_name = "";
        if rid>0 && rid<=numel(labs), roi_name = labs(rid); end
        rows = [rows; {rid, char(roi_name), xyz(1), xyz(2), xyz(3), r, n, t, p, n_thr}]; %#ok<AGROW>
    end
    T = cell2table(rows, 'VariableNames', ...
        {'ROI_ID','ROI_Name','X','Y','Z','r','N','t','p','Count_pass'});
end